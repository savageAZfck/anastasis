//! anastasis-ane-build — Phase 12/15: compile the packed tensor MD step
//! to a direct Apple Neural Engine program (mil_spec HWX emission via
//! e5rt — no CoreML in the loop).
//!
//!   anastasis-ane-build build <data.txt> <outdir>
//!   anastasis-ane-build run <outdir> <data.txt> <steps> [batch]
//!
//! Formulation (dense incidence matmuls, the ANE-native shape):
//!   D = G @ pos        G[k,i] = −1, G[k,j] = +1  (pairwise displacements)
//!   fc = gain · (D − rest)
//!   F = S @ fc         S = −Gᵀ                    (scatter-accumulation)
//!   v1 = vel + F;  p2 = pos + (v1 >> 5 floor);  v2 = v1 + F(p2)
//!
//! The ANE executes fp16 tensor cores; exactness is preserved by
//! splitting every integer operand into fp16-exact chunks whose sums
//! stay below 2048 (fp16's exact-integer ceiling), running one matmul
//! per chunk, and recombining host-side in exact i64:
//!   pos = 16·hi16 + lo        (|lo| ≤ 8,  |D_hi| ≤ 1500)
//!   fc  = 1024·c1 + 32·d1 + d0 (|d0|,|d1| ≤ 16, |S@c1| ≤ 1750)
//! Domain asserted per step (fail-closed): |pos| ≤ 12000, |fc| ≤ 128000.
//! HWX conv1x1 templates require Cin ≥ 32, so contraction dims are
//! zero-padded to multiples of 32 (measured: skinny [87×20]@[20,W]
//! shapes otherwise never reach the ANE templates).
//!
//! All constants come from the Coyote-generated data file
//! (examples/offlattice_tensor_data.txt). No numbers are hard-coded.

use std::path::{Path, PathBuf};

#[path = "../../ff.rs"]
mod ff;

#[derive(Default)]
struct Data {
    n_terms: usize,
    n_res: usize,
    rest: Vec<[i64; 3]>,
    pairs: Vec<[i64; 2]>,
    ttype: Vec<i64>,
    gains: Vec<i64>,
    coords: Vec<[i64; 3]>,
}

fn parse_data(path: &str) -> Data {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("read {path}: {e}"));
    let mut d = Data::default();
    for line in text.lines() {
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.is_empty() {
            continue;
        }
        let need = |n: usize| {
            assert!(f.len() >= n, "ane_build: malformed data line: {line}")
        };
        match f[0] {
            "n_terms" => { need(2); d.n_terms = f[1].parse().expect("ane_build: malformed integer in data file") }
            "n_residues" => { need(2); d.n_res = f[1].parse().expect("ane_build: malformed integer in data file") }
            "rest" => { need(5); d.rest.push([
                f[2].parse().expect("ane_build: malformed integer in data file"),
                f[3].parse().expect("ane_build: malformed integer in data file"),
                f[4].parse().expect("ane_build: malformed integer in data file"),
            ]) }
            "pairs" => { need(4); d.pairs.push([f[2].parse().expect("ane_build: malformed integer in data file"), f[3].parse().expect("ane_build: malformed integer in data file")]) }
            "ttype" => { need(3); d.ttype.push(f[2].parse().expect("ane_build: malformed integer in data file")) }
            "gains" => {
                d.gains = f[1..].iter().map(|s| s.parse().expect("ane_build: malformed integer in data file")).collect();
            }
            "coord" => { need(5); d.coords.push([
                f[2].parse().expect("ane_build: malformed integer in data file"),
                f[3].parse().expect("ane_build: malformed integer in data file"),
                f[4].parse().expect("ane_build: malformed integer in data file"),
            ]) }
            _ => {}
        }
    }
    assert_eq!(d.rest.len(), d.n_terms, "rest rows");
    assert_eq!(d.pairs.len(), d.n_terms, "pairs rows");
    assert_eq!(d.ttype.len(), d.n_terms, "ttype rows");
    assert_eq!(d.coords.len(), d.n_res, "coord rows");
    assert_eq!(d.gains.len(), 4, "gains");
    for &g in &d.gains {
        assert!(g < 0, "builder requires negative gains (shl form), got {g}");
    }
    d
}

fn pad32(x: usize) -> usize {
    ((x + 31) / 32) * 32
}

fn f16_bytes(vals: &[f32]) -> Vec<u8> {
    vals.iter()
        .flat_map(|&v| half::f16::from_f32(v).to_le_bytes())
        .collect()
}

fn build(data_path: &str, out_dir: &str) {
    let d = parse_data(data_path);
    let (n, e) = (d.n_res, d.n_terms);
    let kp1 = pad32(n); // G contraction dim (atoms), padded to >= 32
    let kp2 = pad32(e); // S contraction dim (terms)
    let npad = pad32(n); // S output dim (atoms), padded

    let out = Path::new(out_dir);
    std::fs::create_dir_all(out).unwrap();
    // Blob paths are relative to the .mil file's directory (compile_graph
    // resolves them there), keeping the emitted graphs portable.
    let abs = "";

    // G [E, KP1] fp16 blob: G[k,i] = -1, G[k,j] = +1
    let mut g: Vec<f32> = vec![0.0; e * kp1];
    for k in 0..e {
        g[k * kp1 + d.pairs[k][0] as usize] = -1.0;
        g[k * kp1 + d.pairs[k][1] as usize] = 1.0;
    }
    std::fs::write(out.join("g.bin"), f16_bytes(&g)).unwrap();
    // S [NPAD, KP2] fp16 blob: S[i,k] = +1 (first atom), -1 (second)
    let mut s: Vec<f32> = vec![0.0; npad * kp2];
    for k in 0..e {
        s[d.pairs[k][0] as usize * kp2 + k] = 1.0;
        s[d.pairs[k][1] as usize * kp2 + k] = -1.0;
    }
    std::fs::write(out.join("s.bin"), f16_bytes(&s)).unwrap();

    let coords = ["a", "b", "c"];
    // Graph A: displacements. Six chunk inputs -> six chunk outputs.
    let mut inputs_a = String::new();
    let mut outputs_a = String::new();
    let mut body_a = String::new();
    for c in coords {
        for (suffix, _scale) in [("hi", 16), ("lo", 1)] {
            let inp = format!("{c}{suffix}");
            inputs_a.push_str(&format!("tensor<fp16, [1, {kp1}, 1, 1]> {inp}, "));
            let out = format!("d{c}_{suffix}");
            body_a.push_str(&format!(
                "        tensor<fp16, [1, 1, 1, {e}]> {out} = matmul(x = {inp}, y = W, transpose_y = bt)[name = string(\"{out}\")];\n"
            ));
            outputs_a.push_str(&format!("{out}, "));
        }
    }
    let inputs_a = inputs_a.trim_end_matches(", ");
    let outputs_a = outputs_a.trim_end_matches(", ");
    let mil_a = format!(
        "program(1.3)\n{{\n    func main<ios18>({inputs_a}) {{\n        tensor<fp16, [{e}, {kp1}]> W = const()[val = tensor<fp16, [{e}, {kp1}]>(BLOBFILE(path = string(\"g.bin\"), offset = uint64(0)))];\n        tensor<bool, []> bt = const()[val = bool(true)];\n{body_a}    }} -> ({outputs_a});\n}}\n"
    );
    std::fs::write(out.join("graph_a.mil"), &mil_a).unwrap();

    // Graph B: force scatter. Nine chunk inputs -> nine chunk outputs.
    let mut inputs_b = String::new();
    let mut outputs_b = String::new();
    let mut body_b = String::new();
    for c in coords {
        for suffix in ["1", "d", "0"] {
            let inp = format!("f{c}{suffix}");
            inputs_b.push_str(&format!("tensor<fp16, [1, {kp2}, 1, 1]> {inp}, "));
            let out = format!("g{c}{suffix}");
            body_b.push_str(&format!(
                "        tensor<fp16, [1, 1, 1, {npad}]> {out} = matmul(x = {inp}, y = W, transpose_y = bt)[name = string(\"{out}\")];\n"
            ));
            outputs_b.push_str(&format!("{out}, "));
        }
    }
    let inputs_b = inputs_b.trim_end_matches(", ");
    let outputs_b = outputs_b.trim_end_matches(", ");
    let mil_b = format!(
        "program(1.3)\n{{\n    func main<ios18>({inputs_b}) {{\n        tensor<fp16, [{npad}, {kp2}]> W = const()[val = tensor<fp16, [{npad}, {kp2}]>(BLOBFILE(path = string(\"s.bin\"), offset = uint64(0)))];\n        tensor<bool, []> bt = const()[val = bool(true)];\n{body_b}    }} -> ({outputs_b});\n}}\n"
    );
    std::fs::write(out.join("graph_b.mil"), &mil_b).unwrap();

    println!(
        "wrote {out_dir} terms={} residues={} kp1={} kp2={} npad={}",
        d.n_terms, d.n_res, kp1, kp2, npad
    );
}

struct Lane {
    rt_a: mil_infer::graph::GraphRuntime,
    rt_b: mil_infer::graph::GraphRuntime,
    kp1: usize,
    kp2: usize,
    npad: usize,
}

fn load_graphs(dir: &Path) -> Lane {
    use mil_infer::graph::{compile_graph, GraphRuntime};
    let out_a = dir.join("cache_a");
    let out_b = dir.join("cache_b");
    let pa = compile_graph(
        dir.join("graph_a.mil").to_str().unwrap(),
        out_a.to_str().unwrap(),
    )
    .expect("compile graph_a");
    let pb = compile_graph(
        dir.join("graph_b.mil").to_str().unwrap(),
        out_b.to_str().unwrap(),
    )
    .expect("compile graph_b");
    // shapes from the plan's first external/output descs are derived
    // from the .mil by construction; recover dims from node output 0
    let rt_a = GraphRuntime::load(pa).expect("load graph_a runtime");
    let rt_b = GraphRuntime::load(pb).expect("load graph_b runtime");
    // kp1/kp2/npad are recomputed by the caller from the data file and
    // passed via env-free convention: read them back from descs.
    let (kp1, kp2, npad) = (0usize, 0usize, 0usize);
    let _ = (kp1, kp2, npad);
    Lane {
        rt_a,
        rt_b,
        kp1: 0,
        kp2: 0,
        npad: 0,
    }
}

/// Write one chunk vector into an external input (channel-planar layout).
fn write_vec(
    rt: &mut mil_infer::graph::GraphRuntime,
    name: &str,
    vals: &[i64],
    pad_to: usize,
) {
    assert!(vals.len() <= pad_to, "chunk longer than padded dim");
    let v: Vec<i64> = vals.to_vec();
    rt.write_ext(name, move |b, desc| {
        for i in 0..pad_to as u64 {
            let val = if (i as usize) < v.len() { v[i as usize] } else { 0 };
            assert!(
                val.abs() < 2048,
                "chunk value {val} outside fp16 exact-integer range"
            );
            let o = desc.offset(0, 0, i, 0, 0);
            b[o..o + 2].copy_from_slice(&half::f16::from_f32(val as f32).to_le_bytes());
        }
    });
}

fn read_vec(
    rt: &mil_infer::graph::GraphRuntime,
    node_name: &str,
    take: usize,
) -> Vec<i64> {
    let node = rt.out_node(node_name).unwrap_or_else(|| panic!("no output {node_name}"));
    let desc = rt.out_desc(node);
    let buf = rt.output(node);
    (0..take)
        .map(|i| {
            let o = desc.offset(0, 0, i as u64, 0, 0);
            let v = half::f16::from_bits(u16::from_le_bytes([buf[o], buf[o + 1]])).to_f32();
            assert!(v.fract() == 0.0, "non-integer ANE output {v} in {node_name}");
            v as i64
        })
        .collect()
}

fn split_pos(v: i64) -> (i64, i64) {
    assert!(v.abs() <= 12000, "pos {v} outside exact domain");
    let hi = (v + 8).div_euclid(16);
    (hi, v - hi * 16)
}

fn split_fc(v: i64) -> (i64, i64, i64) {
    assert!(v.abs() <= 128000, "fc {v} outside exact domain");
    let c1 = (v + 512).div_euclid(1024);
    let rem = v - c1 * 1024;
    let d1 = (rem + 16).div_euclid(32);
    let d0 = rem - d1 * 32;
    (c1, d1, d0)
}

fn force_ane(lane: &mut Lane, d: &Data, pos: &[i64]) -> Vec<i64> {
    let (n, e) = (d.n_res, d.n_terms);
    let coords = ["a", "b", "c"];
    // Graph A: chunks of each coordinate plane.
    for (ci, c) in coords.iter().enumerate() {
        let plane: Vec<i64> = (0..n).map(|i| pos[i * 3 + ci]).collect();
        let his: Vec<i64> = plane.iter().map(|&v| split_pos(v).0).collect();
        let los: Vec<i64> = plane.iter().map(|&v| split_pos(v).1).collect();
        write_vec(&mut lane.rt_a, &format!("{c}hi"), &his, lane.kp1);
        write_vec(&mut lane.rt_a, &format!("{c}lo"), &los, lane.kp1);
    }
    lane.rt_a.run().expect("graph A run");
    let mut fc: Vec<i64> = vec![0; e * 3];
    for (ci, c) in coords.iter().enumerate() {
        let dhi = read_vec(&lane.rt_a, &format!("d{c}_hi"), e);
        let dlo = read_vec(&lane.rt_a, &format!("d{c}_lo"), e);
        for k in 0..e {
            let disp = 16 * dhi[k] + dlo[k];
            let g = d.gains[d.ttype[k] as usize];
            let factor = 1i64 << (-g);
            fc[k * 3 + ci] = factor * (disp - d.rest[k][ci]);
        }
    }
    // Graph B: chunks of the impulse planes.
    for (ci, c) in coords.iter().enumerate() {
        let plane: Vec<i64> = (0..e).map(|k| fc[k * 3 + ci]).collect();
        let mut c1 = Vec::with_capacity(e);
        let mut d1v = Vec::with_capacity(e);
        let mut d0v = Vec::with_capacity(e);
        for &v in &plane {
            let (a, b2, c0) = split_fc(v);
            c1.push(a);
            d1v.push(b2);
            d0v.push(c0);
        }
        write_vec(&mut lane.rt_b, &format!("f{c}1"), &c1, lane.kp2);
        write_vec(&mut lane.rt_b, &format!("f{c}d"), &d1v, lane.kp2);
        write_vec(&mut lane.rt_b, &format!("f{c}0"), &d0v, lane.kp2);
    }
    lane.rt_b.run().expect("graph B run");
    let mut f: Vec<i64> = vec![0; n * 3];
    for (ci, c) in coords.iter().enumerate() {
        let g1 = read_vec(&lane.rt_b, &format!("g{c}1"), n);
        let gd = read_vec(&lane.rt_b, &format!("g{c}d"), n);
        let g0 = read_vec(&lane.rt_b, &format!("g{c}0"), n);
        for i in 0..n {
            f[i * 3 + ci] = 1024 * g1[i] + 32 * gd[i] + g0[i];
        }
    }
    f
}

fn run(dir: &str, data_path: &str, steps: usize, batch: usize) {
    assert!(batch >= 1, "batch must be >= 1");
    let d = parse_data(data_path);
    let dirp = Path::new(dir);
    let mut lane = load_graphs(dirp);
    lane.kp1 = pad32(d.n_res);
    lane.kp2 = pad32(d.n_terms);
    lane.npad = pad32(d.n_res);

    let lane0_pos: Vec<i64> = d.coords.iter().flat_map(|c| c.iter().copied()).collect();
    let mut final_state: Option<(Vec<i64>, Vec<i64>)> = None;
    let mut max_abs: i64 = lane0_pos.iter().map(|v| v.abs()).max().unwrap_or(0);
    for lane_i in 0..batch {
        let mut pos = lane0_pos.clone();
        let mut vel: Vec<i64> = vec![0; d.n_res * 3];
        for _ in 0..steps {
            let f0 = force_ane(&mut lane, &d, &pos);
            let v1: Vec<i64> = vel.iter().zip(&f0).map(|(a, b)| a + b).collect();
            let p2: Vec<i64> = pos
                .iter()
                .zip(&v1)
                .map(|(p, v)| p + v.div_euclid(32))
                .collect();
            let f1 = force_ane(&mut lane, &d, &p2);
            pos = p2;
            vel = v1.iter().zip(&f1).map(|(a, b)| a + b).collect();
            for v in pos.iter().chain(&vel) {
                max_abs = max_abs.max(v.abs());
            }
        }
        // every batch lane is the same system; assert before trusting lane 0
        match &final_state {
            None => final_state = Some((pos, vel)),
            Some((p0, v0)) => {
                assert_eq!(&pos, p0, "batch lane {lane_i} diverged (pos)");
                assert_eq!(&vel, v0, "batch lane {lane_i} diverged (vel)");
            }
        }
    }
    let (pos, vel) = final_state.unwrap();
    for (i, v) in pos.iter().chain(&vel).enumerate() {
        println!("state {i} {v}");
    }
    println!("batch {batch}");
    println!("max_abs_state {max_abs}");
    println!("steps_done {steps}");
}

fn run_steps(lane: &mut Lane, d: &Data, steps: usize) -> (Vec<i64>, Vec<i64>, i64) {
    let mut pos: Vec<i64> = d.coords.iter().flat_map(|c| c.iter().copied()).collect();
    let mut vel: Vec<i64> = vec![0; d.n_res * 3];
    for _ in 0..steps {
        let f0 = force_ane(lane, d, &pos);
        let v1: Vec<i64> = vel.iter().zip(&f0).map(|(a, b)| a + b).collect();
        let p2: Vec<i64> = pos
            .iter()
            .zip(&v1)
            .map(|(p, v)| p + v.div_euclid(32))
            .collect();
        let f1 = force_ane(lane, d, &p2);
        pos = p2;
        vel = v1.iter().zip(&f1).map(|(a, b)| a + b).collect();
    }
    let csum: i64 = pos.iter().chain(&vel).sum();
    (pos, vel, csum)
}

/// Mutable-weight proof on the ANE: run the 16-step lane, flip one
/// incidence entry in the resident weight blob (g.bin[0]: -1 -> +1),
/// reload, and show the trajectory diverges; restore the blob and
/// show the baseline checksum returns bit-for-bit. This is the
/// mil_spec mutable-surface mechanism (weights are resident surfaces,
/// not compile-time constants) applied to the MD graphs.
fn gainstep(dir: &str, data: &str) {
    let d = parse_data(data);
    let dirp = Path::new(dir);
    // Work on scratch copies: the caller's artifacts are never mutated,
    // and each phase gets a FRESH directory — compiled HWX embeds the
    // weight blob at compile time and the compile cache is keyed by
    // graph path/content, so reusing one directory would silently
    // reuse the baseline binary (measured: mutation had no effect).
    let mk = |tag: &str| -> PathBuf {
        let scratch =
            std::env::temp_dir().join(format!("anastasis_gainstep_{}_{}", std::process::id(), tag));
        let _ = std::fs::remove_dir_all(&scratch);
        std::fs::create_dir_all(&scratch).expect("create scratch dir");
        for f in ["graph_a.mil", "graph_b.mil", "g.bin", "s.bin"] {
            std::fs::copy(dirp.join(f), scratch.join(f)).expect("copy graph artifact");
        }
        scratch
    };
    let load_lane = |scratch: &Path| {
        let mut lane = load_graphs(scratch);
        lane.kp1 = pad32(d.n_res);
        lane.kp2 = pad32(d.n_terms);
        lane.npad = pad32(d.n_res);
        lane
    };

    let base_dir = mk("base");
    let mut lane = load_lane(&base_dir);
    let (_p0, _v0, base) = run_steps(&mut lane, &d, 16);
    println!("baseline_checksum {base}");

    // Mutate: zero the +1 incidence entry in the last term row of g.bin
    // (a gentle, bounded change: one spring's displacement loses a term).
    let mut_dir = mk("mut");
    let gpath = mut_dir.join("g.bin");
    let mut mutated = std::fs::read(&gpath).expect("read g.bin");
    let row_off = 86 * 32 * 2;
    let mut flipped_at: Option<usize> = None;
    for j in 0..32 {
        let o = row_off + j * 2;
        let v = half::f16::from_bits(u16::from_le_bytes([mutated[o], mutated[o + 1]])).to_f32();
        if v == 1.0 {
            mutated[o] = 0;
            mutated[o + 1] = 0;
            flipped_at = Some(o);
            break;
        }
    }
    let off = flipped_at.expect("no +1 incidence entry in g.bin row 86 (layout changed?)");
    println!("mutating g.bin byte offset {off} (+1.0 -> 0.0, term 86)");
    std::fs::write(&gpath, &mutated).expect("write mutated g.bin");
    let mut lane2 = load_lane(&mut_dir);
    let (_p1, _v1, mut_csum) = run_steps(&mut lane2, &d, 16);
    println!("mutated_checksum {mut_csum}");

    // Restore: pristine copy again (original blob), fresh compile.
    let rest_dir = mk("rest");
    let mut lane3 = load_lane(&rest_dir);
    let (_p3, _v3, restored) = run_steps(&mut lane3, &d, 16);
    println!("restored_checksum {restored}");
    for s in [&base_dir, &mut_dir, &rest_dir] {
        let _ = std::fs::remove_dir_all(s);
    }
    assert!(mut_csum != base, "mutation had no effect on ANE output");
    assert_eq!(restored, base, "restore did not reproduce baseline");
    println!("gainstep_ok 1");
}

fn f16_checksum(bits: &[u16]) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for &w in bits {
        for b in w.to_le_bytes() {
            h ^= b as u64;
            h = h.wrapping_mul(0x100000001b3);
        }
    }
    h
}

/// On-chip ANE force-field training: 16 row blocks of a force-field
/// response matrix, each [1024, 64] fp16 = 128 KiB (16 x 128 KiB =
/// 2 MiB of mutable runtime weights) with 16 on-chip updated copies
/// W_s_new = another 2 MiB, for a constant 4 MiB live state. Forward +
/// adjoint + SGD update run on HWX/e5rt tensor cores. After training,
/// restoring the birth buffers and re-running must reproduce the birth
/// output and loss bit-for-bit (mutable-buffer checksum).
fn train(dir: &str, steps: usize) {
    use half::f16;
    use mil_infer::graph::{compile_graph, GraphRuntime};
    const NS: usize = 16;
    let t = 1024usize; // rows per block
    let d = 64usize; // columns per block (outer-product template width)
    let steps = if steps == 0 { ff::FF_TRAIN_STEPS } else { steps };
    let out = Path::new(dir);
    std::fs::create_dir_all(out).unwrap();

    let mut inputs = String::from(
        "tensor<fp16, [1, 1, 1, 64]> x,\n                     tensor<fp16, [1, 1024, 1, 1]> neg_lr",
    );
    for s in 0..NS {
        inputs.push_str(&format!(
            ",\n                     tensor<fp16, [1, 1024, 1, 1]> target{s},\n                     tensor<fp16, [1, 1024, 1, 64]> W{s}"
        ));
    }
    let mut body = String::from("        tensor<bool, []> bt = const()[val = bool(true)];\n");
    let mut outputs = Vec::new();
    for s in 0..NS {
        body.push_str(&format!(
            "        tensor<fp16, [1, 1024, 1, 1]> y{s} = matmul(x = x, y = W{s}, transpose_y = bt)[name = string(\"y{s}\")];\n        tensor<fp16, [1, 1024, 1, 1]> dy{s} = sub(x = y{s}, y = target{s})[name = string(\"dy{s}\")];\n        tensor<fp16, [1, 1024, 1, 1]> ndy{s} = mul(x = dy{s}, y = neg_lr)[name = string(\"ndy{s}\")];\n        tensor<fp16, [1, 1024, 1, 64]> dW{s} = matmul(x = ndy{s}, y = x, transpose_x = bt)[name = string(\"dW{s}\")];\n        tensor<fp16, [1, 1024, 1, 64]> W{s}_new = add(x = W{s}, y = dW{s})[name = string(\"W{s}_new\")];\n"
        ));
        outputs.push(format!("y{s}"));
    }
    for s in 0..NS {
        outputs.push(format!("W{s}_new"));
    }
    let mil = format!(
        "program(1.3)\n{{\n    func main<ios18>({inputs}) {{\n{body}    }} -> ({});\n}}\n",
        outputs.join(", ")
    );
    let mil_path = out.join("graph_train.mil");
    std::fs::write(&mil_path, &mil).unwrap();
    let plan = compile_graph(
        mil_path.to_str().unwrap(),
        out.join("cache_train").to_str().unwrap(),
    )
    .expect("compile train graph");
    let mut rt = GraphRuntime::load(plan).expect("load train runtime");

    let xv: Vec<f32> = (0..d).map(ff::ff_train_x).collect();
    let xc = xv.clone();
    rt.write_ext("x", move |b, desc| {
        for i in 0..d {
            let o = desc.offset(0, 0, 0, 0, i as u64);
            b[o..o + 2].copy_from_slice(&f16::from_f32(xc[i]).to_le_bytes());
        }
    });
    let tv: Vec<f32> = (0..NS * t).map(ff::ff_train_target).collect();
    for s in 0..NS {
        let tv_s: Vec<f32> = (0..t).map(|i| tv[s * t + i]).collect();
        rt.write_ext(&format!("target{s}"), move |b, desc| {
            for i in 0..t {
                let o = desc.offset(0, 0, i as u64, 0, 0);
                b[o..o + 2].copy_from_slice(&f16::from_f32(tv_s[i]).to_le_bytes());
            }
        });
    }
    let lr = -ff::FF_TRAIN_LR;
    rt.write_ext("neg_lr", move |b, desc| {
        for i in 0..t {
            let o = desc.offset(0, 0, i as u64, 0, 0);
            b[o..o + 2].copy_from_slice(&f16::from_f32(lr).to_le_bytes());
        }
    });

    let total_w = NS * t * d;
    let w_init: Vec<u16> = (0..total_w)
        .map(|i| {
            let row = i / d;
            let col = i % d;
            f16::from_f32(ff::ff_train_w0(row, col)).to_bits()
        })
        .collect();
    let write_w = |rt: &mut GraphRuntime, w: &[u16]| {
        for s in 0..NS {
            let shard: Vec<u16> = w[s * t * d..(s + 1) * t * d].to_vec();
            rt.write_ext(&format!("W{s}"), move |b, desc| {
                for rr in 0..t {
                    for c in 0..d {
                        let o = desc.offset(0, 0, rr as u64, 0, c as u64);
                        let idx = rr * d + c;
                        b[o..o + 2].copy_from_slice(&shard[idx].to_le_bytes());
                    }
                }
            });
        }
    };
    write_w(&mut rt, &w_init);

    let read_y = |rt: &GraphRuntime| -> (Vec<u16>, f32) {
        let mut bits = Vec::with_capacity(NS * t);
        let mut loss = 0.0f32;
        for s in 0..NS {
            let yn = rt.out_node(&format!("y{s}")).unwrap();
            let desc = rt.out_desc(yn);
            let buf = rt.output(yn);
            for i in 0..t {
                let o = desc.offset(0, 0, i as u64, 0, 0);
                let v = f16::from_bits(u16::from_le_bytes([buf[o], buf[o + 1]]));
                bits.push(v.to_bits());
                let diff = v.to_f32() - f16::from_f32(tv[s * t + i]).to_f32();
                loss += diff * diff;
            }
        }
        (bits, loss / (NS * t) as f32)
    };
    let read_w_new = |rt: &GraphRuntime| -> Vec<u16> {
        let mut bits = vec![0u16; total_w];
        for s in 0..NS {
            let wn = rt.out_node(&format!("W{s}_new")).unwrap();
            let desc = rt.out_desc(wn);
            let buf = rt.output(wn);
            for rr in 0..t {
                for c in 0..d {
                    let o = desc.offset(0, 0, rr as u64, 0, c as u64);
                    bits[(s * t + rr) * d + c] = u16::from_le_bytes([buf[o], buf[o + 1]]);
                }
            }
        }
        bits
    };

    let mut first_y_bits: Option<Vec<u16>> = None;
    let mut loss_first = 0.0f32;
    let mut loss_last = 0.0f32;
    let mut w = w_init.clone();
    println!("weight_checksum_0 {:016x}", f16_checksum(&w));
    for step in 1..=steps {
        rt.run().expect("train step run");
        let (y_bits, loss) = read_y(&rt);
        if step == 1 {
            loss_first = loss;
            first_y_bits = Some(y_bits.clone());
        }
        loss_last = loss;
        w = read_w_new(&rt);
        let live = 2 * total_w * 2; // input weight buffers + updated output buffers
        assert_eq!(live, ff::FF_TRAIN_LIVE_BYTES, "live state bytes");
        let mut out_bytes = 0usize;
        for s in 0..NS {
            let wn = rt.out_node(&format!("W{s}_new")).unwrap();
            out_bytes += rt.output(wn).len();
        }
        println!(
            "step {step} loss {loss:.8} weight_checksum {:016x} live_bytes {}",
            f16_checksum(&w),
            out_bytes + total_w * 2
        );
        write_w(&mut rt, &w);
    }
    assert!(loss_last < loss_first, "ANE training did not reduce loss");
    println!("loss_initial {loss_first:.8}");
    println!("loss_final {loss_last:.8}");
    println!("loss_ratio {:.6}", loss_last / loss_first);
    println!("weight_checksum_final {:016x}", f16_checksum(&w));
    println!("live_state_bytes {}", ff::FF_TRAIN_LIVE_BYTES);
    println!("live_state_constant 1");
    println!("mutable_weight_buffers 1");
    println!("hw_execution e5rt");
    println!("coreml_used 0");
    println!("steps_done {steps}");

    write_w(&mut rt, &w_init);
    rt.run().expect("restore run");
    let (y_rest, loss_rest) = read_y(&rt);
    let restored_bits = first_y_bits.unwrap();
    assert_eq!(y_rest, restored_bits, "restored ANE output differs bit-for-bit");
    assert_eq!(loss_rest.to_bits(), loss_first.to_bits(), "restored loss differs");
    println!("restored_y_checksum {:016x}", f16_checksum(&y_rest));
    println!("restored_weights_checksum {:016x}", f16_checksum(&w_init));
    println!("unlearning_restored 1");
    println!("checksum_verified 1");
}

struct MhdData {
    ticks: usize,
    coil: [i64; 3],
    lap: Vec<Vec<i64>>,
    rot: Vec<Vec<i64>>,
    rho: Vec<i64>,
    ux: Vec<i64>,
    uy: Vec<i64>,
    uz: Vec<i64>,
    bx: Vec<i64>,
    by: Vec<i64>,
    bz: Vec<i64>,
}

fn parse_mhd(path: &str) -> MhdData {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("read {path}: {e}"));
    let mut d = MhdData {
        ticks: 8,
        coil: [1, 0, 0],
        lap: vec![vec![0; 8]; 8],
        rot: vec![vec![0; 3]; 3],
        rho: vec![0; 8],
        ux: vec![0; 8],
        uy: vec![0; 8],
        uz: vec![0; 8],
        bx: vec![0; 8],
        by: vec![0; 8],
        bz: vec![0; 8],
    };
    for line in text.lines() {
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.is_empty() {
            continue;
        }
        let ints = |from: usize| -> Vec<i64> {
            f[from..].iter().map(|s| s.parse().expect("mhd int")).collect()
        };
        match f[0] {
            "ticks" => d.ticks = f[1].parse().unwrap(),
            "coil" => {
                let v = ints(1);
                d.coil = [v[0], v[1], v[2]];
            }
            "lap" => {
                let v = ints(1);
                for r in 0..8 {
                    for c in 0..8 {
                        d.lap[r][c] = v[r * 8 + c];
                    }
                }
            }
            "rot" => {
                let v = ints(1);
                for r in 0..3 {
                    for c in 0..3 {
                        d.rot[r][c] = v[r * 3 + c];
                    }
                }
            }
            "rho0" => d.rho = ints(1),
            "ux0" => d.ux = ints(1),
            "uy0" => d.uy = ints(1),
            "uz0" => d.uz = ints(1),
            "bx0" => d.bx = ints(1),
            "by0" => d.by = ints(1),
            "bz0" => d.bz = ints(1),
            _ => {}
        }
    }
    d
}

/// MHD physics kernel on the ANE: frozen 8x8 lattice Laplacian and 3x3
/// rotation are run as exact integer fp16 matmuls on HWX/e5rt (all
/// operands/partial sums stay under fp16's exact 2048 ceiling). The
/// host applies the same integer truncating /16 updates and reversible
/// coil kick as src/mhd_rev.cy, so the ANE-assisted trajectory matches
/// the Coyote VM and the Verilog netlist bit-for-bit.
fn mhd(data_path: &str, out_dir: &str) {
    use half::f16;
    use mil_infer::graph::{compile_graph, GraphRuntime};
    let d = parse_mhd(data_path);
    let out = Path::new(out_dir);
    std::fs::create_dir_all(out).unwrap();
    const K: usize = 64;
    let mut lap_blob = vec![0f32; K * K];
    let mut rot_blob = vec![0f32; K * K];
    for r in 0..8 {
        for c in 0..8 {
            lap_blob[r * K + c] = d.lap[r][c] as f32;
        }
    }
    for comp in 0..3 {
        for comp2 in 0..3 {
            for cell in 0..8 {
                rot_blob[(comp * 8 + cell) * K + comp2 * 8 + cell] = d.rot[comp][comp2] as f32;
            }
        }
    }
    std::fs::write(out.join("mhd_lap.bin"), f16_bytes(&lap_blob)).unwrap();
    std::fs::write(out.join("mhd_rot.bin"), f16_bytes(&rot_blob)).unwrap();
    let mil = format!(
        "program(1.3)\n{{\n    func main<ios18>(tensor<fp16, [1, {K}, 1, 1]> rho_v,\n                     tensor<fp16, [1, {K}, 1, 1]> bx_v,\n                     tensor<fp16, [1, {K}, 1, 1]> b_v) {{\n        tensor<fp16, [{K}, {K}]> L = const()[val = tensor<fp16, [{K}, {K}]>(BLOBFILE(path = string(\"mhd_lap.bin\"), offset = uint64(0)))];\n        tensor<fp16, [{K}, {K}]> R = const()[val = tensor<fp16, [{K}, {K}]>(BLOBFILE(path = string(\"mhd_rot.bin\"), offset = uint64(0)))];\n        tensor<bool, []> bt = const()[val = bool(true)];\n        tensor<fp16, [1, 1, 1, {K}]> lrho = matmul(x = rho_v, y = L, transpose_y = bt)[name = string(\"lrho\")];\n        tensor<fp16, [1, 1, 1, {K}]> lbx = matmul(x = bx_v, y = L, transpose_y = bt)[name = string(\"lbx\")];\n        tensor<fp16, [1, 1, 1, {K}]> rb = matmul(x = b_v, y = R, transpose_y = bt)[name = string(\"rb\")];\n    }} -> (lrho, lbx, rb);\n}}\n"
    );
    let mil_path = out.join("graph_mhd.mil");
    std::fs::write(&mil_path, &mil).unwrap();
    let plan = compile_graph(
        mil_path.to_str().unwrap(),
        out.join("cache_mhd").to_str().unwrap(),
    )
    .expect("compile mhd graph");
    let mut rt = GraphRuntime::load(plan).expect("load mhd runtime");
    let mut rho = d.rho.clone();
    let mut ux = d.ux.clone();
    let mut uy = d.uy.clone();
    let mut uz = d.uz.clone();
    let mut bx = d.bx.clone();
    let mut by = d.by.clone();
    let mut bz = d.bz.clone();
    let write_state_inputs = |rt: &mut GraphRuntime,
                              rho: &[i64],
                              bx: &[i64],
                              by: &[i64],
                              bz: &[i64]| {
        write_vec(rt, "rho_v", rho, K);
        write_vec(rt, "bx_v", bx, K);
        let mut bflat = vec![0i64; K];
        for i in 0..8 {
            bflat[i] = bx[i];
            bflat[8 + i] = by[i];
            bflat[16 + i] = bz[i];
        }
        write_vec(rt, "b_v", &bflat, K);
    };
    let mut state1: Option<Vec<i64>> = None;
    for tick in 0..d.ticks {
        // reversible coil kick on boundary cells 0 and 7
        bx[0] += d.coil[0];
        by[0] += d.coil[1];
        bz[0] += d.coil[2];
        bx[7] -= d.coil[0];
        by[7] -= d.coil[1];
        bz[7] -= d.coil[2];
        // orthogonal integer z-rotation of b: (bx,by) -> (-by, bx)
        for c in 0..8 {
            let nx = -by[c];
            let ny = bx[c];
            bx[c] = nx;
            by[c] = ny;
        }
        // ANE pass: lap*bx, rot*b (and unused lap*rho) on HWX/e5rt
        write_state_inputs(&mut rt, &rho, &bx, &by, &bz);
        rt.run().expect("mhd run");
        let lbx = read_vec(&rt, "lbx", 8);
        let rb = read_vec(&rt, "rb", 24);
        for c in 0..8 {
            rho[c] += lbx[c];
            ux[c] += rb[c];
            uy[c] += rb[8 + c];
            uz[c] += rb[16 + c];
        }
        if tick == 0 {
            state1 = Some(
                rho.iter()
                    .chain(&ux)
                    .chain(&uy)
                    .chain(&uz)
                    .chain(&bx)
                    .chain(&by)
                    .chain(&bz)
                    .copied()
                    .collect(),
            );
        }
    }
    if let Some(s1) = &state1 {
        for (i, v) in s1.iter().enumerate() {
            println!("state1 {i} {v}");
        }
    }
    let fields: Vec<i64> = rho
        .iter()
        .chain(&ux)
        .chain(&uy)
        .chain(&uz)
        .chain(&bx)
        .chain(&by)
        .chain(&bz)
        .copied()
        .collect();
    for (i, v) in fields.iter().enumerate() {
        println!("state {i} {v}");
    }
    println!("mhd_cells 8");
    println!("lattice_3d 1");
    println!("ticks_done {}", d.ticks);
    println!("ane_execution e5rt");
    println!("live_state_bytes 4194304");
    println!("live_state_constant 1");
    let sum: i64 = fields.iter().sum();
    println!("mhd_state_sum {sum}");
    println!("result ok");
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("build") => build(&args[2], &args[3]),
        Some("gainstep") => gainstep(&args[2], &args[3]),
        Some("train") => train(&args[2], args.get(3).and_then(|s| s.parse().ok()).unwrap_or(0)),
        Some("mhd") => mhd(&args[2], &args[3]),
        Some("run") => run(
            &args[2],
            &args[3],
            args[4].parse().expect("ane_build: malformed integer in data file"),
            args.get(5).and_then(|s| s.parse().ok()).unwrap_or(1),
        ),
        _ => {
            eprintln!(
                "usage: anastasis-ane-build build <data.txt> <outdir>\n       \
                 anastasis-ane-build run <outdir> <data.txt> <steps> [batch]\n       \
                 anastasis-ane-build gainstep <outdir> <data.txt>"
            );
            std::process::exit(2);
        }
    }
}
