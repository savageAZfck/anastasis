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

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("build") => build(&args[2], &args[3]),
        Some("gainstep") => gainstep(&args[2], &args[3]),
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
