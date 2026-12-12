//! anastasis-ane-build — Phase 12: compile the packed tensor MD step to a
//! CoreML graph for Apple silicon execution.
//!
//!   anastasis-ane-build build <data.txt> <out.mlpackage>
//!   anastasis-ane-build run <compiled.mlmodelc> <units> <data.txt> <steps>
//!
//! The graph is one exact velocity-Verlet step over fp32 state tensors
//! [1, n, 3] (positions and velocities as separate inputs): gather the
//! spring pairs, subtract the rest vectors, scale by the per-term gain
//! factors (powers of two, exact in fp32), scatter-add ± impulses, drift
//! by floor_div 32 (the arithmetic >> 5 of the integer kernel), and
//! repeat the force at the new positions. Every intermediate is an
//! integer well inside fp32's exact range (|v| < 2^24, asserted by the
//! harness against the Coyote reference trajectory), so the silicon
//! result must match the Coyote integer kernel bit-for-bit — and
//! prove12.sh checks exactly that on CPU, GPU, and ANE-requested plans.
//!
//! All constants come from the Coyote-generated data file
//! (examples/offlattice_tensor_data.txt). No numbers are hard-coded.

use mil_spec::*;
use std::collections::HashMap;
use std::path::Path;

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
        match f[0] {
            "n_terms" => d.n_terms = f[1].parse().unwrap(),
            "n_residues" => d.n_res = f[1].parse().unwrap(),
            "rest" => d.rest.push([
                f[2].parse().unwrap(),
                f[3].parse().unwrap(),
                f[4].parse().unwrap(),
            ]),
            "pairs" => d.pairs.push([f[2].parse().unwrap(), f[3].parse().unwrap()]),
            "ttype" => d.ttype.push(f[2].parse().unwrap()),
            "gains" => {
                d.gains = f[1..].iter().map(|s| s.parse().unwrap()).collect();
            }
            "coord" => d.coords.push([
                f[2].parse().unwrap(),
                f[3].parse().unwrap(),
                f[4].parse().unwrap(),
            ]),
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

fn vt32(shape: &[i64]) -> ValueType {
    ValueType::Tensor(TensorType {
        dtype: DType::Fp32,
        shape: shape.to_vec(),
    })
}

fn vti32(shape: &[i64]) -> ValueType {
    ValueType::Tensor(TensorType {
        dtype: DType::Int32,
        shape: shape.to_vec(),
    })
}

fn konst_f32t(b: &mut Block, name: &str, shape: &[i64], vs: &[f32]) {
    b.op(
        "const",
        vec![],
        vec![(name, vt32(shape))],
        vec![("val".into(), Value::Imm(vt32(shape), Immediate::Floats(vs.to_vec())))],
    );
}

fn konst_i32t(b: &mut Block, name: &str, shape: &[i64], vs: &[i32]) {
    b.op(
        "const",
        vec![],
        vec![(name, vti32(shape))],
        vec![("val".into(), Value::Imm(vti32(shape), Immediate::Ints(vs.to_vec())))],
    );
}

fn binop(b: &mut Block, ty: &str, x: &str, y: &str, out: &str, shape: &[i64]) {
    b.op(
        ty,
        vec![("x".into(), bind(x).1), ("y".into(), bind(y).1)],
        vec![(out, vt32(shape))],
        vec![],
    );
}

fn gather(
    b: &mut Block,
    x: &str,
    idx: &str,
    vi: &str,
    out: &str,
    out_shape: &[i64],
) {
    b.op(
        "gather_nd",
        vec![
            ("x".into(), bind(x).1),
            ("indices".into(), bind(idx).1),
            ("validate_indices".into(), bind(vi).1),
        ],
        vec![(out, vt32(out_shape))],
        vec![],
    );
}

fn scatter_add(
    b: &mut Block,
    data: &str,
    idx: &str,
    upd: &str,
    mode: &str,
    vi: &str,
    out: &str,
    out_shape: &[i64],
) {
    b.op(
        "scatter_nd",
        vec![
            ("data".into(), bind(data).1),
            ("indices".into(), bind(idx).1),
            ("updates".into(), bind(upd).1),
            ("mode".into(), bind(mode).1),
            ("validate_indices".into(), bind(vi).1),
        ],
        vec![(out, vt32(out_shape))],
        vec![],
    );
}

/// One force evaluation at `pos`: returns the [1, n, 3] force tensor name.
#[allow(clippy::too_many_arguments)]
fn force(
    b: &mut Block,
    pos: &str,
    tag: &str,
    idx_i: &str,
    idx_j: &str,
    rest: &str,
    gain: &str,
    zeros: &str,
    neg1: &str,
    mode: &str,
    vi: &str,
    shape3: &[i64],
    term_shape: &[i64],
) -> String {
    let pi = format!("{tag}_pi");
    let pj = format!("{tag}_pj");
    let dd = format!("{tag}_d");
    let dr = format!("{tag}_dr");
    let fc = format!("{tag}_fc");
    let nfc = format!("{tag}_nfc");
    let fi = format!("{tag}_fi");
    let fj = format!("{tag}_fj");
    let f = format!("{tag}_f");
    gather(b, pos, idx_i, vi, &pi, term_shape);
    gather(b, pos, idx_j, vi, &pj, term_shape);
    binop(b, "sub", &pj, &pi, &dd, term_shape);
    binop(b, "sub", &dd, rest, &dr, term_shape);
    binop(b, "mul", &dr, gain, &fc, term_shape);
    binop(b, "mul", &fc, neg1, &nfc, term_shape);
    scatter_add(b, zeros, idx_i, &fc, mode, vi, &fi, shape3);
    scatter_add(b, zeros, idx_j, &nfc, mode, vi, &fj, shape3);
    binop(b, "add", &fi, &fj, &f, shape3);
    f
}

fn build(data_path: &str, out: &str, batch: i64) {
    let d = parse_data(data_path);
    let n = d.n_res as i64;
    let t = d.n_terms as i64;
    let shape3: Vec<i64> = vec![batch, n, 3];
    let term_shape: Vec<i64> = vec![batch, t, 3];
    let const_term_shape: Vec<i64> = vec![1, t, 3];

    let mut b = Block::new();
    // index consts: [batch, atom] pairs for gather_nd/scatter_nd.
    let mut idx_i: Vec<i32> = Vec::new();
    let mut idx_j: Vec<i32> = Vec::new();
    for bb in 0..batch {
        for k in 0..d.n_terms {
            idx_i.push(bb as i32);
            idx_i.push(d.pairs[k][0] as i32);
            idx_j.push(bb as i32);
            idx_j.push(d.pairs[k][1] as i32);
        }
    }
    konst_i32t(&mut b, "idx_i", &[batch, t, 2], &idx_i);
    konst_i32t(&mut b, "idx_j", &[batch, t, 2], &idx_j);
    // rest vectors and per-term gain factors (2^-g for g < 0), fp32 exact
    let mut rest_v: Vec<f32> = Vec::new();
    let mut gain_v: Vec<f32> = Vec::new();
    for k in 0..d.n_terms {
        rest_v.extend(d.rest[k].iter().map(|&v| v as f32));
        let g = d.gains[d.ttype[k] as usize];
        let factor = (1i64 << (-g)) as f32;
        for _ in 0..3 {
            gain_v.push(factor);
        }
    }
    konst_f32t(&mut b, "rest_c", &const_term_shape, &rest_v);
    konst_f32t(&mut b, "gain_c", &const_term_shape, &gain_v);
    konst_f32t(
        &mut b,
        "zeros_c",
        &shape3,
        &vec![0.0; (batch * n * 3) as usize],
    );
    b.konst_f32("neg1", -1.0);
    b.konst_f32("c32", 32.0);
    let mode = b.konst_str("mode_add", "add");
    let vi = b.konst_bool("vi_true", true);

    let f0 = force(
        &mut b, "pos", "f0", "idx_i", "idx_j", "rest_c", "gain_c", "zeros_c",
        "neg1", &mode, &vi, &shape3, &term_shape,
    );
    binop(&mut b, "add", "vel", &f0, "v1", &shape3);
    binop(&mut b, "floor_div", "v1", "c32", "sh", &shape3);
    binop(&mut b, "add", "pos", "sh", "p2", &shape3);
    let f1 = force(
        &mut b, "p2", "f1", "idx_i", "idx_j", "rest_c", "gain_c", "zeros_c",
        "neg1", &mode, &vi, &shape3, &term_shape,
    );
    binop(&mut b, "add", "v1", &f1, "v2", &shape3);
    b.outputs = vec!["p2".to_string(), "v2".to_string()];

    let feat = |name: &str| Feature {
        name: name.into(),
        shape: shape3.clone(),
        dtype: DType::Fp32,
        is_state: false,
    };
    let nvt = |name: &str| NVT {
        name: name.into(),
        ty: vt32(&shape3),
    };
    let spec = encode_model(
        &[feat("pos"), feat("vel")],
        &[feat("p2"), feat("v2")],
        &[],
        &b,
        &[nvt("pos"), nvt("vel")],
        &ModelMeta::new(10, "CoreML9").description("anastasis tensor MD step (fp32 exact)"),
    );
    let dir = Path::new(out);
    let _ = std::fs::remove_dir_all(dir);
    write_mlpackage(dir, &spec, None).unwrap_or_else(|e| panic!("write {out}: {e:?}"));
    println!(
        "wrote {out} terms={} residues={} batch={}",
        d.n_terms, d.n_res, batch
    );
}

fn run(model_path: &str, units: &str, data_path: &str, steps: usize, batch: usize) {
    use mil_infer::{ComputeUnits, Input, Model};
    let d = parse_data(data_path);
    let n = d.n_res;
    let cu = match units {
        "ane" => ComputeUnits::CpuAndNeuralEngine,
        "gpu" => ComputeUnits::CpuAndGpu,
        "cpu" => ComputeUnits::CpuOnly,
        other => panic!("unknown units {other}"),
    };
    let model = Model::load(Path::new(model_path), cu).expect("load model");
    let shape3: Vec<i64> = vec![batch as i64, n as i64, 3];
    let lane: Vec<i64> = d.coords.iter().flat_map(|c| c.iter().copied()).collect();
    let mut pos: Vec<i64> = lane.repeat(batch);
    let mut vel: Vec<i64> = vec![0; n * 3 * batch];
    let mut max_abs: i64 = pos.iter().chain(&vel).map(|v| v.abs()).max().unwrap_or(0);
    for _step in 0..steps {
        let to_bytes = |v: &[i64]| -> Vec<u8> {
            v.iter()
                .map(|&x| {
                    assert!(x.abs() < (1 << 24), "state {x} outside fp32 exact domain");
                    x as f32
                })
                .flat_map(|x| x.to_le_bytes())
                .collect()
        };
        let pb = to_bytes(&pos);
        let vb = to_bytes(&vel);
        let pred = model
            .predict(&[
                Input {
                    name: "pos",
                    shape: &shape3,
                    data: &pb,
                    dtype: DType::Fp32,
                },
                Input {
                    name: "vel",
                    shape: &shape3,
                    data: &vb,
                    dtype: DType::Fp32,
                },
            ])
            .expect("predict");
            let mut by_name: HashMap<&str, Vec<f32>> = HashMap::new();
            for o in &pred.outputs {
                by_name.insert(o.name.as_str(), o.values());
            }
            let conv = |vals: &[f32]| -> Vec<i64> {
                vals.iter()
                    .map(|&x| {
                        assert!(x.fract() == 0.0, "non-integer output {x}");
                        x as i64
                    })
                    .collect()
            };
            pos = conv(&by_name["p2"]);
            vel = conv(&by_name["v2"]);
            // every batch lane must stay identical to lane 0
            for lane_i in 1..batch {
                assert_eq!(&pos[lane_i * n * 3..(lane_i + 1) * n * 3], &pos[..n * 3]);
                assert_eq!(&vel[lane_i * n * 3..(lane_i + 1) * n * 3], &vel[..n * 3]);
            }
            max_abs = max_abs.max(pos.iter().chain(&vel).map(|v| v.abs()).max().unwrap_or(0));
    }
    for (i, v) in pos[..n * 3].iter().chain(&vel[..n * 3]).enumerate() {
        println!("state {i} {v}");
    }
    println!("batch {batch}");
    println!("max_abs_state {max_abs}");
    println!("steps_done {steps}");
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("build") => build(
            &args[2],
            &args[3],
            args.get(4).and_then(|s| s.parse().ok()).unwrap_or(1),
        ),
        Some("run") => run(
            &args[2],
            &args[3],
            &args[4],
            args[5].parse().unwrap(),
            args.get(6).and_then(|s| s.parse().ok()).unwrap_or(1),
        ),
        _ => {
            eprintln!(
                "usage: anastasis-ane-build build <data.txt> <out.mlpackage>\n       \
                 anastasis-ane-build run <compiled.mlmodelc> <ane|gpu|cpu> <data.txt> <steps>"
            );
            std::process::exit(2);
        }
    }
}
