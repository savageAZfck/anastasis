// anastasis — Phase 20 generator: multi-node spatial-hash shard kernels.
//
// Emits, with no external crates:
//   models/spatial_shard.safetensors — mat, invmat, shard_a, shard_b,
//                                      shard_a_alt (I64 tensors)
//   src/mesh_shard.cy                — two remote `mesh fn` shards that
//                                      dispatch over the Bad Apple mesh
//                                      wire (two meshnodes), forward +
//                                      inverse bit-exact, with cross-
//                                      boundary coupling and sensitivity.
//
// The 16 lanes of a shard are:
//   0..5   two atom positions (x,y,z each)
//   6..11  two atom velocities
//   12..14 peer boundary atom position
//   15     shard id (held constant)
//
// The step is x @ mat (row-vector convention): kick (velocities read
// positions and the peer boundary) followed by drift (positions read
// velocities). Both are unit-triangular integer shears, so mat is
// unimodular and invmat @ mat = I exactly.

use std::io::Write;

const N: usize = 16;

type Mat = [[i64; N]; N];

fn ident() -> Mat {
    let mut m = [[0i64; N]; N];
    for i in 0..N {
        m[i][i] = 1;
    }
    m
}

fn matmul(a: &Mat, b: &Mat) -> Mat {
    let mut c = [[0i64; N]; N];
    for i in 0..N {
        for k in 0..N {
            if a[i][k] == 0 {
                continue;
            }
            for j in 0..N {
                c[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    c
}

fn matvec(x: &[i64; N], m: &Mat) -> [i64; N] {
    // Column convention: y[i] = sum_j m[i][j] * x[j].
    let mut y = [0i64; N];
    for i in 0..N {
        for j in 0..N {
            y[i] += m[i][j] * x[j];
        }
    }
    y
}

fn flat(m: &Mat) -> Vec<i64> {
    let mut v = Vec::with_capacity(N * N);
    for row in m {
        v.extend_from_slice(row);
    }
    v
}

fn safetensors(tensors: &[(&str, Vec<i64>, Vec<i64>)]) -> Vec<u8> {
    let mut header = String::from("{");
    let mut data: Vec<u8> = Vec::new();
    for (idx, (name, shape, vals)) in tensors.iter().enumerate() {
        if idx > 0 {
            header.push(',');
        }
        let off0 = data.len();
        for v in vals {
            data.extend_from_slice(&v.to_le_bytes());
        }
        let off1 = data.len();
        let shape_s = shape
            .iter()
            .map(|d| d.to_string())
            .collect::<Vec<_>>()
            .join(",");
        header.push_str(&format!(
            "\"{name}\":{{\"dtype\":\"I64\",\"shape\":[{shape_s}],\"data_offsets\":[{off0},{off1}]}}"
        ));
    }
    header.push('}');
    let hb = header.as_bytes();
    let mut out = Vec::with_capacity(8 + hb.len() + data.len());
    out.extend_from_slice(&(hb.len() as u64).to_le_bytes());
    out.extend_from_slice(hb);
    out.extend_from_slice(&data);
    out
}

fn main() {
    // Layout: p0(0..3), p1(3..6), v0(6..9), v1(9..12), boundary(12..15), id(15)
    // Column convention: row = output lane, col = input lane.
    // Kick K: velocities read positions and the peer boundary.
    let mut k = ident();
    for c in 0..3usize {
        // v0 += p1 - p0 + boundary ; v1 += p0 - p1 + boundary
        k[6 + c][3 + c] += 1;
        k[6 + c][c] -= 1;
        k[6 + c][12 + c] += 1;
        k[9 + c][c] += 1;
        k[9 + c][3 + c] -= 1;
        k[9 + c][12 + c] += 1;
    }
    // Drift D: positions read velocities.
    let mut d = ident();
    for c in 0..3usize {
        // p0 += v0 ; p1 += v1
        d[c][6 + c] += 1;
        d[3 + c][9 + c] += 1;
    }
    // Forward applies kick then drift: A = D * K.
    let t = matmul(&d, &k);

    let mut ki = ident();
    for c in 0..3usize {
        ki[6 + c][3 + c] -= 1;
        ki[6 + c][c] += 1;
        ki[6 + c][12 + c] -= 1;
        ki[9 + c][c] -= 1;
        ki[9 + c][3 + c] += 1;
        ki[9 + c][12 + c] -= 1;
    }
    let mut di = ident();
    for c in 0..3usize {
        di[c][6 + c] -= 1;
        di[3 + c][9 + c] -= 1;
    }
    // Inverse applies D^-1 then K^-1: A^-1 = K^-1 * D^-1.
    let tinv = matmul(&ki, &di);

    let p = matmul(&t, &tinv);
    let eye = ident();
    assert!(p == eye, "mat is not invertible");

    let mut shard_a = [0i64; N];
    shard_a[0..6].copy_from_slice(&[100, 120, 140, 180, 200, 220]);
    shard_a[6..12].copy_from_slice(&[1, -2, 3, -1, 2, -3]);
    shard_a[12..15].copy_from_slice(&[300, 320, 340]);
    shard_a[15] = 1;

    let mut shard_b = [0i64; N];
    shard_b[0..6].copy_from_slice(&[300, 320, 340, 380, 400, 420]);
    shard_b[6..12].copy_from_slice(&[2, -1, 1, -2, 1, -2]);
    shard_b[12..15].copy_from_slice(&[180, 200, 220]);
    shard_b[15] = 2;

    let mut shard_a_alt = shard_a;
    shard_a_alt[12] += 1;

    let a1 = matvec(&shard_a, &t);
    let alt1 = matvec(&shard_a_alt, &t);
    let sens = if a1[6] != alt1[6] { 1 } else { 0 };

    let st = safetensors(&[
        ("mat", vec![N as i64, N as i64], flat(&t)),
        ("invmat", vec![N as i64, N as i64], flat(&tinv)),
        ("shard_a", vec![N as i64], shard_a.to_vec()),
        ("shard_b", vec![N as i64], shard_b.to_vec()),
        ("shard_a_alt", vec![N as i64], shard_a_alt.to_vec()),
    ]);
    std::fs::write("models/spatial_shard.safetensors", &st).expect("write safetensors");

    let src = r#"// anastasis — Phase 20: multi-node spatial-hash shards over the mesh wire.
//
// Two 16-lane shards (shard_a, shard_b) execute `mesh fn shard_step`
// on treaty'd meshnodes; `mesh fn shard_inv` rewinds both bit-exactly.
// Each shard carries the peer's boundary atom position in lanes 12..14,
// so the velocity kick depends on the other shard (non-zero boundary
// sensitivity), while the composed map is an exact unimodular integer
// shear (mat @ invmat = I). No float consumes the state: the mesh wire
// transports little-endian f32 payloads, but every value stays well
// inside the 2^24 exact-integer domain (all lanes are small integers).
// GENERATED by tools/gen_spatial.rs — edit the generator, not this file.

param mat: frozen i64[16, 16] @ "models/spatial_shard.safetensors::mat"
param invmat: frozen i64[16, 16] @ "models/spatial_shard.safetensors::invmat"
param shard_a: frozen i64[16] @ "models/spatial_shard.safetensors::shard_a"
param shard_b: frozen i64[16] @ "models/spatial_shard.safetensors::shard_b"
param shard_a_alt: frozen i64[16] @ "models/spatial_shard.safetensors::shard_a_alt"

mesh fn shard_step(x: i64[16]) -> i64[16] {
    return x @ mat;
}

mesh fn shard_inv(x: i64[16]) -> i64[16] {
    return x @ invmat;
}

host fn main() -> i64 {
    print("anastasis mesh shard");
    print("lanes", 16);
    print("shards", 2);
    print("mesh_calls", 5);
    let a1 = shard_step(shard_a);
    let b1 = shard_step(shard_b);
    let alt = shard_step(shard_a_alt);
    var sens = 0;
    if a1[6] != alt[6] { sens = 1; }
    let a0 = shard_inv(a1);
    let b0 = shard_inv(b1);
    var ok = 1;
    var i = 0;
    while i < 16 {
        if a0[i] != shard_a[i] { ok = 0; }
        if b0[i] != shard_b[i] { ok = 0; }
        i += 1;
    }
    var link = 1;
    var c = 0;
    while c < 3 {
        if shard_a[12 + c] != shard_b[c] { link = 0; }
        if shard_b[12 + c] != shard_a[3 + c] { link = 0; }
        c += 1;
    }
    print("boundary_sensitivity", sens);
    print("boundary_linked", link);
    print("recovered", ok);
    i = 0;
    while i < 16 { print("final", i, a1[i]); i += 1; }
    i = 0;
    while i < 16 { print("final_b", i, b1[i]); i += 1; }
    var verified = 0;
    if sens == 1 && link == 1 && ok == 1 { verified = 1; }
    print("verified", verified);
    if verified == 1 {
        print("result ok");
        return 0;
    }
    print("result invalid");
    return 1;
}
"#;
    let mut f = std::fs::File::create("src/mesh_shard.cy").expect("create src/mesh_shard.cy");
    f.write_all(src.as_bytes()).expect("write src/mesh_shard.cy");

    println!("wrote models/spatial_shard.safetensors ({} bytes)", st.len());
    println!("wrote src/mesh_shard.cy ({} bytes)", src.len());
    println!("matrix_reversible 1");
    println!("boundary_sensitivity_expected {}", sens);
    println!("expected_a1 {}", a1.map(|v| v.to_string()).join(" "));
}
