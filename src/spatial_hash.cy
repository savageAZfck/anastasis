// ANASTASIS — Phase 20: deterministic spatial-hash cell lists + shard boundary.
//
// Exact integer arithmetic only (no float, sqrt, or external library):
//   * 100,001-atom synthetic macromolecule, cell size 4,096 mA,
//     hash table 65,536 buckets, head/next linked-list cell lists;
//   * pair probing is O(N * occupied neighbours) instead of O(N^2);
//   * brute-force cross-checks: a 64-atom chain (all pairs) and
//     12 sampled atoms of the 100,001-atom complex;
//   * `rev host fn cluster_step` couples two shards across their
//     boundary (A's last atom ↔ B's first atom) with integer shears;
//     `uncall` rewinds 8 steps bit-exactly with zero checkpoints.

// --- two-shard reversible boundary state --------------------------------
struct Cluster {
    ax0: i64, ay0: i64, az0: i64,
    ax1: i64, ay1: i64, az1: i64,
    avx0: i64, avy0: i64, avz0: i64,
    avx1: i64, avy1: i64, avz1: i64,
    bx0: i64, by0: i64, bz0: i64,
    bx1: i64, by1: i64, bz1: i64,
    bvx0: i64, bvy0: i64, bvz0: i64,
    bvx1: i64, bvy1: i64, bvz1: i64,
}

// One exact velocity-Verlet-ish step: each update reads only other
// state variables, never itself, so the composed map is bijective.
rev host fn cluster_step(st: Cluster) -> Cluster {
    var ax0 = st.ax0; var ay0 = st.ay0; var az0 = st.az0;
    var ax1 = st.ax1; var ay1 = st.ay1; var az1 = st.az1;
    var avx0 = st.avx0; var avy0 = st.avy0; var avz0 = st.avz0;
    var avx1 = st.avx1; var avy1 = st.avy1; var avz1 = st.avz1;
    var bx0 = st.bx0; var by0 = st.by0; var bz0 = st.bz0;
    var bx1 = st.bx1; var by1 = st.by1; var bz1 = st.bz1;
    var bvx0 = st.bvx0; var bvy0 = st.bvy0; var bvz0 = st.bvz0;
    var bvx1 = st.bvx1; var bvy1 = st.bvy1; var bvz1 = st.bvz1;

    // shard A internal bond (a0-a1, rest 3800, 80, -40)
    avx0 += ((ax1 - ax0) - 3800) / 16;
    avy0 += ((ay1 - ay0) - 80) / 16;
    avz0 += ((az1 - az0) - (-40)) / 16;
    avx1 -= ((ax1 - ax0) - 3800) / 16;
    avy1 -= ((ay1 - ay0) - 80) / 16;
    avz1 -= ((az1 - az0) - (-40)) / 16;
    // shard B internal bond (b0-b1, rest 3800, 80, -40)
    bvx0 += ((bx1 - bx0) - 3800) / 16;
    bvy0 += ((by1 - by0) - 80) / 16;
    bvz0 += ((bz1 - bz0) - (-40)) / 16;
    bvx1 -= ((bx1 - bx0) - 3800) / 16;
    bvy1 -= ((by1 - by0) - 80) / 16;
    bvz1 -= ((bz1 - bz0) - (-40)) / 16;
    // cross-boundary bond (a1 ↔ b0, rest 3800, 80, -40)
    avx1 += ((bx0 - ax1) - 3800) / 16;
    avy1 += ((by0 - ay1) - 80) / 16;
    avz1 += ((bz0 - az1) - (-40)) / 16;
    bvx0 -= ((bx0 - ax1) - 3800) / 16;
    bvy0 -= ((by0 - ay1) - 80) / 16;
    bvz0 -= ((bz0 - az1) - (-40)) / 16;
    // anchors keep the two-shard cluster bounded
    avx0 -= (ax0 - 0) / 16;
    avy0 -= (ay0 - 100) / 16;
    avz0 -= (az0 - 200) / 16;
    bvx1 -= (bx1 - 11400) / 16;
    bvy1 -= (by1 - 340) / 16;
    bvz1 -= (bz1 - 280) / 16;

    // drift: positions read only velocities
    ax0 += avx0 / 32; ay0 += avy0 / 32; az0 += avz0 / 32;
    ax1 += avx1 / 32; ay1 += avy1 / 32; az1 += avz1 / 32;
    bx0 += bvx0 / 32; by0 += bvy0 / 32; bz0 += bvz0 / 32;
    bx1 += bvx1 / 32; by1 += bvy1 / 32; bz1 += bvz1 / 32;

    return Cluster {
        ax0: ax0, ay0: ay0, az0: az0,
        ax1: ax1, ay1: ay1, az1: az1,
        avx0: avx0, avy0: avy0, avz0: avz0,
        avx1: avx1, avy1: avy1, avz1: avz1,
        bx0: bx0, by0: by0, bz0: bz0,
        bx1: bx1, by1: by1, bz1: bz1,
        bvx0: bvx0, bvy0: bvy0, bvz0: bvz0,
        bvx1: bvx1, bvy1: bvy1, bvz1: bvz1,
    };
}

host fn main() -> i64 {
    print("anastasis spatial hash + shard boundary");
    print("cell_size", 4096);
    print("hash_table", 65536);

    // --- 1. small chain: hash pairs must equal brute-force pairs --------
    let n_small = 64;
    let cell = 4096;
    let tbl = 65536;
    let cut2 = 4096 * 4096;
    var sx: [i64] = [];
    var sy: [i64] = [];
    var sz: [i64] = [];
    var i = 0;
    while i < n_small {
        let t = i * 97 + 13;
        push(sx, (t * 1103 + 7) % 20000);
        push(sy, (t * 2087 + 11) % 20000);
        push(sz, (t * 3089 + 17) % 20000);
        i += 1;
    }
    var shead: [i64] = [];
    var k = 0;
    while k < tbl { push(shead, -1); k += 1; }
    var snxt: [i64] = [];
    i = 0;
    while i < n_small {
        let cx = sx[i] / cell;
        let cy = sy[i] / cell;
        let cz = sz[i] / cell;
        let h = ((cx * 73856093 + cy * 19349663 + cz * 83492791) % tbl + tbl) % tbl;
        push(snxt, shead[h]);
        shead[h] = i;
        i += 1;
    }
    var small_hash = 0;
    i = 0;
    while i < n_small {
        let cx = sx[i] / cell;
        let cy = sy[i] / cell;
        let cz = sz[i] / cell;
        var dx = -1;
        while dx <= 1 {
            var dy = -1;
            while dy <= 1 {
                var dz = -1;
                while dz <= 1 {
                    let h = (((cx + dx) * 73856093 + (cy + dy) * 19349663 + (cz + dz) * 83492791) % tbl + tbl) % tbl;
                    var j = shead[h];
                    while j != -1 {
                        if j > i {
                            let ddx = sx[j] - sx[i];
                            let ddy = sy[j] - sy[i];
                            let ddz = sz[j] - sz[i];
                            if ddx * ddx + ddy * ddy + ddz * ddz <= cut2 { small_hash += 1; }
                        }
                        j = snxt[j];
                    }
                    dz += 1;
                }
                dy += 1;
            }
            dx += 1;
        }
        i += 1;
    }
    var small_brute = 0;
    var a = 0;
    while a < n_small {
        var b = a + 1;
        while b < n_small {
            let ddx = sx[b] - sx[a];
            let ddy = sy[b] - sy[a];
            let ddz = sz[b] - sz[a];
            if ddx * ddx + ddy * ddy + ddz * ddz <= cut2 { small_brute += 1; }
            b += 1;
        }
        a += 1;
    }
    var small_match = 0;
    if small_hash == small_brute { small_match = 1; }
    print("small_atoms", n_small);
    print("small_hash_pairs", small_hash);
    print("small_brute_pairs", small_brute);
    print("small_match", small_match);

    // --- 2. 100,001-atom complex: deterministic spatial hash ------------
    let n_big = 100001;
    var xs: [i64] = [];
    var ys: [i64] = [];
    var zs: [i64] = [];
    i = 0;
    while i < n_big {
        let gx = i % 48;
        let gy = (i / 48) % 48;
        let gz = i / (48 * 48);
        push(xs, gx * 3072 + (i * 1103515245 + 12345) % 1024);
        push(ys, gy * 3072 + (i * 214013 + 2531011) % 1024);
        push(zs, gz * 3072 + (i * 1664525 + 1013904223) % 1024);
        i += 1;
    }
    var head: [i64] = [];
    k = 0;
    while k < tbl { push(head, -1); k += 1; }
    var nxt: [i64] = [];
    i = 0;
    while i < n_big {
        let cx = xs[i] / cell;
        let cy = ys[i] / cell;
        let cz = zs[i] / cell;
        let h = ((cx * 73856093 + cy * 19349663 + cz * 83492791) % tbl + tbl) % tbl;
        push(nxt, head[h]);
        head[h] = i;
        i += 1;
    }
    print("atoms", n_big);
    print("cell_lists", len(nxt));

    var probes = 0;
    var pairs = 0;
    i = 0;
    while i < n_big {
        let cx = xs[i] / cell;
        let cy = ys[i] / cell;
        let cz = zs[i] / cell;
        var dx = -1;
        while dx <= 1 {
            var dy = -1;
            while dy <= 1 {
                var dz = -1;
                while dz <= 1 {
                    let h = (((cx + dx) * 73856093 + (cy + dy) * 19349663 + (cz + dz) * 83492791) % tbl + tbl) % tbl;
                    var j = head[h];
                    while j != -1 {
                        probes += 1;
                        if j > i {
                            let ddx = xs[j] - xs[i];
                            let ddy = ys[j] - ys[i];
                            let ddz = zs[j] - zs[i];
                            if ddx * ddx + ddy * ddy + ddz * ddz <= cut2 { pairs += 1; }
                        }
                        j = nxt[j];
                    }
                    dz += 1;
                }
                dy += 1;
            }
            dx += 1;
        }
        i += 1;
    }
    print("hash_pairs", pairs);
    print("hash_probes", probes);
    let brute_ops = n_big * (n_big - 1) / 2;
    print("brute_force_ops", brute_ops);

    // --- 3. sample atoms against brute force ----------------------------
    var samples: [i64] = [];
    push(samples, 0);
    push(samples, 1);
    push(samples, 2);
    push(samples, 7);
    push(samples, 15);
    push(samples, 31);
    push(samples, 127);
    push(samples, 1024);
    push(samples, 25000);
    push(samples, 50000);
    push(samples, 99999);
    push(samples, 100000);
    var checked = 0;
    var mismatch = 0;
    var si = 0;
    while si < len(samples) {
        let s = samples[si];
        let cx = xs[s] / cell;
        let cy = ys[s] / cell;
        let cz = zs[s] / cell;
        var hc = 0;
        var dx = -1;
        while dx <= 1 {
            var dy = -1;
            while dy <= 1 {
                var dz = -1;
                while dz <= 1 {
                    let h = (((cx + dx) * 73856093 + (cy + dy) * 19349663 + (cz + dz) * 83492791) % tbl + tbl) % tbl;
                    var j = head[h];
                    while j != -1 {
                        if j > s {
                            let ddx = xs[j] - xs[s];
                            let ddy = ys[j] - ys[s];
                            let ddz = zs[j] - zs[s];
                            if ddx * ddx + ddy * ddy + ddz * ddz <= cut2 { hc += 1; }
                        }
                        j = nxt[j];
                    }
                    dz += 1;
                }
                dy += 1;
            }
            dx += 1;
        }
        var bc = 0;
        var j = s + 1;
        while j < n_big {
            let ddx = xs[j] - xs[s];
            let ddy = ys[j] - ys[s];
            let ddz = zs[j] - zs[s];
            if ddx * ddx + ddy * ddy + ddz * ddz <= cut2 { bc += 1; }
            j += 1;
        }
        if hc != bc { mismatch += 1; }
        checked += 1;
        si += 1;
    }
    print("sample_checked", checked);
    print("sample_mismatch", mismatch);

    // --- 4. two-shard reversible boundary step --------------------------
    var init = Cluster {
        ax0: 0, ay0: 100, az0: 200,
        ax1: 3800, ay1: 180, az1: 160,
        avx0: 0, avy0: 0, avz0: 0,
        avx1: 0, avy1: 0, avz1: 0,
        bx0: 7600, by0: 260, bz0: 320,
        bx1: 11400, by1: 340, bz1: 280,
        bvx0: 0, bvy0: 0, bvz0: 0,
        bvx1: 0, bvy1: 0, bvz1: 0,
    };
    var ms = init;
    var t = 0;
    while t < 8 {
        ms = cluster_step(ms);
        t += 1;
    }
    print("cluster_atoms", 4);
    print("cluster_steps", 8);
    t = 0;
    while t < 8 {
        ms = uncall cluster_step(ms);
        t += 1;
    }
    var ok = 1;
    if ms.ax0 != init.ax0 { ok = 0; }
    if ms.ay0 != init.ay0 { ok = 0; }
    if ms.az0 != init.az0 { ok = 0; }
    if ms.ax1 != init.ax1 { ok = 0; }
    if ms.ay1 != init.ay1 { ok = 0; }
    if ms.az1 != init.az1 { ok = 0; }
    if ms.avx0 != init.avx0 { ok = 0; }
    if ms.avy0 != init.avy0 { ok = 0; }
    if ms.avz0 != init.avz0 { ok = 0; }
    if ms.avx1 != init.avx1 { ok = 0; }
    if ms.avy1 != init.avy1 { ok = 0; }
    if ms.avz1 != init.avz1 { ok = 0; }
    if ms.bx0 != init.bx0 { ok = 0; }
    if ms.by0 != init.by0 { ok = 0; }
    if ms.bz0 != init.bz0 { ok = 0; }
    if ms.bx1 != init.bx1 { ok = 0; }
    if ms.by1 != init.by1 { ok = 0; }
    if ms.bz1 != init.bz1 { ok = 0; }
    if ms.bvx0 != init.bvx0 { ok = 0; }
    if ms.bvy0 != init.bvy0 { ok = 0; }
    if ms.bvz0 != init.bvz0 { ok = 0; }
    if ms.bvx1 != init.bvx1 { ok = 0; }
    if ms.bvy1 != init.bvy1 { ok = 0; }
    if ms.bvz1 != init.bvz1 { ok = 0; }
    print("recovered", ok);

    // --- 5. fail-closed aggregate ---------------------------------------
    var verified = 0;
    if small_match == 1 && mismatch == 0 && len(xs) == n_big && ok == 1 { verified = 1; }
    print("verified", verified);
    if verified == 1 {
        print("result ok");
        return 0;
    }
    print("result invalid");
    return 1;
}
