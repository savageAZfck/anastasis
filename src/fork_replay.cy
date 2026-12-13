// fork_replay — counterfactual physics on a reversible tape.
//
// One trajectory, two futures. Phase A folds 50,000 steps on the
// stock HP energy and records the move tape. At the fork point the
// run branches deterministically (same RNG state):
//   baseline:       50,000 more steps on the stock energy
//   counterfactual: 50,000 steps with one H-H contact (6,15) weighted
//                   x4 — a different force law, same kernel, same tape
//                   discipline.
// Both branches rewind by uncall to the fork conformation exactly,
// and the baseline branch continues back to the birth rod. The
// divergence is measured in changed bonds and in original-energy
// terms, and pinned by the harness digest (tests/prove_fork.sh).
// This is eidolon-style counterfactual replay (fork hash-chained
// history, replay under an alternate policy, sign the divergence)
// realized on a molecular trajectory: "what if this contact were
// stronger" — answered with a proof, not a re-simulation anecdote.

rev host fn apply(pos: i64, mv: i64) -> i64 {
    var s = pos;
    let delta = shr(mv, 1);
    let accept = bitand(mv, 1);
    if accept == 1 {
        s ^= delta;
    } else {
        s ^= 0;
    } fi (accept == 1);
    return s;
}

host fn iabs(a: i64) -> i64 {
    if a < 0 { return 0 - a; }
    return a;
}

// HP energy with one weighted contact (wi,wj) at integer weight wmul.
// wmul = 1 reproduces the stock hp3d energy exactly.
host fn energy_w(pos: i64, seq: [i64], wi: i64, wj: i64, wmul: i64) -> i64 {
    let n = len(seq);
    var xs: [i64] = [];
    var ys: [i64] = [];
    var zs: [i64] = [];
    push(xs, 0);
    push(ys, 0);
    push(zs, 0);
    var x = 0;
    var y = 0;
    var z = 0;
    var b = 0;
    while b < n - 1 {
        let d = bitand(shr(pos, 3 * b), 7);
        if d == 0 { x += 1; }
        if d == 1 { x -= 1; }
        if d == 2 { y += 1; }
        if d == 3 { y -= 1; }
        if d == 4 { z += 1; }
        if d == 5 { z -= 1; }
        push(xs, x);
        push(ys, y);
        push(zs, z);
        b += 1;
    }
    var valid = 1;
    var i = 0;
    while i < n {
        var j = 0;
        while j < i {
            if xs[i] == xs[j] {
                if ys[i] == ys[j] {
                    if zs[i] == zs[j] { valid = 0; }
                }
            }
            j += 1;
        }
        i += 1;
    }
    if valid == 0 { return 1000000; }
    var e = 0;
    i = 0;
    while i < n {
        var j = 0;
        while j < i {
            if i - j > 1 {
                let dx = iabs(xs[i] - xs[j]);
                let dy = iabs(ys[i] - ys[j]);
                let dz = iabs(zs[i] - zs[j]);
                if dx + dy + dz == 1 {
                    if seq[i] == 1 && seq[j] == 1 {
                        var w = 1;
                        if i == wi {
                            if j == wj { w = wmul; }
                        }
                        if j == wi {
                            if i == wj { w = wmul; }
                        }
                        e -= w;
                    }
                }
            }
            j += 1;
        }
        i += 1;
    }
    return e;
}

host fn main() -> i64 {
    var seq: [i64] = [1,0,0,1,1,0,1,1,0,1,0,0,1,1,0,1,0,1,1,0,1];
    let n = len(seq);
    let seg = 50000;
    var rng = 123456789;

    // ---- segment A: stock fold to the fork point ----
    var pos = 0;
    var tape_a: [i64] = [];
    var e_cur = energy_w(pos, seq, 6, 15, 1);
    var step = 0;
    while step < seg {
        rng = bitand(rng * 1103515245 + 12345, 2147483647);
        let i = (shr(rng, 8)) % (n - 1);
        let old = bitand(shr(pos, 3 * i), 7);
        let nd = (shr(rng, 3)) % 6;
        let delta = shl(bitxor(old, nd), 3 * i);
        let trial = apply(pos, bitor(shl(delta, 1), 1));
        let e_new = energy_w(trial, seq, 6, 15, 1);
        var accept = 0;
        if e_new < 1000000 {
            if e_new <= e_cur {
                accept = 1;
            } else {
                let r = (shr(rng, 11)) % 1000;
                if r < 50 { accept = 1; }
            }
        }
        let mv = bitor(shl(delta, 1), accept);
        push(tape_a, mv);
        pos = apply(pos, mv);
        if accept == 1 { e_cur = e_new; }
        step += 1;
    }
    let fork_pos = pos;
    let fork_rng = rng;
    let fork_e = e_cur;
    print("FORK", seg, fork_pos, fork_e);

    // ---- baseline branch ----
    var tape_b: [i64] = [];
    step = 0;
    while step < seg {
        rng = bitand(rng * 1103515245 + 12345, 2147483647);
        let i = (shr(rng, 8)) % (n - 1);
        let old = bitand(shr(pos, 3 * i), 7);
        let nd = (shr(rng, 3)) % 6;
        let delta = shl(bitxor(old, nd), 3 * i);
        let trial = apply(pos, bitor(shl(delta, 1), 1));
        let e_new = energy_w(trial, seq, 6, 15, 1);
        var accept = 0;
        if e_new < 1000000 {
            if e_new <= e_cur {
                accept = 1;
            } else {
                let r = (shr(rng, 11)) % 1000;
                if r < 50 { accept = 1; }
            }
        }
        let mv = bitor(shl(delta, 1), accept);
        push(tape_b, mv);
        pos = apply(pos, mv);
        if accept == 1 { e_cur = e_new; }
        step += 1;
    }
    let pos_base = pos;
    let e_base = e_cur;
    print("BASELINE", pos_base, e_base);

    // ---- counterfactual branch: contact (6,15) weighted x4 ----
    pos = fork_pos;
    rng = fork_rng;
    e_cur = energy_w(pos, seq, 6, 15, 4);
    var tape_c: [i64] = [];
    step = 0;
    while step < seg {
        rng = bitand(rng * 1103515245 + 12345, 2147483647);
        let i = (shr(rng, 8)) % (n - 1);
        let old = bitand(shr(pos, 3 * i), 7);
        let nd = (shr(rng, 3)) % 6;
        let delta = shl(bitxor(old, nd), 3 * i);
        let trial = apply(pos, bitor(shl(delta, 1), 1));
        let e_new = energy_w(trial, seq, 6, 15, 4);
        var accept = 0;
        if e_new < 1000000 {
            if e_new <= e_cur {
                accept = 1;
            } else {
                let r = (shr(rng, 11)) % 1000;
                if r < 50 { accept = 1; }
            }
        }
        let mv = bitor(shl(delta, 1), accept);
        push(tape_c, mv);
        pos = apply(pos, mv);
        if accept == 1 { e_cur = e_new; }
        step += 1;
    }
    let pos_cf = pos;
    let e_cf_weighted = e_cur;
    let e_cf_stock = energy_w(pos_cf, seq, 6, 15, 1);
    print("COUNTERFACTUAL", pos_cf, e_cf_weighted, e_cf_stock);

    // ---- divergence measurement ----
    var bond_diff = 0;
    var b = 0;
    while b < n - 1 {
        let db = bitand(shr(pos_base, 3 * b), 7);
        let dc = bitand(shr(pos_cf, 3 * b), 7);
        if db != dc { bond_diff += 1; }
        b += 1;
    }
    print("bond_divergence", bond_diff);
    print("energy_base_stock", e_base);
    print("energy_cf_stock", e_cf_stock);

    // ---- rewind counterfactual branch to the fork, exactly ----
    var rec = pos_cf;
    var k = len(tape_c);
    while k > 0 {
        k -= 1;
        rec = uncall apply(rec, tape_c[k]);
    }
    var ok_cf = 0;
    if rec == fork_pos { ok_cf = 1; }
    print("cf_rewind_to_fork =", ok_cf);

    // ---- rewind baseline branch to the fork, then to birth ----
    rec = pos_base;
    k = len(tape_b);
    while k > 0 {
        k -= 1;
        rec = uncall apply(rec, tape_b[k]);
    }
    var ok_base = 0;
    if rec == fork_pos { ok_base = 1; }
    print("base_rewind_to_fork =", ok_base);
    k = len(tape_a);
    while k > 0 {
        k -= 1;
        rec = uncall apply(rec, tape_a[k]);
    }
    var ok_birth = 0;
    if rec == 0 { ok_birth = 1; }
    print("recovered", ok_birth);
    if ok_cf == 1 && ok_base == 1 && ok_birth == 1 { return 1; }
    return 0;
}
