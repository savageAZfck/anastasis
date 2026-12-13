// hp3d_video — snapshot-printing copy of src/hp3d.cy for the 3D showcase
// video. Kernel, RNG, tape and unfold are byte-identical in behavior; the
// only additions are SNAPF/SNAPU/BESTAT prints of the packed conformation
// (one i64) every 5,000 steps and whenever the best energy improves.
// Cross-checked: final_pos / best_pos / accepted / recovered match the
// stock program exactly. The shipped kernel stays src/hp3d.cy.
//
// anastasis — Phase 2: a 3D HP lattice protein you can run backward.
//
// 21 residues, 20 bonds, 3 bits per bond (6 directions, 2 codes spare).
// 20 × 3 = 60 bits, so the whole conformation fits in one i64 and the
// reversible kernel stays a single XOR — the same primitive as Phase 1,
// now on a 3D lattice with 6 neighbours per site instead of 4.
//
// The Metropolis decision is recorded, not consumed: a move packs a
// direction delta and an accept bit into one integer, and the kernel is
// an involution. Un-fold by replaying the tape backward.

// directions: 0=+x 1=-x 2=+y 3=-y 4=+z 5=-z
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

host fn energy(pos: i64, seq: [i64]) -> i64 {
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

    // self-avoidance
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

    // non-bonded H–H contacts: Manhattan distance exactly 1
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
                    if seq[i] == 1 && seq[j] == 1 { e -= 1; }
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
    let steps = 300000;
    let seed = 123456789;

    var pos = 0;
    var tape: [i64] = [];
    var best = energy(pos, seq);
    var best_pos = pos;
    var accepted = 0;
    var rng = seed;
    print("SNAPF", 0, pos);

    var step = 0;
    while step < steps {
        rng = bitand(rng * 1103515245 + 12345, 2147483647);

        let i = (shr(rng, 8)) % (n - 1);
        let old = bitand(shr(pos, 3 * i), 7);
        let nd = (shr(rng, 3)) % 6;
        let delta = shl(bitxor(old, nd), 3 * i);

        let trial = apply(pos, bitor(shl(delta, 1), 1));
        let e_old = energy(pos, seq);
        let e_new = energy(trial, seq);

        var accept = 0;
        if e_new < 1000000 {
            if e_new <= e_old {
                accept = 1;
            } else {
                let r = (shr(rng, 11)) % 1000;
                if r < 50 { accept = 1; }
            }
        }

        let mv = bitor(shl(delta, 1), accept);
        push(tape, mv);
        pos = apply(pos, mv);
        if accept == 1 { accepted += 1; }

        let e = energy(pos, seq);
        if e < best { best = e; best_pos = pos; print("BESTAT", step + 1, pos, e); }
        if (step + 1) % 5000 == 0 { print("SNAPF", step + 1, pos); }
        step += 1;
    }

    // un-fold
    var recovered = pos;
    var k = len(tape);
    while k > 0 {
        k -= 1;
        recovered = uncall apply(recovered, tape[k]);
        if k % 5000 == 0 { print("SNAPU", k, recovered); }
    }

    var ok = 0;
    if recovered == 0 { ok = 1; }
    if ok == 0 { return 0; }

    print("anastasis hp3d");
    print("residues", n);
    print("steps", steps);
    print("seed", seed);
    print("final_pos", pos);
    print("final_energy", energy(pos, seq));
    print("best_pos", best_pos);
    print("best_energy", best);
    print("accepted", accepted);
    print("recovered", ok);

    var xf = 0;
    var yf = 0;
    var zf = 0;
    var xb = 0;
    var yb = 0;
    var zb = 0;
    print("coord", 0, 0, 0, 0);
    print("best_coord", 0, 0, 0, 0);
    var b = 0;
    while b < n - 1 {
        let df = bitand(shr(pos, 3 * b), 7);
        if df == 0 { xf += 1; }
        if df == 1 { xf -= 1; }
        if df == 2 { yf += 1; }
        if df == 3 { yf -= 1; }
        if df == 4 { zf += 1; }
        if df == 5 { zf -= 1; }

        let db = bitand(shr(best_pos, 3 * b), 7);
        if db == 0 { xb += 1; }
        if db == 1 { xb -= 1; }
        if db == 2 { yb += 1; }
        if db == 3 { yb -= 1; }
        if db == 4 { zb += 1; }
        if db == 5 { zb -= 1; }

        print("coord", b + 1, xf, yf, zf);
        print("best_coord", b + 1, xb, yb, zb);
        b += 1;
    }

    return ok;
}
