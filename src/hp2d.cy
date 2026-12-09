// anastasis — Phase 1: a 2D HP lattice protein you can run backward.
//
// The reversible kernel is one XOR. A move is a packed
// (direction-delta, accept-bit) pair; applying it twice is the identity.
// The Metropolis decision lives in the *context*, so the whole
// trajectory — decisions included — is a compiler-derived bijection.
// Un-fold by replaying the tape backward.
//
// Proof obligations (see tests/prove.sh):
//   revcheck  apply_inv ∘ apply = id
//   revtrain  apply_inv^N ∘ apply^N = id over the whole run
//   rev_emit  NOT/CNOT/Toffoli netlist, garbage_bits = 0
//   therm     Landauer floor 0 J
//   certify   all claims, re-derivable offline

// ---------------------------------------------------------------------------
// The reversible kernel
// ---------------------------------------------------------------------------
//
// `pos` packs one 2-bit direction per bond: 0=E, 1=W, 2=N, 3=S.
// `mv` packs `(delta << 1) | accept`; `delta` is the XOR mask that
// rewrites bond `i` to its new direction. XOR is an involution, so the
// inverse kernel is the same kernel. The branch is a `RevIf`: it is
// lowered to gates by selecting on the accept bit.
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

// ---------------------------------------------------------------------------
// The HP energy model
// ---------------------------------------------------------------------------
//
// E = - (number of non-bonded H–H contacts on the lattice).
// A self-intersecting walk is rejected with a large positive energy.

host fn iabs(a: i64) -> i64 {
    if a < 0 { return 0 - a; }
    return a;
}

host fn energy(pos: i64, seq: [i64]) -> i64 {
    let n = len(seq);

    var xs: [i64] = [];
    var ys: [i64] = [];
    push(xs, 0);
    push(ys, 0);

    var x = 0;
    var y = 0;
    var b = 0;
    while b < n - 1 {
        let d = bitand(shr(pos, 2 * b), 3);
        if d == 0 { x += 1; }
        if d == 1 { x -= 1; }
        if d == 2 { y += 1; }
        if d == 3 { y -= 1; }
        push(xs, x);
        push(ys, y);
        b += 1;
    }

    // self-avoidance
    var valid = 1;
    var i = 0;
    while i < n {
        var j = 0;
        while j < i {
            if xs[i] == xs[j] {
                if ys[i] == ys[j] { valid = 0; }
            }
            j += 1;
        }
        i += 1;
    }
    if valid == 0 { return 1000000; }

    // non-bonded H–H contacts
    var e = 0;
    i = 0;
    while i < n {
        var j = 0;
        while j < i {
            if i - j > 1 {
                let dx = iabs(xs[i] - xs[j]);
                let dy = iabs(ys[i] - ys[j]);
                if dx + dy == 1 {
                    if seq[i] == 1 && seq[j] == 1 { e -= 1; }
                }
            }
            j += 1;
        }
        i += 1;
    }
    return e;
}

// ---------------------------------------------------------------------------
// The fold
// ---------------------------------------------------------------------------

host fn main() -> i64 {
    // A 20-residue HP sequence (H = 1, P = 0).
    var seq: [i64] = [1,0,0,1,1,0,1,1,0,1,0,0,1,1,0,1,0,1,1,0];
    let n = len(seq);
    let steps = 200000;
    let seed = 123456789;

    var pos = 0;          // straight chain along +x
    var tape: [i64] = []; // the recorded move/decision stream
    var best = energy(pos, seq);
    var best_pos = pos;
    var accepted = 0;
    var rng = seed;

    // ---- fold (reversible Monte Carlo) ----
    var step = 0;
    while step < steps {
        // 32-bit LCG: deterministic, no overflow, no hidden state.
        rng = bitand(rng * 1103515245 + 12345, 2147483647);

        let i = (shr(rng, 8)) % (n - 1);
        let old = bitand(shr(pos, 2 * i), 3);
        let nd = (shr(rng, 3)) % 4;
        let delta = shl(bitxor(old, nd), 2 * i);

        // Evaluate the trial move at the kernel level, then decide.
        let trial = apply(pos, bitor(shl(delta, 1), 1));
        let e_old = energy(pos, seq);
        let e_new = energy(trial, seq);

        var accept = 0;
        // Reject self-intersecting trials outright; then run the
        // constant-temperature Metropolis filter.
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
        if e < best { best = e; best_pos = pos; }
        step += 1;
    }

    // ---- un-fold: replay the tape backward ----
    var recovered = pos;
    var k = len(tape);
    while k > 0 {
        k -= 1;
        recovered = uncall apply(recovered, tape[k]);
    }

    var ok = 0;
    if recovered == 0 { ok = 1; }
    if ok == 0 { return 0; } // fail closed

    // ---- report ----
    print("anastasis hp2d");
    print("residues", n);
    print("steps", steps);
    print("seed", seed);
    print("final_pos", pos);
    print("final_energy", energy(pos, seq));
    print("best_pos", best_pos);
    print("best_energy", best);
    print("accepted", accepted);
    print("recovered", ok);

    // Final and best conformations, for the renderer.
    var xf = 0;
    var yf = 0;
    var xb = 0;
    var yb = 0;
    print("coord", 0, 0, 0);
    print("best_coord", 0, 0, 0);
    var b = 0;
    while b < n - 1 {
        let df = bitand(shr(pos, 2 * b), 3);
        if df == 0 { xf += 1; }
        if df == 1 { xf -= 1; }
        if df == 2 { yf += 1; }
        if df == 3 { yf -= 1; }

        let db = bitand(shr(best_pos, 2 * b), 3);
        if db == 0 { xb += 1; }
        if db == 1 { xb -= 1; }
        if db == 2 { yb += 1; }
        if db == 3 { yb -= 1; }

        print("coord", b + 1, xf, yf);
        print("best_coord", b + 1, xb, yb);
        b += 1;
    }

    return ok;
}
