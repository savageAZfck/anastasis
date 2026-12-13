// hp3d_anneal_video — snapshot-printing copy of src/hp3d_anneal.cy for
// the 3D showcase video. Only additions: SNAPF/SNAPU prints of the
// packed conformation every 20,000 steps and BESTAT on improvement.
// Cross-checked against the stock anneal program (final_pos etc.).
//
// anastasis — Phase 2b: the annealed folder. Same reversible kernel as
// hp3d (`apply` is byte-identical; the tape still records one packed
// move integer per step and the unfold is `uncall` down the tape), with
// a stronger host-side folder:
//
//   * move mix: pivot (bond-direction change, as in hp3d) + corner flips
//     (single-residue L-corner moves that stay valid inside compact
//     states where pivots collide) + end moves.
//   * annealing: uphill acceptance probability decays linearly with
//     step fraction; downhill always accepts.
//   * cached current energy: one energy evaluation per step instead of
//     three, self-checked against the full energy() every 100k steps.
//   * checkpoint-free navigation: the unfold verifies it passes exactly
//     through best_pos at best_step (rewind_to_best), then continues to
//     the bit-identical birth conformation (recovered = 1).
//
// Measured on the hp3d sequence (seed 123456789, 2,000,000 steps,
// ~213s interpreted): best_energy -13 at step 1,592,176 (stock hp3d:
// -12 at 300,000 steps), final_energy -10 (stock: -7), rewound exact,
// 4,664 gates / 0 garbage (kernel unchanged; certs/hp3d_anneal*).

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

host fn dir_of(dx: i64, dy: i64, dz: i64) -> i64 {
    if dx == 1 { return 0; }
    if dx == 0 - 1 { return 1; }
    if dy == 1 { return 2; }
    if dy == 0 - 1 { return 3; }
    if dz == 1 { return 4; }
    return 5;
}

host fn dvx(d: i64) -> i64 {
    if d == 0 { return 1; }
    if d == 1 { return 0 - 1; }
    return 0;
}

host fn dvy(d: i64) -> i64 {
    if d == 2 { return 1; }
    if d == 3 { return 0 - 1; }
    return 0;
}

host fn dvz(d: i64) -> i64 {
    if d == 4 { return 1; }
    if d == 5 { return 0 - 1; }
    return 0;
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
    return energy_arrays(xs, ys, zs, seq);
}

host fn energy_arrays(xs: [i64], ys: [i64], zs: [i64], seq: [i64]) -> i64 {
    let n = len(seq);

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
    let steps = 2000000;
    let seed = 123456789;

    var pos = 0;
    var xs: [i64] = [];
    var ys: [i64] = [];
    var zs: [i64] = [];
    var i0 = 0;
    while i0 < n {
        push(xs, i0);
        push(ys, 0);
        push(zs, 0);
        i0 += 1;
    }

    var tape: [i64] = [];
    var e_cur = energy(pos, seq);
    var best = e_cur;
    var best_pos = pos;
    var best_step = 0;
    var accepted = 0;
    var acc_pivot = 0;
    var acc_corner = 0;
    var acc_end = 0;
    var last_best_step = 0;
    var kick_left = 0;
    var rng = seed;
    print("SNAPF", 0, pos);

    var step = 0;
    while step < steps {
        rng = bitand(rng * 1103515245 + 12345, 2147483647);
        let pick = (shr(rng, 8)) % 100;

        var txs: [i64] = [];
        var tys: [i64] = [];
        var tzs: [i64] = [];
        var j = 0;
        while j < n {
            push(txs, xs[j]);
            push(tys, ys[j]);
            push(tzs, zs[j]);
            j += 1;
        }
        var trial_pos = pos;
        var move_kind = 0;

        // corner flip: single-residue L-corner move (share grows as the
        // chain compacts and pivots start colliding)
        let cc = 35 + (25 * step) / steps;
        if pick < cc {
            let i = 1 + ((shr(rng, 3)) % (n - 2));
            let ax = xs[i - 1];
            let ay = ys[i - 1];
            let az = zs[i - 1];
            let bx = xs[i];
            let by = ys[i];
            let bz = zs[i];
            let cx = xs[i + 1];
            let cy = ys[i + 1];
            let cz = zs[i + 1];
            let man = iabs(ax - cx) + iabs(ay - cy) + iabs(az - cz);
            if man == 2 {
                let qx = ax + cx - bx;
                let qy = ay + cy - by;
                let qz = az + cz - bz;
                var occ = 0;
                var m = 0;
                while m < n {
                    if txs[m] == qx {
                        if tys[m] == qy {
                            if tzs[m] == qz { occ = 1; }
                        }
                    }
                    m += 1;
                }
                if occ == 0 {
                    move_kind = 1;
                    txs[i] = qx;
                    tys[i] = qy;
                    tzs[i] = qz;
                    let d1 = dir_of(qx - ax, qy - ay, qz - az);
                    let d2 = dir_of(cx - qx, cy - qy, cz - qz);
                    let o1 = bitand(shr(pos, 3 * (i - 1)), 7);
                    let o2 = bitand(shr(pos, 3 * i), 7);
                    trial_pos = bitxor(bitxor(pos, shl(o1, 3 * (i - 1))), shl(o2, 3 * i));
                    trial_pos = bitxor(bitxor(trial_pos, shl(d1, 3 * (i - 1))), shl(d2, 3 * i));
                }
            }
        }

        // end move: relocate a chain end to a free neighbour of its anchor
        if move_kind == 0 {
            if pick >= cc {
                if pick < cc + 15 {
                    let tail = (shr(rng, 5)) % 2;
                    let d = (shr(rng, 3)) % 6;
                    if tail == 1 {
                        let a = n - 2;
                        let qx = xs[a] + dvx(d);
                        let qy = ys[a] + dvy(d);
                        let qz = zs[a] + dvz(d);
                        var occ = 0;
                        var m = 0;
                        while m < n {
                            if txs[m] == qx {
                                if tys[m] == qy {
                                    if tzs[m] == qz { occ = 1; }
                                }
                            }
                            m += 1;
                        }
                        if occ == 0 {
                            move_kind = 2;
                            txs[n - 1] = qx;
                            tys[n - 1] = qy;
                            tzs[n - 1] = qz;
                            let o = bitand(shr(pos, 3 * (n - 2)), 7);
                            trial_pos = bitxor(bitxor(pos, shl(o, 3 * (n - 2))), shl(d, 3 * (n - 2)));
                        }
                    } else {
                        let qx = xs[1] - dvx(d);
                        let qy = ys[1] - dvy(d);
                        let qz = zs[1] - dvz(d);
                        var occ = 0;
                        var m = 0;
                        while m < n {
                            if txs[m] == qx {
                                if tys[m] == qy {
                                    if tzs[m] == qz { occ = 1; }
                                }
                            }
                            m += 1;
                        }
                        if occ == 0 {
                            move_kind = 2;
                            txs[0] = qx;
                            tys[0] = qy;
                            tzs[0] = qz;
                            let nd = dir_of(xs[1] - qx, ys[1] - qy, zs[1] - qz);
                            let o = bitand(shr(pos, 0), 7);
                            trial_pos = bitxor(bitxor(pos, o), nd);
                        }
                    }
                }
            }
        }

        // pivot: change one bond direction (rotates the suffix rigidly)
        if move_kind == 0 {
            let i = (shr(rng, 8)) % (n - 1);
            let old = bitand(shr(pos, 3 * i), 7);
            let nd = (shr(rng, 3)) % 6;
            let delta = shl(bitxor(old, nd), 3 * i);
            trial_pos = apply(pos, bitor(shl(delta, 1), 1));
            if nd != old {
                let dx = dvx(nd) - dvx(old);
                let dy = dvy(nd) - dvy(old);
                let dz = dvz(nd) - dvz(old);
                var m = i + 1;
                while m < n {
                    txs[m] = txs[m] + dx;
                    tys[m] = tys[m] + dy;
                    tzs[m] = tzs[m] + dz;
                    m += 1;
                }
            }
        }

        let e_new = energy_arrays(txs, tys, tzs, seq);
        var accept = 0;
        if e_new < 1000000 {
            let dE = e_new - e_cur;
            if kick_left > 0 {
                accept = 1;
                kick_left -= 1;
            } else {
                if dE <= 0 {
                    accept = 1;
                } else {
                    let rem = steps - step;
                    let A = (rem * rem * 900000) / (steps * steps);
                    var sh = dE - 1;
                    if sh > 20 { sh = 20; }
                    let thresh = shr(A, sh);
                    let r = (shr(rng, 11)) % 1000000;
                    if r < thresh { accept = 1; }
                }
            }
        }

        let mv = bitor(shl(bitxor(pos, trial_pos), 1), accept);
        push(tape, mv);
        if accept == 1 {
            accepted += 1;
            pos = trial_pos;
            xs = txs;
            ys = tys;
            zs = tzs;
            e_cur = e_new;
            if move_kind == 1 {
                acc_corner += 1;
            } else {
                if move_kind == 2 {
                    acc_end += 1;
                } else {
                    acc_pivot += 1;
                }
            }
            if e_cur < best {
                best = e_cur;
                best_pos = pos;
                best_step = step + 1;
                last_best_step = step + 1;
                print("BESTAT", step + 1, pos, best);
            }
        }
        if kick_left == 0 {
            if step - last_best_step > 200000 {
                if step < (steps * 4) / 5 {
                    kick_left = 2000;
                    last_best_step = step;
                }
            }
        }
        step += 1;
        if step % 20000 == 0 { print("SNAPF", step, pos); }
        if step % 100000 == 0 {
            if e_cur != energy(pos, seq) {
                print("energy_mismatch_at", step);
                return 0;
            }
            print("progress", step, best, e_cur);
        }
    }

    // un-fold, verifying exact passage through best_pos at best_step
    var recovered = pos;
    var hit_best = 0;
    var k = len(tape);
    while k > 0 {
        k -= 1;
        recovered = uncall apply(recovered, tape[k]);
        if k % 20000 == 0 { print("SNAPU", k, recovered); }
        if k == best_step {
            if recovered == best_pos { hit_best = 1; }
        }
    }

    var ok = 0;
    if recovered == 0 { ok = 1; }
    if ok == 0 { return 0; }
    if hit_best == 0 { return 0; }

    print("anastasis hp3d_anneal");
    print("residues", n);
    print("steps", steps);
    print("seed", seed);
    print("final_pos", pos);
    print("final_energy", energy(pos, seq));
    print("best_pos", best_pos);
    print("best_energy", best);
    print("best_step", best_step);
    print("accepted", accepted);
    print("accepted_pivot", acc_pivot);
    print("accepted_corner", acc_corner);
    print("accepted_end", acc_end);
    print("rewind_to_best", hit_best);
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
