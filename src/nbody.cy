// anastasis — Phase 4: a reversible 3x3 mass-spring membrane.
//
// Nine bodies on a square lattice, nearest-neighbour springs, open
// boundaries. Velocity Verlet in exact fixed point: half kick, drift,
// half kick. The force law is add/sub/shift only, so the whole
// integrator lowers to NOT/CNOT/Toffoli gates. Un-fold by replaying
// the step backward.

struct Grid {
    x0: i64,
    y0: i64,
    vx0: i64,
    vy0: i64,
    x1: i64,
    y1: i64,
    vx1: i64,
    vy1: i64,
    x2: i64,
    y2: i64,
    vx2: i64,
    vy2: i64,
    x3: i64,
    y3: i64,
    vx3: i64,
    vy3: i64,
    x4: i64,
    y4: i64,
    vx4: i64,
    vy4: i64,
    x5: i64,
    y5: i64,
    vx5: i64,
    vy5: i64,
    x6: i64,
    y6: i64,
    vx6: i64,
    vy6: i64,
    x7: i64,
    y7: i64,
    vx7: i64,
    vy7: i64,
    x8: i64,
    y8: i64,
    vx8: i64,
    vy8: i64,
}

rev host fn step(st: Grid) -> Grid {
    var x0 = st.x0;
    var y0 = st.y0;
    var vx0 = st.vx0;
    var vy0 = st.vy0;
    var x1 = st.x1;
    var y1 = st.y1;
    var vx1 = st.vx1;
    var vy1 = st.vy1;
    var x2 = st.x2;
    var y2 = st.y2;
    var vx2 = st.vx2;
    var vy2 = st.vy2;
    var x3 = st.x3;
    var y3 = st.y3;
    var vx3 = st.vx3;
    var vy3 = st.vy3;
    var x4 = st.x4;
    var y4 = st.y4;
    var vx4 = st.vx4;
    var vy4 = st.vy4;
    var x5 = st.x5;
    var y5 = st.y5;
    var vx5 = st.vx5;
    var vy5 = st.vy5;
    var x6 = st.x6;
    var y6 = st.y6;
    var vx6 = st.vx6;
    var vy6 = st.vy6;
    var x7 = st.x7;
    var y7 = st.y7;
    var vx7 = st.vx7;
    var vy7 = st.vy7;
    var x8 = st.x8;
    var y8 = st.y8;
    var vx8 = st.vx8;
    var vy8 = st.vy8;

    // first half kick (positions at t)
    vx0 += shr(x3 + x1 - (shl(x0, 1)), 2) - shl(shr(x3 + x1 - (shl(x0, 1)), 63), 62);
    vy0 += shr(y3 + y1 - (shl(y0, 1)), 2) - shl(shr(y3 + y1 - (shl(y0, 1)), 63), 62);
    vx1 += shr(x4 + x0 + x2 - (shl(x1, 1) + x1), 2) - shl(shr(x4 + x0 + x2 - (shl(x1, 1) + x1), 63), 62);
    vy1 += shr(y4 + y0 + y2 - (shl(y1, 1) + y1), 2) - shl(shr(y4 + y0 + y2 - (shl(y1, 1) + y1), 63), 62);
    vx2 += shr(x5 + x1 - (shl(x2, 1)), 2) - shl(shr(x5 + x1 - (shl(x2, 1)), 63), 62);
    vy2 += shr(y5 + y1 - (shl(y2, 1)), 2) - shl(shr(y5 + y1 - (shl(y2, 1)), 63), 62);
    vx3 += shr(x0 + x6 + x4 - (shl(x3, 1) + x3), 2) - shl(shr(x0 + x6 + x4 - (shl(x3, 1) + x3), 63), 62);
    vy3 += shr(y0 + y6 + y4 - (shl(y3, 1) + y3), 2) - shl(shr(y0 + y6 + y4 - (shl(y3, 1) + y3), 63), 62);
    vx4 += shr(x1 + x7 + x3 + x5 - (shl(x4, 2)), 2) - shl(shr(x1 + x7 + x3 + x5 - (shl(x4, 2)), 63), 62);
    vy4 += shr(y1 + y7 + y3 + y5 - (shl(y4, 2)), 2) - shl(shr(y1 + y7 + y3 + y5 - (shl(y4, 2)), 63), 62);
    vx5 += shr(x2 + x8 + x4 - (shl(x5, 1) + x5), 2) - shl(shr(x2 + x8 + x4 - (shl(x5, 1) + x5), 63), 62);
    vy5 += shr(y2 + y8 + y4 - (shl(y5, 1) + y5), 2) - shl(shr(y2 + y8 + y4 - (shl(y5, 1) + y5), 63), 62);
    vx6 += shr(x3 + x7 - (shl(x6, 1)), 2) - shl(shr(x3 + x7 - (shl(x6, 1)), 63), 62);
    vy6 += shr(y3 + y7 - (shl(y6, 1)), 2) - shl(shr(y3 + y7 - (shl(y6, 1)), 63), 62);
    vx7 += shr(x4 + x6 + x8 - (shl(x7, 1) + x7), 2) - shl(shr(x4 + x6 + x8 - (shl(x7, 1) + x7), 63), 62);
    vy7 += shr(y4 + y6 + y8 - (shl(y7, 1) + y7), 2) - shl(shr(y4 + y6 + y8 - (shl(y7, 1) + y7), 63), 62);
    vx8 += shr(x5 + x7 - (shl(x8, 1)), 2) - shl(shr(x5 + x7 - (shl(x8, 1)), 63), 62);
    vy8 += shr(y5 + y7 - (shl(y8, 1)), 2) - shl(shr(y5 + y7 - (shl(y8, 1)), 63), 62);

    // drift (dt = 1/8)
    x0 += shr(vx0, 3) - shl(shr(vx0, 63), 61);
    y0 += shr(vy0, 3) - shl(shr(vy0, 63), 61);
    x1 += shr(vx1, 3) - shl(shr(vx1, 63), 61);
    y1 += shr(vy1, 3) - shl(shr(vy1, 63), 61);
    x2 += shr(vx2, 3) - shl(shr(vx2, 63), 61);
    y2 += shr(vy2, 3) - shl(shr(vy2, 63), 61);
    x3 += shr(vx3, 3) - shl(shr(vx3, 63), 61);
    y3 += shr(vy3, 3) - shl(shr(vy3, 63), 61);
    x4 += shr(vx4, 3) - shl(shr(vx4, 63), 61);
    y4 += shr(vy4, 3) - shl(shr(vy4, 63), 61);
    x5 += shr(vx5, 3) - shl(shr(vx5, 63), 61);
    y5 += shr(vy5, 3) - shl(shr(vy5, 63), 61);
    x6 += shr(vx6, 3) - shl(shr(vx6, 63), 61);
    y6 += shr(vy6, 3) - shl(shr(vy6, 63), 61);
    x7 += shr(vx7, 3) - shl(shr(vx7, 63), 61);
    y7 += shr(vy7, 3) - shl(shr(vy7, 63), 61);
    x8 += shr(vx8, 3) - shl(shr(vx8, 63), 61);
    y8 += shr(vy8, 3) - shl(shr(vy8, 63), 61);

    // second half kick (positions at t + dt)
    vx0 += shr(x3 + x1 - (shl(x0, 1)), 2) - shl(shr(x3 + x1 - (shl(x0, 1)), 63), 62);
    vy0 += shr(y3 + y1 - (shl(y0, 1)), 2) - shl(shr(y3 + y1 - (shl(y0, 1)), 63), 62);
    vx1 += shr(x4 + x0 + x2 - (shl(x1, 1) + x1), 2) - shl(shr(x4 + x0 + x2 - (shl(x1, 1) + x1), 63), 62);
    vy1 += shr(y4 + y0 + y2 - (shl(y1, 1) + y1), 2) - shl(shr(y4 + y0 + y2 - (shl(y1, 1) + y1), 63), 62);
    vx2 += shr(x5 + x1 - (shl(x2, 1)), 2) - shl(shr(x5 + x1 - (shl(x2, 1)), 63), 62);
    vy2 += shr(y5 + y1 - (shl(y2, 1)), 2) - shl(shr(y5 + y1 - (shl(y2, 1)), 63), 62);
    vx3 += shr(x0 + x6 + x4 - (shl(x3, 1) + x3), 2) - shl(shr(x0 + x6 + x4 - (shl(x3, 1) + x3), 63), 62);
    vy3 += shr(y0 + y6 + y4 - (shl(y3, 1) + y3), 2) - shl(shr(y0 + y6 + y4 - (shl(y3, 1) + y3), 63), 62);
    vx4 += shr(x1 + x7 + x3 + x5 - (shl(x4, 2)), 2) - shl(shr(x1 + x7 + x3 + x5 - (shl(x4, 2)), 63), 62);
    vy4 += shr(y1 + y7 + y3 + y5 - (shl(y4, 2)), 2) - shl(shr(y1 + y7 + y3 + y5 - (shl(y4, 2)), 63), 62);
    vx5 += shr(x2 + x8 + x4 - (shl(x5, 1) + x5), 2) - shl(shr(x2 + x8 + x4 - (shl(x5, 1) + x5), 63), 62);
    vy5 += shr(y2 + y8 + y4 - (shl(y5, 1) + y5), 2) - shl(shr(y2 + y8 + y4 - (shl(y5, 1) + y5), 63), 62);
    vx6 += shr(x3 + x7 - (shl(x6, 1)), 2) - shl(shr(x3 + x7 - (shl(x6, 1)), 63), 62);
    vy6 += shr(y3 + y7 - (shl(y6, 1)), 2) - shl(shr(y3 + y7 - (shl(y6, 1)), 63), 62);
    vx7 += shr(x4 + x6 + x8 - (shl(x7, 1) + x7), 2) - shl(shr(x4 + x6 + x8 - (shl(x7, 1) + x7), 63), 62);
    vy7 += shr(y4 + y6 + y8 - (shl(y7, 1) + y7), 2) - shl(shr(y4 + y6 + y8 - (shl(y7, 1) + y7), 63), 62);
    vx8 += shr(x5 + x7 - (shl(x8, 1)), 2) - shl(shr(x5 + x7 - (shl(x8, 1)), 63), 62);
    vy8 += shr(y5 + y7 - (shl(y8, 1)), 2) - shl(shr(y5 + y7 - (shl(y8, 1)), 63), 62);

    return Grid {
        x0: x0,
        y0: y0,
        vx0: vx0,
        vy0: vy0,
        x1: x1,
        y1: y1,
        vx1: vx1,
        vy1: vy1,
        x2: x2,
        y2: y2,
        vx2: vx2,
        vy2: vy2,
        x3: x3,
        y3: y3,
        vx3: vx3,
        vy3: vy3,
        x4: x4,
        y4: y4,
        vx4: vx4,
        vy4: vy4,
        x5: x5,
        y5: y5,
        vx5: vx5,
        vy5: vy5,
        x6: x6,
        y6: y6,
        vx6: vx6,
        vy6: vy6,
        x7: x7,
        y7: y7,
        vx7: vx7,
        vy7: vy7,
        x8: x8,
        y8: y8,
        vx8: vx8,
        vy8: vy8,
    };
}

host fn main() -> i64 {
    var s = Grid { x0: 0, y0: 0, vx0: 0, vy0: 0, x1: 0, y1: 0, vx1: 0, vy1: 0, x2: 0, y2: 0, vx2: 0, vy2: 0, x3: 0, y3: 0, vx3: 0, vy3: 0, x4: 1048576, y4: 0, vx4: 0, vy4: 0, x5: 0, y5: 0, vx5: 0, vy5: 0, x6: 0, y6: 0, vx6: 0, vy6: 0, x7: 0, y7: 0, vx7: 0, vy7: 0, x8: 0, y8: 0, vx8: 0, vy8: 0 };
    var tape: [i64] = [];
    var t = 0;
    while t < 10000 {
        s = step(s);
        push(tape, 1);
        t += 1;
    }

    print("anastasis nbody");
    print("bodies", 9);
    print("steps", 10000);
    print("final_x4", s.x4);
    print("final_y4", s.y4);
    print("final_vx4", s.vx4);
    print("final_vy4", s.vy4);

    // final mesh, before the inverse
    print("final_coord", 0, s.x0, s.y0);
    print("final_coord", 1, s.x1, s.y1);
    print("final_coord", 2, s.x2, s.y2);
    print("final_coord", 3, s.x3, s.y3);
    print("final_coord", 4, s.x4, s.y4);
    print("final_coord", 5, s.x5, s.y5);
    print("final_coord", 6, s.x6, s.y6);
    print("final_coord", 7, s.x7, s.y7);
    print("final_coord", 8, s.x8, s.y8);

    var k = len(tape);
    while k > 0 {
        k -= 1;
        s = uncall step(s);
    }

    var ok = 0;
    if s.x4 == 1048576 {
        if s.y4 == 0 {
            if s.vx4 == 0 {
                if s.vy4 == 0 { ok = 1; }
            }
        }
    }
    print("recovered", ok);

    // final mesh, for the renderer
    print("coord", 0, s.x0, s.y0);
    print("coord", 1, s.x1, s.y1);
    print("coord", 2, s.x2, s.y2);
    print("coord", 3, s.x3, s.y3);
    print("coord", 4, s.x4, s.y4);
    print("coord", 5, s.x5, s.y5);
    print("coord", 6, s.x6, s.y6);
    print("coord", 7, s.x7, s.y7);
    print("coord", 8, s.x8, s.y8);
    return ok;
}
