// tools/gen_chain.cy — emit src/chain.cy, the Phase 5 polymer.
//
//   coyote-apple run tools/gen_chain.cy --cpu
//
// Pure Coyote generator. It writes the scalar-field model, the reversible
// step, and the driver. The output is deterministic: the same generator
// produces the same bytes. No Python, no templating engine.

cap fs

// arithmetic shift right, spelled with pure bitwise natives
host fn ashr(e: str, n: i64) -> str {
    return "shr(" + e + ", " + str(n) + ") - shl(shr(" + e + ", 63), " + str(64 - n) + ")";
}

host fn struct_body(n: i64) -> str {
    var s = "struct Chain {\n";
    var i = 0;
    while i < n {
        s = s + "    x" + str(i) + ": i64,\n";
        s = s + "    y" + str(i) + ": i64,\n";
        s = s + "    z" + str(i) + ": i64,\n";
        s = s + "    vx" + str(i) + ": i64,\n";
        s = s + "    vy" + str(i) + ": i64,\n";
        s = s + "    vz" + str(i) + ": i64,\n";
        i += 1;
    }
    return s + "}\n\n";
}

host fn unpack(n: i64) -> str {
    var s = "";
    var i = 0;
    while i < n {
        s = s + "    var x" + str(i) + " = st.x" + str(i) + ";\n";
        s = s + "    var y" + str(i) + " = st.y" + str(i) + ";\n";
        s = s + "    var z" + str(i) + " = st.z" + str(i) + ";\n";
        s = s + "    var vx" + str(i) + " = st.vx" + str(i) + ";\n";
        s = s + "    var vy" + str(i) + " = st.vy" + str(i) + ";\n";
        s = s + "    var vz" + str(i) + " = st.vz" + str(i) + ";\n";
        i += 1;
    }
    return s;
}

host fn repack(n: i64) -> str {
    var s = "    return Chain {\n";
    var i = 0;
    while i < n {
        s = s + "        x" + str(i) + ": x" + str(i) + ", y" + str(i) + ": y" + str(i)
            + ", z" + str(i) + ": z" + str(i) + ",\n";
        s = s + "        vx" + str(i) + ": vx" + str(i) + ", vy" + str(i) + ": vy" + str(i)
            + ", vz" + str(i) + ": vz" + str(i) + ",\n";
        i += 1;
    }
    return s + "    };\n";
}

// one kick line: harmonic bond + bending stiffness + optical trap
host fn kick(i: i64, n: i64, p: str, v: str) -> str {
    var bond = "";
    if i == 0 {
        bond = p + "1 - " + p + "0";
    } else {
        if i == n - 1 {
            bond = p + str(n - 2) + " - " + p + str(n - 1);
        } else {
            bond = p + str(i - 1) + " - shl(" + p + str(i) + ", 1) + " + p + str(i + 1);
        }
    }

    var line = "    " + v + str(i) + " += " + ashr(bond, 3);

    // bending: fourth difference of the backbone, interior beads only
    if i >= 2 {
        if i <= n - 3 {
            let bend = "-(" + p + str(i + 2)
                + " - shl(" + p + str(i + 1) + ", 2)"
                + " + (shl(" + p + str(i) + ", 2) + shl(" + p + str(i) + ", 1))"
                + " - shl(" + p + str(i - 1) + ", 2)"
                + " + " + p + str(i - 2) + ")";
            line = line + "\n        + " + ashr(bend, 6);
        }
    }

    line = line + "\n        + " + ashr("-" + p + str(i), 8) + ";\n";
    return line;
}

host fn drift(i: i64, p: str, v: str) -> str {
    return "    " + p + str(i) + " += " + ashr(v + str(i), 5) + ";\n";
}

host fn half_kick(n: i64) -> str {
    var s = "";
    var i = 0;
    while i < n {
        s = s + kick(i, n, "x", "vx");
        s = s + kick(i, n, "y", "vy");
        s = s + kick(i, n, "z", "vz");
        i += 1;
    }
    return s;
}

host fn drift_all(n: i64) -> str {
    var s = "";
    var i = 0;
    while i < n {
        s = s + drift(i, "x", "vx");
        s = s + drift(i, "y", "vy");
        s = s + drift(i, "z", "vz");
        i += 1;
    }
    return s;
}

host fn init_y(i: i64) -> i64 {
    if i % 2 == 1 { return 8192; }
    return -8192;
}

host fn init_z(i: i64) -> i64 {
    if i % 3 == 0 { return 0; }
    if i % 3 == 1 { return 4096; }
    return -4096;
}

host fn init_literal(n: i64) -> str {
    var s = "    var s = Chain {\n";
    var i = 0;
    while i < n {
        s = s + "        x" + str(i) + ": " + str(i * 65536)
            + ", y" + str(i) + ": " + str(init_y(i))
            + ", z" + str(i) + ": " + str(init_z(i)) + ",\n";
        s = s + "        vx" + str(i) + ": 0, vy" + str(i) + ": 0, vz" + str(i) + ": 0,\n";
        i += 1;
    }
    return s + "    };\n";
}

host fn verify_recovery(n: i64) -> str {
    var s = "    var ok = 1;\n";
    var i = 0;
    while i < n {
        s = s + "    if s.x" + str(i) + " != " + str(i * 65536) + " { ok = 0; }\n";
        s = s + "    if s.y" + str(i) + " != " + str(init_y(i)) + " { ok = 0; }\n";
        s = s + "    if s.z" + str(i) + " != " + str(init_z(i)) + " { ok = 0; }\n";
        s = s + "    if s.vx" + str(i) + " != 0 { ok = 0; }\n";
        s = s + "    if s.vy" + str(i) + " != 0 { ok = 0; }\n";
        s = s + "    if s.vz" + str(i) + " != 0 { ok = 0; }\n";
        i += 1;
    }
    return s;
}

host fn coord_prints(tag: str, n: i64) -> str {
    var s = "";
    var i = 0;
    while i < n {
        s = s + "    print(\"" + tag + "\", " + str(i) + ", s.x" + str(i)
            + ", s.y" + str(i) + ", s.z" + str(i) + ");\n";
        i += 1;
    }
    return s;
}

host fn sum_expr(p: str, n: i64) -> str {
    var s = p + "0";
    var i = 1;
    while i < n {
        s = s + " + " + p + str(i);
        i += 1;
    }
    return s;
}

host fn sq_sum_expr(p: str, c: str, n: i64) -> str {
    var s = "sq(" + p + "0 - " + c + ")";
    var i = 1;
    while i < n {
        s = s + " + sq(" + p + str(i) + " - " + c + ")";
        i += 1;
    }
    return s;
}

host fn body(n: i64) -> str {
    var s = "";
    s = s + "// anastasis — Phase 5: a reversible coarse-grained polymer in 3D.\n";
    s = s + "//\n";
    s = s + "// " + str(n) + " beads, harmonic bonds + bending stiffness + an optical\n";
    s = s + "// trap, velocity Verlet in exact fixed point. Open boundaries.\n";
    s = s + "// GENERATED by tools/gen_chain.cy — edit the generator, not this file.\n\n";
    s = s + struct_body(n) + "\n";
    s = s + "rev host fn step(st: Chain) -> Chain {\n";
    s = s + unpack(n) + "\n";
    s = s + "    // half kick\n" + half_kick(n) + "\n";
    s = s + "    // drift\n" + drift_all(n) + "\n";
    s = s + "    // half kick\n" + half_kick(n) + "\n";
    s = s + repack(n);
    s = s + "}\n\n";

    s = s + "host fn sq(e: i64) -> i64 {\n    return e * e;\n}\n\n";
    s = s + "host fn ashr(e: i64, n: i64) -> i64 {\n    return shr(e, n) - shl(shr(e, 63), 64 - n);\n}\n\n";
    s = s + "host fn main() -> i64 {\n";
    s = s + init_literal(n);
    s = s + "    var tape: [i64] = [];\n";
    s = s + "    var t = 0;\n";
    s = s + "    while t < 10000 {\n        s = step(s);\n        push(tape, 1);\n        t += 1;\n    }\n\n";
    s = s + "    var cx = ashr(" + sum_expr("s.x", n) + ", 4);\n";
    s = s + "    var cy = ashr(" + sum_expr("s.y", n) + ", 4);\n";
    s = s + "    var cz = ashr(" + sum_expr("s.z", n) + ", 4);\n";
    s = s + "    var rg2 = ashr(" + sq_sum_expr("s.x", "cx", n) + "\n";
    s = s + "        + " + sq_sum_expr("s.y", "cy", n) + "\n";
    s = s + "        + " + sq_sum_expr("s.z", "cz", n) + ", 4);\n";
    s = s + "    var ex = s.x" + str(n - 1) + " - s.x0;\n";
    s = s + "    var ey = s.y" + str(n - 1) + " - s.y0;\n";
    s = s + "    var ez = s.z" + str(n - 1) + " - s.z0;\n";
    s = s + "    var end2 = sq(ex) + sq(ey) + sq(ez);\n\n";
    s = s + "    print(\"anastasis chain\");\n";
    s = s + "    print(\"beads\", " + str(n) + ");\n";
    s = s + "    print(\"steps\", 10000);\n";
    s = s + "    print(\"rg2\", rg2);\n";
    s = s + "    print(\"end2\", end2);\n";
    s = s + "    print(\"final_x" + str(n - 1) + "\", s.x" + str(n - 1) + ");\n";
    s = s + "    print(\"final_y" + str(n - 1) + "\", s.y" + str(n - 1) + ");\n";
    s = s + "    print(\"final_z" + str(n - 1) + "\", s.z" + str(n - 1) + ");\n";
    s = s + "    print(\"final_vx" + str(n - 1) + "\", s.vx" + str(n - 1) + ");\n\n";
    s = s + coord_prints("final_coord", n) + "\n";
    s = s + "    var k = len(tape);\n";
    s = s + "    while k > 0 {\n        k -= 1;\n        s = uncall step(s);\n    }\n\n";
    s = s + verify_recovery(n) + "\n";
    s = s + "    print(\"recovered\", ok);\n\n";
    s = s + coord_prints("coord", n);
    s = s + "    return ok;\n}\n";
    return s;
}

host fn main() -> i64 {
    let src = body(16);
    write_file("src/chain.cy", src);
    print("wrote src/chain.cy", len(src), "bytes");
    return 0;
}
