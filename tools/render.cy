// tools/render.cy — regenerate the committed ANASTASIS figures.
//
//   coyote-apple run src/hp2d.cy      --cpu > run.txt
//   coyote-apple run src/hp3d.cy      --cpu > run3d.txt
//   coyote-apple run src/nbody.cy     --cpu > run4.txt
//   coyote-apple run tools/render.cy  --cpu
//
// Pure Coyote: reads the run logs and writes docs/fold.svg,
// docs/fold3d.svg, and docs/membrane.svg. No Python, no external
// renderer, no image library. The output is deterministic: the same
// logs produce the same bytes.

cap fs

struct Coords {
    xs: [i64],
    ys: [i64],
    zs: [i64],
    n: i64,
}

struct Meta {
    residues: i64,
    steps: i64,
    energy: i64,
}

host fn min_i64(a: [i64]) -> i64 {
    var m = a[0];
    var i = 1;
    while i < len(a) {
        if a[i] < m { m = a[i]; }
        i += 1;
    }
    return m;
}

host fn max_i64(a: [i64]) -> i64 {
    var m = a[0];
    var i = 1;
    while i < len(a) {
        if a[i] > m { m = a[i]; }
        i += 1;
    }
    return m;
}

host fn min_f64(a: [f64]) -> f64 {
    var m = a[0];
    var i = 1;
    while i < len(a) {
        if a[i] < m { m = a[i]; }
        i += 1;
    }
    return m;
}

host fn max_f64(a: [f64]) -> f64 {
    var m = a[0];
    var i = 1;
    while i < len(a) {
        if a[i] > m { m = a[i]; }
        i += 1;
    }
    return m;
}

host fn meta_int(text: str, key: str) -> i64 {
    let lines = split(text, "\n");
    var i = 0;
    while i < len(lines) {
        let p = split(lines[i], " ");
        if len(p) == 2 && p[0] == key {
            return i64(parse_num(p[1]));
        }
        i += 1;
    }
    return 0;
}

host fn parse_coords(text: str, tag: str) -> Coords {
    let lines = split(text, "\n");
    var xs: [i64] = [];
    var ys: [i64] = [];
    var zs: [i64] = [];
    var i = 0;
    while i < len(lines) {
        let p = split(lines[i], " ");
        if len(p) >= 4 && p[0] == tag {
            push(xs, i64(parse_num(p[2])));
            push(ys, i64(parse_num(p[3])));
            if len(p) >= 5 {
                push(zs, i64(parse_num(p[4])));
            } else {
                push(zs, 0);
            }
        }
        i += 1;
    }
    return Coords { xs: xs, ys: ys, zs: zs, n: len(xs) };
}

host fn parse_seq(src: str) -> [i64] {
    let lines = split(src, "\n");
    var i = 0;
    while i < len(lines) {
        if contains(lines[i], "var seq:") {
            let a = split(lines[i], "[");
            let tail = a[len(a) - 1];
            let b = split(tail, "]");
            let parts = split(b[0], ",");
            var vals: [i64] = [];
            var j = 0;
            while j < len(parts) {
                push(vals, i64(parse_num(parts[j])));
                j += 1;
            }
            return vals;
        }
        i += 1;
    }
    var none: [i64] = [];
    return none;
}

host fn render_2d(c: Coords, seq: [i64], meta: Meta, path: str) -> i64 {
    let minx = min_i64(c.xs);
    let maxx = max_i64(c.xs);
    let miny = min_i64(c.ys);
    let maxy = max_i64(c.ys);
    let cell = 44;
    let pad = 40;
    let width = (maxx - minx + 1) * cell + 2 * pad;
    let height = (maxy - miny + 1) * cell + 2 * pad + 60;

    var svg = "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\""
        + str(width) + "\" height=\"" + str(height)
        + "\" viewBox=\"0 0 " + str(width) + " " + str(height) + "\">";
    svg = svg + "\n<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>";
    svg = svg + "\n<text x=\"" + str(pad)
        + "\" y=\"28\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"15\" fill=\"#374151\">"
        + "ANASTASIS · " + str(meta.residues) + " residues · 2D · "
        + str(meta.steps) + " reversible steps · E = " + str(meta.energy)
        + "</text>";

    var i = 0;
    while i + 1 < c.n {
        let x0 = pad + (c.xs[i] - minx) * cell + cell / 2;
        let y0 = pad + 40 + (maxy - c.ys[i]) * cell + cell / 2;
        let x1 = pad + (c.xs[i + 1] - minx) * cell + cell / 2;
        let y1 = pad + 40 + (maxy - c.ys[i + 1]) * cell + cell / 2;
        svg = svg + "\n<line x1=\"" + str(x0) + "\" y1=\"" + str(y0)
            + "\" x2=\"" + str(x1) + "\" y2=\"" + str(y1)
            + "\" stroke=\"#9ca3af\" stroke-width=\"7\" stroke-linecap=\"round\"/>";
        i += 1;
    }

    i = 0;
    while i < c.n {
        let x = pad + (c.xs[i] - minx) * cell + cell / 2;
        let y = pad + 40 + (maxy - c.ys[i]) * cell + cell / 2;
        var fill = "#f9fafb";
        if seq[i] == 1 { fill = "#111827"; }
        svg = svg + "\n<circle cx=\"" + str(x) + "\" cy=\"" + str(y)
            + "\" r=\"14\" fill=\"" + fill
            + "\" stroke=\"#374151\" stroke-width=\"1.5\"/>";
        if i == 0 || i == c.n - 1 {
            var label = "C";
            if i == 0 { label = "N"; }
            var lfill = "#111827";
            if seq[i] == 1 { lfill = "#f9fafb"; }
            svg = svg + "\n<text x=\"" + str(x) + "\" y=\"" + str(y + 5)
                + "\" text-anchor=\"middle\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"11\" fill=\""
                + lfill + "\">" + label + "</text>";
        }
        i += 1;
    }

    svg = svg + "\n<text x=\"" + str(pad) + "\" y=\"" + str(height - 14)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"12\" fill=\"#6b7280\">"
        + "filled = H (hydrophobic) · hollow = P (polar) · garbage_bits = 0 · Landauer = 0 J</text>";
    svg = svg + "\n</svg>\n";
    write_file(path, svg);
    print("wrote", path);
    return 0;
}

host fn render_3d(c: Coords, seq: [i64], meta: Meta, path: str) -> i64 {
    // fixed isometric angles: azimuth 34°, elevation 26°
    let ca = 0.8290375725550417;
    let sa = 0.5591929034707468;
    let ce = 0.8987940462991670;
    let se = 0.4383711467890774;

    var px: [f64] = [];
    var py: [f64] = [];
    var dp: [f64] = [];
    var i = 0;
    while i < c.n {
        let x = f64(c.xs[i]);
        let y = f64(c.ys[i]);
        let z = f64(c.zs[i]);
        let x1 = x * ca - y * sa;
        let y1 = x * sa + y * ca;
        push(px, x1);
        push(py, y1 * ce - z * se);
        push(dp, y1 * se + z * ce);
        i += 1;
    }

    let minx = min_f64(px);
    let maxx = max_f64(px);
    let miny = min_f64(py);
    let maxy = max_f64(py);
    let dmin = min_f64(dp);
    let dmax = max_f64(dp);
    let spanx = maxx - minx;
    let spany = maxy - miny;
    var span = spanx;
    if spany > span { span = spany; }
    var cell = 400.0 / span;
    if span == 0.0 { cell = 1.0; }
    var dr = dmax - dmin;
    if dr == 0.0 { dr = 1.0; }
    let xoff = (400.0 - spanx * cell) / 2.0;
    let yoff = (340.0 - spany * cell) / 2.0;
    let pad = 60;
    let width = 520;
    let height = 520;

    var svg = "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\""
        + str(width) + "\" height=\"" + str(height)
        + "\" viewBox=\"0 0 " + str(width) + " " + str(height) + "\">";
    svg = svg + "\n<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>";
    svg = svg + "\n<text x=\"" + str(pad)
        + "\" y=\"30\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"14\" fill=\"#374151\">"
        + "ANASTASIS · " + str(meta.residues) + " residues · 3D · "
        + str(meta.steps) + " reversible steps · E = " + str(meta.energy)
        + "</text>";

    // bonds, far to near
    var bd: [f64] = [];
    i = 0;
    while i + 1 < c.n {
        push(bd, (dp[i] + dp[i + 1]) / 2.0);
        i += 1;
    }
    var order: [i64] = [];
    i = 0;
    while i < len(bd) { push(order, i); i += 1; }
    var a = 1;
    while a < len(order) {
        let key = order[a];
        var pos = a;
        var b = a - 1;
        var going = 1;
        while going == 1 {
            if b < 0 {
                going = 0;
            } else {
                if bd[order[b]] > bd[key] {
                    order[b + 1] = order[b];
                    pos = b;
                    b -= 1;
                } else {
                    going = 0;
                }
            }
        }
        order[pos] = key;
        a += 1;
    }

    var k = 0;
    while k < len(order) {
        let idx = order[k];
        let t = (bd[idx] - dmin) / dr;
        let bw = i64(3.0 + 6.0 * t);
        let shade = i64(200.0 - 90.0 * t);
        let x0 = i64(60.0 + (px[idx] - minx) * cell + xoff);
        let y0 = i64(100.0 + (maxy - py[idx]) * cell + yoff);
        let x1 = i64(60.0 + (px[idx + 1] - minx) * cell + xoff);
        let y1 = i64(100.0 + (maxy - py[idx + 1]) * cell + yoff);
        svg = svg + "\n<line x1=\"" + str(x0) + "\" y1=\"" + str(y0)
            + "\" x2=\"" + str(x1) + "\" y2=\"" + str(y1)
            + "\" stroke=\"rgb(" + str(shade) + "," + str(shade) + "," + str(shade)
            + ")\" stroke-width=\"" + str(bw) + "\" stroke-linecap=\"round\"/>";
        k += 1;
    }

    // atoms, far to near
    var ord2: [i64] = [];
    i = 0;
    while i < c.n { push(ord2, i); i += 1; }
    a = 1;
    while a < len(ord2) {
        let key = ord2[a];
        var pos = a;
        var b = a - 1;
        var going = 1;
        while going == 1 {
            if b < 0 {
                going = 0;
            } else {
                if dp[ord2[b]] > dp[key] {
                    ord2[b + 1] = ord2[b];
                    pos = b;
                    b -= 1;
                } else {
                    going = 0;
                }
            }
        }
        ord2[pos] = key;
        a += 1;
    }

    k = 0;
    while k < c.n {
        let idx = ord2[k];
        let t = (dp[idx] - dmin) / dr;
        let r = i64(8.0 + 6.0 * t);
        let x = i64(60.0 + (px[idx] - minx) * cell + xoff);
        let y = i64(100.0 + (maxy - py[idx]) * cell + yoff);
        var fill = "#f9fafb";
        if seq[idx] == 1 { fill = "#111827"; }
        svg = svg + "\n<circle cx=\"" + str(x) + "\" cy=\"" + str(y)
            + "\" r=\"" + str(r) + "\" fill=\"" + fill
            + "\" stroke=\"#374151\" stroke-width=\"1.2\"/>";
        if idx == 0 || idx == c.n - 1 {
            var label = "C";
            if idx == 0 { label = "N"; }
            var lfill = "#111827";
            if seq[idx] == 1 { lfill = "#f9fafb"; }
            svg = svg + "\n<text x=\"" + str(x) + "\" y=\"" + str(y + 4)
                + "\" text-anchor=\"middle\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"10\" fill=\""
                + lfill + "\">" + label + "</text>";
        }
        k += 1;
    }

    svg = svg + "\n<text x=\"" + str(pad) + "\" y=\"" + str(height - 18)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"12\" fill=\"#6b7280\">"
        + "filled = H · hollow = P · depth-shaded · garbage_bits = 0 · Landauer = 0 J</text>";
    svg = svg + "\n</svg>\n";
    write_file(path, svg);
    print("wrote", path);
    return 0;
}

host fn mesh_line(c: Coords, a: i64, b: i64, minx: i64, maxy: i64,
                  scale: f64, ox: i64) -> str {
    let x0 = i64(40.0 + f64(ox) + f64(c.xs[a] - minx) * scale);
    let y0 = i64(80.0 + f64(maxy - c.ys[a]) * scale);
    let x1 = i64(40.0 + f64(ox) + f64(c.xs[b] - minx) * scale);
    let y1 = i64(80.0 + f64(maxy - c.ys[b]) * scale);
    return "\n<line x1=\"" + str(x0) + "\" y1=\"" + str(y0)
        + "\" x2=\"" + str(x1) + "\" y2=\"" + str(y1)
        + "\" stroke=\"#9ca3af\" stroke-width=\"3\"/>";
}

host fn mesh_edges(c: Coords, minx: i64, maxy: i64, scale: f64, ox: i64) -> str {
    var svg = "";
    var r = 0;
    while r < 3 {
        var cc = 0;
        while cc < 3 {
            let i0 = r * 3 + cc;
            if cc + 1 < 3 {
                svg = svg + mesh_line(c, i0, i0 + 1, minx, maxy, scale, ox);
            }
            if r + 1 < 3 {
                svg = svg + mesh_line(c, i0, i0 + 3, minx, maxy, scale, ox);
            }
            cc += 1;
        }
        r += 1;
    }
    return svg;
}

host fn mesh_nodes(c: Coords, minx: i64, maxy: i64, scale: f64, ox: i64) -> str {
    var svg = "";
    var i = 0;
    while i < c.n {
        let x = i64(40.0 + f64(ox) + f64(c.xs[i] - minx) * scale);
        let y = i64(80.0 + f64(maxy - c.ys[i]) * scale);
        var fill = "#ffffff";
        if i == 4 { fill = "#111827"; }
        svg = svg + "\n<circle cx=\"" + str(x) + "\" cy=\"" + str(y)
            + "\" r=\"9\" fill=\"" + fill
            + "\" stroke=\"#374151\" stroke-width=\"1.5\"/>";
        i += 1;
    }
    return svg;
}

host fn render_mesh(init: Coords, fin: Coords, steps: i64, recovered: i64,
                    path: str) -> i64 {
    var xs: [i64] = [];
    var ys: [i64] = [];
    var i = 0;
    while i < init.n {
        push(xs, init.xs[i]);
        push(ys, init.ys[i]);
        i += 1;
    }
    i = 0;
    while i < fin.n {
        push(xs, fin.xs[i]);
        push(ys, fin.ys[i]);
        i += 1;
    }
    let minx = min_i64(xs);
    let maxx = max_i64(xs);
    let miny = min_i64(ys);
    let maxy = max_i64(ys);
    var span = maxx - minx;
    if maxy - miny > span { span = maxy - miny; }
    var spanf = f64(span);
    if spanf == 0.0 { spanf = 1.0; }
    let scale = 300.0 / spanf;
    let pad = 40;
    let gap = 50;
    let width = 730;
    let height = 430;

    var svg = "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\""
        + str(width) + "\" height=\"" + str(height)
        + "\" viewBox=\"0 0 " + str(width) + " " + str(height) + "\">";
    svg = svg + "\n<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>";
    svg = svg + "\n<text x=\"" + str(pad)
        + "\" y=\"28\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"14\" fill=\"#374151\">"
        + "ANASTASIS · 9-body membrane · " + str(steps)
        + " reversible steps · recovered = " + str(recovered) + "</text>";
    svg = svg + "\n<text x=\"" + str(pad)
        + "\" y=\"" + str(pad + 20)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"12\" fill=\"#6b7280\">initial</text>";
    svg = svg + "\n<text x=\"" + str(pad + 300 + gap)
        + "\" y=\"" + str(pad + 20)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"12\" fill=\"#6b7280\">final</text>";

    svg = svg + mesh_edges(init, minx, maxy, scale, 0);
    svg = svg + mesh_edges(fin, minx, maxy, scale, 300 + gap);
    svg = svg + mesh_nodes(init, minx, maxy, scale, 0);
    svg = svg + mesh_nodes(fin, minx, maxy, scale, 300 + gap);

    svg = svg + "\n<text x=\"" + str(pad) + "\" y=\"" + str(height - 16)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"12\" fill=\"#6b7280\">"
        + "half kick · drift · half kick · exact inverse · garbage_bits = 0 · Landauer = 0 J</text>";
    svg = svg + "\n</svg>\n";
    write_file(path, svg);
    print("wrote", path);
    return 0;
}


// Phase 6 — the tensor rung. One bar per coupling layer, length
// proportional to the measured CNOT count from `rev_emit --tensor`.
host fn tensor_row(svg: str, name: str, count: i64, y: i64, gmax: i64,
                   span: i64, left: i64, shade: i64) -> str {
    let w = i64(f64(span) * f64(count) / f64(gmax));
    var acc = svg + "\n<text x=\"" + str(left - 140) + "\" y=\"" + str(y + 20)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"13\" fill=\"#374151\">"
        + name + "</text>";
    acc = acc + "\n<rect x=\"" + str(left) + "\" y=\"" + str(y)
        + "\" width=\"" + str(w) + "\" height=\"28\" rx=\"4\" fill=\"rgb("
        + str(shade) + "," + str(shade + 40) + "," + str(shade + 80) + ")\"/>";
    acc = acc + "\n<text x=\"" + str(left + w + 10) + "\" y=\"" + str(y + 19)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"12\" fill=\"#6b7280\">"
        + str(count) + " CNOT</text>";
    return acc;
}

host fn render_tensor(g1: i64, g2: i64, g3: i64, path: str) -> i64 {
    let width = 760;
    let height = 300;
    let pad = 40;
    let row = 54;
    let left = 210;
    let span = width - left - 130;
    var gmax = g1;
    if g2 > gmax { gmax = g2; }
    if g3 > gmax { gmax = g3; }
    var svg = "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" + str(width)
        + "\" height=\"" + str(height) + "\" viewBox=\"0 0 " + str(width) + " "
        + str(height) + "\">";
    svg = svg + "\n<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>";
    svg = svg + "\n<text x=\"" + str(pad) + "\" y=\"" + str(pad)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"15\" fill=\"#111827\">"
        + "Phase 6 — tensor rev fn, CNOT count per coupling layer</text>";

    svg = tensor_row(svg, "keystream", g1, pad + 46, gmax, span, left, 40);
    svg = tensor_row(svg, "coupling", g2, pad + 46 + row, gmax, span, left, 70);
    svg = tensor_row(svg, "rounds", g3, pad + 46 + row * 2, gmax, span, left, 100);

    svg = svg + "\n<text x=\"" + str(pad) + "\" y=\"" + str(height - 34)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"12\" fill=\"#6b7280\">"
        + "x ^= F(ctx) · CNOT only · no ancillas · inverse = reverse gate list</text>";
    svg = svg + "\n<text x=\"" + str(pad) + "\" y=\"" + str(height - 16)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"12\" fill=\"#6b7280\">"
        + "garbage_bits = 0 · Landauer = 0 J · 10,000-step chain recovered bit-exact</text>";
    svg = svg + "\n</svg>\n";
    write_file(path, svg);
    print("wrote", path);
    return 0;
}

/// The k-th `gates=N` token across all lines of `text`, in order.
host fn nth_gates(text: str, k: i64) -> i64 {
    let lines = split(text, "\n");
    var seen = 0;
    var i = 0;
    while i < len(lines) {
        let p = split(lines[i], " ");
        var j = 0;
        while j < len(p) {
            let kv = split(p[j], "=");
            if len(kv) == 2 && kv[0] == "gates" {
                if seen == k {
                    return i64(parse_num(kv[1]));
                }
                seen += 1;
            }
            j += 1;
        }
        i += 1;
    }
    return 0;
}

/// The integer value of the token immediately after `key` on the first
/// line of `text` that names it. Used to read `state N B` / `tape N B`
/// out of the human `revscale` report.
host fn num_after(text: str, key: str) -> i64 {
    let lines = split(text, "\n");
    var i = 0;
    while i < len(lines) {
        let p = split(lines[i], " ");
        var j = 0;
        while j + 1 < len(p) {
            if p[j] == key {
                return i64(parse_num(p[j + 1]));
            }
            j += 1;
        }
        i += 1;
    }
    return 0;
}

host fn log10i(v: i64) -> i64 {
    var x = v;
    var n = 0;
    if x < 1 { x = 1; }
    while x >= 10 {
        x = x / 10;
        n += 1;
    }
    return n;
}

// Phase 7 — bounded memory at scale. Two log-scaled bars: the live
// state a streaming reversible run holds, and the tape a store-every-
// step baseline would need for the same lanes × steps.
host fn render_scale(live: i64, naive: i64, path: str) -> i64 {
    let width = 760;
    let height = 260;
    let pad = 40;
    let left = 250;
    let span = width - left - 120;
    let ls = log10i(live);
    let ln = log10i(naive);
    var top = ls;
    if ln > top { top = ln; }
    if top < 1 { top = 1; }
    var svg = "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" + str(width)
        + "\" height=\"" + str(height) + "\" viewBox=\"0 0 " + str(width) + " "
        + str(height) + "\">";
    svg = svg + "\n<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>";
    svg = svg + "\n<text x=\"" + str(pad) + "\" y=\"" + str(pad)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"15\" fill=\"#111827\">"
        + "Phase 7 — bounded memory at scale (log10 bytes)</text>";

    let ws = i64(f64(span) * f64(ls) / f64(top));
    let wn = i64(f64(span) * f64(ln) / f64(top));
    svg = svg + "\n<text x=\"" + str(pad) + "\" y=\"" + str(pad + 66)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"13\" fill=\"#374151\">"
        + "live state (streaming)</text>";
    svg = svg + "\n<rect x=\"" + str(left) + "\" y=\"" + str(pad + 46)
        + "\" width=\"" + str(ws) + "\" height=\"28\" rx=\"4\" fill=\"#4f9d69\"/>";
    svg = svg + "\n<text x=\"" + str(left + ws + 10) + "\" y=\"" + str(pad + 65)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"12\" fill=\"#6b7280\">"
        + str(live) + " B</text>";
    svg = svg + "\n<text x=\"" + str(pad) + "\" y=\"" + str(pad + 126)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"13\" fill=\"#374151\">"
        + "naive tape (store every step)</text>";
    svg = svg + "\n<rect x=\"" + str(left) + "\" y=\"" + str(pad + 106)
        + "\" width=\"" + str(wn) + "\" height=\"28\" rx=\"4\" fill=\"#9a3b3b\"/>";
    svg = svg + "\n<text x=\"" + str(left + wn + 10) + "\" y=\"" + str(pad + 125)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"12\" fill=\"#6b7280\">"
        + str(naive) + " B</text>";

    svg = svg + "\n<text x=\"" + str(pad) + "\" y=\"" + str(height - 34)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"12\" fill=\"#6b7280\">"
        + "inverse = reversed schedule · 10^6 lanes × 10^4 steps · recovered bit-exact</text>";
    svg = svg + "\n<text x=\"" + str(pad) + "\" y=\"" + str(height - 16)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"12\" fill=\"#6b7280\">"
        + "live state is independent of step count · no stored activations</text>";
    svg = svg + "\n</svg>\n";
    write_file(path, svg);
    print("wrote", path);
    return 0;
}

host fn render_chain(init: Coords, fin: Coords, steps: i64, recovered: i64,
                     path: str) -> i64 {
    let ca = 0.8290375725550417;
    let sa = 0.5591929034707468;
    let ce = 0.8987940462991670;
    let se = 0.4383711467890774;

    var px: [f64] = [];
    var py: [f64] = [];
    var dp: [f64] = [];

    var i = 0;
    while i < init.n {
        let x = f64(init.xs[i]);
        let y = f64(init.ys[i]);
        let z = f64(init.zs[i]);
        let x1 = x * ca - y * sa;
        let y1 = x * sa + y * ca;
        push(px, x1);
        push(py, y1 * ce - z * se);
        push(dp, y1 * se + z * ce);
        i += 1;
    }
    i = 0;
    while i < fin.n {
        let x = f64(fin.xs[i]);
        let y = f64(fin.ys[i]);
        let z = f64(fin.zs[i]);
        let x1 = x * ca - y * sa;
        let y1 = x * sa + y * ca;
        push(px, x1);
        push(py, y1 * ce - z * se);
        push(dp, y1 * se + z * ce);
        i += 1;
    }

    let minx = min_f64(px);
    let maxx = max_f64(px);
    let miny = min_f64(py);
    let maxy = max_f64(py);
    let dmin = min_f64(dp);
    let dmax = max_f64(dp);
    var span = maxx - minx;
    if maxy - miny > span { span = maxy - miny; }
    var cell = 250.0 / span;
    if span == 0.0 { cell = 1.0; }
    var dr = dmax - dmin;
    if dr == 0.0 { dr = 1.0; }

    let pad = 40;
    let panel = 320;
    let gap = 50;
    let width = 730;
    let height = 430;
    let top = 110.0;
    let oy = top + (300.0 - (maxy - miny) * cell) / 2.0;

    var svg = "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\""
        + str(width) + "\" height=\"" + str(height)
        + "\" viewBox=\"0 0 " + str(width) + " " + str(height) + "\">";
    svg = svg + "\n<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>";
    svg = svg + "\n<text x=\"" + str(pad)
        + "\" y=\"28\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"14\" fill=\"#374151\">"
        + "ANASTASIS · 16-bead coarse-grained polymer · " + str(steps)
        + " reversible steps · recovered = " + str(recovered) + "</text>";
    svg = svg + "\n<text x=\"" + str(pad) + "\" y=\"" + str(pad + 20)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"12\" fill=\"#6b7280\">initial</text>";
    svg = svg + "\n<text x=\"" + str(pad + panel + gap) + "\" y=\"" + str(pad + 20)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"12\" fill=\"#6b7280\">final</text>";

    // panel A: initial chain
    i = 0;
    while i + 1 < init.n {
        let t = (dp[i] - dmin) / dr;
        let shade = i64(190.0 - 70.0 * t);
        let bw = i64(2.0 + 4.0 * t);
        let x0 = i64(f64(pad) + (px[i] - minx) * cell);
        let y0 = i64(oy + (maxy - py[i]) * cell);
        let x1 = i64(f64(pad) + (px[i + 1] - minx) * cell);
        let y1 = i64(oy + (maxy - py[i + 1]) * cell);
        svg = svg + "\n<line x1=\"" + str(x0) + "\" y1=\"" + str(y0)
            + "\" x2=\"" + str(x1) + "\" y2=\"" + str(y1)
            + "\" stroke=\"rgb(" + str(shade) + "," + str(shade) + "," + str(shade)
            + ")\" stroke-width=\"" + str(bw) + "\" stroke-linecap=\"round\"/>";
        i += 1;
    }
    i = 0;
    while i < init.n {
        let t = (dp[i] - dmin) / dr;
        let r = i64(5.0 + 4.0 * t);
        let shade = i64(60.0 + 90.0 * t);
        let x = i64(f64(pad) + (px[i] - minx) * cell);
        let y = i64(oy + (maxy - py[i]) * cell);
        svg = svg + "\n<circle cx=\"" + str(x) + "\" cy=\"" + str(y)
            + "\" r=\"" + str(r) + "\" fill=\"rgb(" + str(shade) + ","
            + str(shade) + "," + str(shade) + ")\" stroke=\"#374151\" stroke-width=\"1.2\"/>";
        i += 1;
    }

    // panel B: final chain
    let off = init.n;
    i = 0;
    while i + 1 < fin.n {
        let t = (dp[off + i] - dmin) / dr;
        let shade = i64(190.0 - 70.0 * t);
        let bw = i64(2.0 + 4.0 * t);
        let x0 = i64(f64(pad + panel + gap) + (px[off + i] - minx) * cell);
        let y0 = i64(oy + (maxy - py[off + i]) * cell);
        let x1 = i64(f64(pad + panel + gap) + (px[off + i + 1] - minx) * cell);
        let y1 = i64(oy + (maxy - py[off + i + 1]) * cell);
        svg = svg + "\n<line x1=\"" + str(x0) + "\" y1=\"" + str(y0)
            + "\" x2=\"" + str(x1) + "\" y2=\"" + str(y1)
            + "\" stroke=\"rgb(" + str(shade) + "," + str(shade) + "," + str(shade)
            + ")\" stroke-width=\"" + str(bw) + "\" stroke-linecap=\"round\"/>";
        i += 1;
    }
    i = 0;
    while i < fin.n {
        let t = (dp[off + i] - dmin) / dr;
        let r = i64(5.0 + 4.0 * t);
        let shade = i64(60.0 + 90.0 * t);
        let x = i64(f64(pad + panel + gap) + (px[off + i] - minx) * cell);
        let y = i64(oy + (maxy - py[off + i]) * cell);
        svg = svg + "\n<circle cx=\"" + str(x) + "\" cy=\"" + str(y)
            + "\" r=\"" + str(r) + "\" fill=\"rgb(" + str(shade) + ","
            + str(shade) + "," + str(shade) + ")\" stroke=\"#374151\" stroke-width=\"1.2\"/>";
        i += 1;
    }

    svg = svg + "\n<text x=\"" + str(pad) + "\" y=\"" + str(height - 16)
        + "\" font-family=\"ui-monospace,Menlo,monospace\" font-size=\"12\" fill=\"#6b7280\">"
        + "harmonic bonds · bending stiffness · optical trap · half kick · drift · half kick · garbage_bits = 0 · Landauer = 0 J</text>";
    svg = svg + "\n</svg>\n";
    write_file(path, svg);
    print("wrote", path);
    return 0;
}

host fn main() -> i64 {
    let src2 = read_file("src/hp2d.cy");
    let run2 = read_file("run.txt");
    let c2 = parse_coords(run2, "best_coord");
    let seq2 = parse_seq(src2);
    let m2 = Meta {
        residues: meta_int(run2, "residues"),
        steps: meta_int(run2, "steps"),
        energy: meta_int(run2, "best_energy"),
    };
    render_2d(c2, seq2, m2, "docs/fold.svg");

    let src3 = read_file("src/hp3d.cy");
    let run3 = read_file("run3d.txt");
    let c3 = parse_coords(run3, "best_coord");
    let seq3 = parse_seq(src3);
    let m3 = Meta {
        residues: meta_int(run3, "residues"),
        steps: meta_int(run3, "steps"),
        energy: meta_int(run3, "best_energy"),
    };
    render_3d(c3, seq3, m3, "docs/fold3d.svg");

    let run4 = read_file("run4.txt");
    let init = parse_coords(run4, "coord");
    let fin = parse_coords(run4, "final_coord");
    render_mesh(init, fin, meta_int(run4, "steps"), meta_int(run4, "recovered"),
                "docs/membrane.svg");

    let run5 = read_file("run5.txt");
    let c_init = parse_coords(run5, "coord");
    let c_fin = parse_coords(run5, "final_coord");
    render_chain(c_init, c_fin, meta_int(run5, "steps"), meta_int(run5, "recovered"),
                 "docs/chain.svg");

    let run6 = read_file("run6.txt");
    render_tensor(nth_gates(run6, 0), nth_gates(run6, 1), nth_gates(run6, 2),
                  "docs/tensor.svg");

    let run7 = read_file("run7.txt");
    render_scale(num_after(run7, "state"), num_after(run7, "tape"), "docs/scale.svg");
    return 0;
}
