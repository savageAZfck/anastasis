#!/usr/bin/env python3
"""Render an ANASTASIS HP-lattice conformation as SVG or ASCII.

Reads the `coord` / `best_coord` lines printed by `src/hp2d.cy` (2D) or
`src/hp3d.cy` (3D).

    coyote-apple run src/hp3d.cy --cpu > run.txt
    python3 tools/render.py --in run.txt --which best --out docs/fold3d.svg
    python3 tools/render.py --in run.txt --which best --ascii
"""
from __future__ import annotations

import argparse
import math
import re
import sys
from pathlib import Path

H_COLOR = "#111827"
P_COLOR = "#f9fafb"
BOND = "#9ca3af"
BG = "#ffffff"
INK = "#374151"
MUTED = "#6b7280"

AZ = math.radians(34)
EL = math.radians(26)


def parse_run(text: str):
    final: dict[int, tuple[int, ...]] = {}
    best: dict[int, tuple[int, ...]] = {}
    meta: dict[str, str] = {}
    for line in text.splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "coord" and len(parts) in (4, 5):
            final[int(parts[1])] = tuple(int(v) for v in parts[2:])
        elif parts[0] == "best_coord" and len(parts) in (4, 5):
            best[int(parts[1])] = tuple(int(v) for v in parts[2:])
        elif len(parts) == 2 and parts[0] in {
            "residues", "steps", "seed", "final_pos", "final_energy",
            "best_pos", "best_energy", "accepted", "recovered",
        }:
            meta[parts[0]] = parts[1]
    return final, best, meta


def parse_sequence(model: Path) -> list[int]:
    src = model.read_text()
    m = re.search(r"var\s+seq:\s*\[i64\]\s*=\s*\[([^\]]+)\]", src)
    if not m:
        raise SystemExit(f"could not find the sequence in {model}")
    return [int(x) for x in m.group(1).split(",")]


def project3(p: tuple[int, int, int]) -> tuple[float, float, float]:
    x, y, z = p
    ca, sa = math.cos(AZ), math.sin(AZ)
    x1 = x * ca - y * sa
    y1 = x * sa + y * ca
    ce, se = math.cos(EL), math.sin(EL)
    y2 = y1 * ce - z * se
    depth = y1 * se + z * ce
    return x1, y2, depth


def title(seq, meta, which, dim):
    energy = meta.get("best_energy" if which == "best" else "final_energy", "?")
    steps = meta.get("steps", "?")
    return (
        f"ANASTASIS · {len(seq)} residues · {dim}D · {steps} reversible "
        f"steps · E = {energy}"
    )


def render_svg_2d(coords, seq, meta, which) -> str:
    xs = [p[0] for p in coords.values()]
    ys = [p[1] for p in coords.values()]
    minx, maxx = min(xs), max(xs)
    miny, maxy = min(ys), max(ys)
    w, h = maxx - minx + 1, maxy - miny + 1
    cell, pad = 44, 40
    width = w * cell + 2 * pad
    height = h * cell + 2 * pad + 60

    def px(x):
        return pad + (x - minx + 0.5) * cell

    def py(y):
        return pad + 40 + (maxy - y + 0.5) * cell

    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">',
        f'<rect width="100%" height="100%" fill="{BG}"/>',
        f'<text x="{pad}" y="28" font-family="ui-monospace,Menlo,monospace" '
        f'font-size="15" fill="{INK}">{title(seq, meta, which, 2)}</text>',
    ]
    ordered = [coords[i] for i in range(len(coords))]
    for (x0, y0), (x1, y1) in zip(ordered, ordered[1:]):
        out.append(
            f'<line x1="{px(x0):.1f}" y1="{py(y0):.1f}" '
            f'x2="{px(x1):.1f}" y2="{py(y1):.1f}" '
            f'stroke="{BOND}" stroke-width="7" stroke-linecap="round"/>'
        )
    for i, (x, y) in coords.items():
        is_h = seq[i] == 1
        out.append(
            f'<circle cx="{px(x):.1f}" cy="{py(y):.1f}" r="14" '
            f'fill="{H_COLOR if is_h else P_COLOR}" stroke="{INK}" stroke-width="1.5"/>'
        )
        if i in (0, len(coords) - 1):
            label = "N" if i == 0 else "C"
            fill = "#f9fafb" if is_h else "#111827"
            out.append(
                f'<text x="{px(x):.1f}" y="{py(y) + 5:.1f}" text-anchor="middle" '
                f'font-family="ui-monospace,Menlo,monospace" font-size="11" '
                f'fill="{fill}">{label}</text>'
            )
    out.append(
        f'<text x="{pad}" y="{height - 14}" font-family="ui-monospace,Menlo,monospace" '
        f'font-size="12" fill="{MUTED}">filled = H (hydrophobic) · hollow = P (polar) · '
        f'garbage_bits = 0 · Landauer = 0 J</text>'
    )
    out.append("</svg>")
    return "\n".join(out)


def render_svg_3d(coords, seq, meta, which) -> str:
    pts = {i: project3(p) for i, p in coords.items()}
    xs = [v[0] for v in pts.values()]
    ys = [v[1] for v in pts.values()]
    minx, maxx = min(xs), max(xs)
    miny, maxy = min(ys), max(ys)
    span = max(maxx - minx, maxy - miny) or 1
    cell = 420 / span
    pad = 60
    width = height = 520

    def px(x):
        return pad + (x - minx) * cell + (width - 2 * pad - (maxx - minx) * cell) / 2

    def py(y):
        return pad + 40 + (maxy - y) * cell + (height - 2 * pad - 60 - (maxy - miny) * cell) / 2

    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">',
        f'<rect width="100%" height="100%" fill="{BG}"/>',
        f'<text x="{pad}" y="30" font-family="ui-monospace,Menlo,monospace" '
        f'font-size="14" fill="{INK}">{title(seq, meta, which, 3)}</text>',
    ]
    ordered = [i for i in range(len(coords))]
    bonds = []
    for a, b in zip(ordered, ordered[1:]):
        depth = (pts[a][2] + pts[b][2]) / 2
        bonds.append((depth, a, b))
    bonds.sort()  # far first
    dmin = min(b[0] for b in bonds)
    dmax = max(b[0] for b in bonds)
    drange = (dmax - dmin) or 1
    for depth, a, b in bonds:
        t = (depth - dmin) / drange
        width_b = 3 + 6 * t
        shade = int(200 - 90 * t)
        out.append(
            f'<line x1="{px(pts[a][0]):.1f}" y1="{py(pts[a][1]):.1f}" '
            f'x2="{px(pts[b][0]):.1f}" y2="{py(pts[b][1]):.1f}" '
            f'stroke="rgb({shade},{shade},{shade})" stroke-width="{width_b:.1f}" '
            f'stroke-linecap="round"/>'
        )
    for i in sorted(ordered, key=lambda k: pts[k][2]):
        x, y, depth = pts[i]
        t = (depth - dmin) / drange
        r = 8 + 6 * t
        is_h = seq[i] == 1
        out.append(
            f'<circle cx="{px(x):.1f}" cy="{py(y):.1f}" r="{r:.1f}" '
            f'fill="{H_COLOR if is_h else P_COLOR}" stroke="{INK}" stroke-width="1.2"/>'
        )
        if i in (0, len(coords) - 1):
            label = "N" if i == 0 else "C"
            fill = "#f9fafb" if is_h else "#111827"
            out.append(
                f'<text x="{px(x):.1f}" y="{py(y) + 4:.1f}" text-anchor="middle" '
                f'font-family="ui-monospace,Menlo,monospace" font-size="10" '
                f'fill="{fill}">{label}</text>'
            )
    out.append(
        f'<text x="{pad}" y="{height - 18}" font-family="ui-monospace,Menlo,monospace" '
        f'font-size="12" fill="{MUTED}">filled = H · hollow = P · depth-shaded · '
        f'garbage_bits = 0 · Landauer = 0 J</text>'
    )
    out.append("</svg>")
    return "\n".join(out)


def render_ascii(coords, seq) -> str:
    if len(next(iter(coords.values()))) == 2:
        xs = [p[0] for p in coords.values()]
        ys = [p[1] for p in coords.values()]
        minx, maxx = min(xs), max(xs)
        miny, maxy = min(ys), max(ys)
        grid = [[" "] * (maxx - minx + 1) for _ in range(maxy - miny + 1)]
        for i, (x, y) in coords.items():
            grid[maxy - y][x - minx] = "H" if seq[i] == 1 else "o"
        return "\n".join("".join(row) for row in grid)

    pts = {i: project3(p) for i, p in coords.items()}
    sx = {i: round(v[0] * 2) for i, v in pts.items()}
    sy = {i: round(v[1] * 2) for i, v in pts.items()}
    minx, maxx = min(sx.values()), max(sx.values())
    miny, maxy = min(sy.values()), max(sy.values())
    grid = [[" "] * (maxx - minx + 1) for _ in range(maxy - miny + 1)]
    for i in sorted(coords, key=lambda k: pts[k][2]):
        gx = sx[i] - minx
        gy = maxy - sy[i]
        grid[gy][gx] = "H" if seq[i] == 1 else "o"
    return "\n".join("".join(row).rstrip() for row in grid)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="infile", type=Path, help="run output (default: stdin)")
    ap.add_argument("--model", type=Path, default=Path("src/hp2d.cy"))
    ap.add_argument("--which", choices=("final", "best"), default="best")
    ap.add_argument("--out", type=Path, help="write SVG here")
    ap.add_argument("--ascii", action="store_true")
    args = ap.parse_args()

    text = args.infile.read_text() if args.infile else sys.stdin.read()
    final, best, meta = parse_run(text)
    coords = best if args.which == "best" else final
    if not coords:
        raise SystemExit(f"no {args.which} coordinates in the input")
    seq = parse_sequence(args.model)
    dim = len(next(iter(coords.values())))

    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        svg = render_svg_3d(coords, seq, meta, args.which) if dim == 3 else render_svg_2d(coords, seq, meta, args.which)
        args.out.write_text(svg + "\n")
        print(f"wrote {args.out}")
    if args.ascii or not args.out:
        print(render_ascii(coords, seq))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
