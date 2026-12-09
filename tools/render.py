#!/usr/bin/env python3
"""Render an ANASTASIS HP-lattice conformation as SVG or ASCII.

Reads the `coord` / `best_coord` lines printed by `src/hp2d.cy`.

    coyote-apple run src/hp2d.cy --cpu > run.txt
    python3 tools/render.py --in run.txt --which best --out docs/fold.svg
    python3 tools/render.py --in run.txt --which best --ascii
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

H_COLOR = "#111827"
P_COLOR = "#f9fafb"
BOND = "#9ca3af"
BG = "#ffffff"


def parse_run(text: str):
    final: dict[int, tuple[int, int]] = {}
    best: dict[int, tuple[int, int]] = {}
    meta: dict[str, str] = {}
    for line in text.splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "coord" and len(parts) == 4:
            final[int(parts[1])] = (int(parts[2]), int(parts[3]))
        elif parts[0] == "best_coord" and len(parts) == 4:
            best[int(parts[1])] = (int(parts[2]), int(parts[3]))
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


def render_svg(coords: dict[int, tuple[int, int]], seq: list[int], meta: dict[str, str], which: str) -> str:
    xs = [p[0] for p in coords.values()]
    ys = [p[1] for p in coords.values()]
    minx, maxx = min(xs), max(xs)
    miny, maxy = min(ys), max(ys)
    w, h = maxx - minx + 1, maxy - miny + 1
    cell = 44
    pad = 40
    width = w * cell + 2 * pad
    height = h * cell + 2 * pad + 60

    def px(x: int) -> float:
        return pad + (x - minx + 0.5) * cell

    def py(y: int) -> float:
        return pad + 40 + (maxy - y + 0.5) * cell

    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">',
        f'<rect width="100%" height="100%" fill="{BG}"/>',
    ]

    energy = meta.get("best_energy" if which == "best" else "final_energy", "?")
    steps = meta.get("steps", "?")
    out.append(
        f'<text x="{pad}" y="28" font-family="ui-monospace,Menlo,monospace" '
        f'font-size="15" fill="#374151">ANASTASIS · {len(seq)} residues · '
        f'{steps} reversible steps · E = {energy}</text>'
    )

    ordered = [coords[i] for i in range(len(coords))]
    for (x0, y0), (x1, y1) in zip(ordered, ordered[1:]):
        out.append(
            f'<line x1="{px(x0):.1f}" y1="{py(y0):.1f}" '
            f'x2="{px(x1):.1f}" y2="{py(y1):.1f}" '
            f'stroke="{BOND}" stroke-width="7" stroke-linecap="round"/>'
        )

    for i, (x, y) in coords.items():
        is_h = seq[i] == 1
        fill = H_COLOR if is_h else P_COLOR
        out.append(
            f'<circle cx="{px(x):.1f}" cy="{py(y):.1f}" r="14" '
            f'fill="{fill}" stroke="#374151" stroke-width="1.5"/>'
        )
        if i == 0:
            out.append(
                f'<text x="{px(x):.1f}" y="{py(y) + 5:.1f}" text-anchor="middle" '
                f'font-family="ui-monospace,Menlo,monospace" font-size="11" '
                f'fill="#f9fafb">N</text>'
            )
        elif i == len(coords) - 1:
            out.append(
                f'<text x="{px(x):.1f}" y="{py(y) + 5:.1f}" text-anchor="middle" '
                f'font-family="ui-monospace,Menlo,monospace" font-size="11" '
                f'fill="{"#f9fafb" if is_h else "#111827"}">C</text>'
            )

    out.append(
        f'<text x="{pad}" y="{height - 14}" font-family="ui-monospace,Menlo,monospace" '
        f'font-size="12" fill="#6b7280">filled = H (hydrophobic) · hollow = P (polar) · '
        f'garbage_bits = 0 · Landauer = 0 J</text>'
    )
    out.append("</svg>")
    return "\n".join(out)


def render_ascii(coords: dict[int, tuple[int, int]], seq: list[int]) -> str:
    xs = [p[0] for p in coords.values()]
    ys = [p[1] for p in coords.values()]
    minx, maxx = min(xs), max(xs)
    miny, maxy = min(ys), max(ys)
    grid = [[" "] * (maxx - minx + 1) for _ in range(maxy - miny + 1)]
    for i, (x, y) in coords.items():
        grid[maxy - y][x - minx] = "H" if seq[i] == 1 else "o"
    return "\n".join("".join(row) for row in grid)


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

    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(render_svg(coords, seq, meta, args.which) + "\n")
        print(f"wrote {args.out}")
    if args.ascii or not args.out:
        print(render_ascii(coords, seq))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
