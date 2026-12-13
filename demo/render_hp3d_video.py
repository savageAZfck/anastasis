#!/usr/bin/env python3
"""Render the ANASTASIS hp3d showcase video from hp3d_video snapshot output.

Snapshots are exact program states (packed pos i64s printed by
tools/hp3d_video.cy). Renderer-side interpolation between snapshots is
visual smoothing only; captions state the snapshot cadence.
"""
import math, re, sys
from PIL import Image, ImageDraw, ImageFont
import numpy as np

SRC = sys.argv[1] if len(sys.argv) > 1 else "/tmp/hp3d_video.out"
OUT_MP4 = "demo/anastasis_hp3d.mp4"
OUT_GIF = "demo/anastasis_hp3d.gif"
SEQ = [1,0,0,1,1,0,1,1,0,1,0,0,1,1,0,1,0,1,1,0,1]
N = 21
DIRS = [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
W, H = 960, 900
CX, CY = W // 2, H // 2 - 40
SCALE = 34.0

def font(size):
    for p in ["/System/Library/Fonts/SFNS.ttf",
              "/System/Library/Fonts/Supplementary/Arial Bold.ttf",
              "/System/Library/Fonts/Helvetica.ttc"]:
        try:
            return ImageFont.truetype(p, size)
        except Exception:
            continue
    return ImageFont.load_default()

F_TITLE, F_BIG, F_MED, F_SMALL = font(54), font(34), font(23), font(19)
WHITE, DIM = (235, 240, 248), (150, 165, 190)
H_COL, P_COL = (255, 158, 44), (96, 150, 205)

def decode(pos):
    pts = [(0.0, 0.0, 0.0)]
    x = y = z = 0
    for b in range(N - 1):
        d = DIRS[(pos >> (3 * b)) & 7]
        x, y, z = x + d[0], y + d[1], z + d[2]
        pts.append((float(x), float(y), float(z)))
    return pts

def energy(pts):
    occ = {}
    for i, p in enumerate(pts):
        occ[(round(p[0]), round(p[1]), round(p[2]))] = i
    e = 0
    for i, p in enumerate(pts):
        if not SEQ[i]:
            continue
        rp = (round(p[0]), round(p[1]), round(p[2]))
        for d in DIRS:
            q = (rp[0] + d[0], rp[1] + d[1], rp[2] + d[2])
            j = occ.get(q)
            if j is not None and abs(j - i) > 1 and SEQ[j]:
                e -= 1
    return e // 2

F_snaps, U_snaps, bestat = {}, {}, []
final_pos = None
final_e = best_e = None
for line in open(SRC):
    m = re.match(r'^SNAPF (\d+) (-?\d+)$', line.strip())
    if m:
        F_snaps[int(m.group(1))] = int(m.group(2)) & (1 << 64) - 1 if int(m.group(2)) >= 0 else int(m.group(2)) % (1 << 64)
        continue
    m = re.match(r'^SNAPU (\d+) (-?\d+)$', line.strip())
    if m:
        U_snaps[int(m.group(1))] = int(m.group(2)) % (1 << 64)
        continue
    m = re.match(r'^BESTAT (\d+) (-?\d+) (-?\d+)$', line.strip())
    if m:
        bestat.append((int(m.group(1)), int(m.group(2)) % (1 << 64), int(m.group(3))))
        continue
    m = re.match(r'^final_pos (-?\d+)$', line.strip())
    if m:
        final_pos = int(m.group(1)) % (1 << 64)
    m = re.match(r'^final_energy (-?\d+)$', line.strip())
    if m:
        final_e = int(m.group(1))
    m = re.match(r'^best_energy (-?\d+)$', line.strip())
    if m:
        best_e = int(m.group(1))

for k in U_snaps:
    assert U_snaps[k] == F_snaps[k], f"snapshot mismatch at step {k}"
STEPS = max(F_snaps)
assert F_snaps[STEPS] == final_pos and U_snaps[0] == 0
print(f"F snaps={len(F_snaps)} U snaps={len(U_snaps)} bestat={bestat[-1]}")

def interp(a, b, t):
    return [tuple(a[i][k] + (b[i][k] - a[i][k]) * t for k in range(3)) for i in range(N)]

def radius_of(pts):
    cx = sum(p[0] for p in pts) / N
    cy = sum(p[1] for p in pts) / N
    cz = sum(p[2] for p in pts) / N
    return max(math.dist(p, (cx, cy, cz)) for p in pts)

def draw_frame(pts, az_deg, bond_col, scale=34.0):
    az = math.radians(az_deg)
    el = math.radians(17)
    cx = sum(p[0] for p in pts) / N
    cy = sum(p[1] for p in pts) / N
    cz = sum(p[2] for p in pts) / N
    rot = []
    for (x, y, z) in pts:
        x, y, z = x - cx, y - cy, z - cz
        x1 = x * math.cos(az) - z * math.sin(az)
        z1 = x * math.sin(az) + z * math.cos(az)
        y1 = y * math.cos(el) - z1 * math.sin(el)
        z2 = y * math.sin(el) + z1 * math.cos(el)
        persp = 1.0 / (1.0 + z2 * 0.03)
        rot.append((x1, y1, z2, persp))
    img = Image.new("RGB", (W, H), (4, 4, 8))
    d = ImageDraw.Draw(img)
    bonds = []
    for i in range(N - 1):
        bonds.append((-(rot[i][2] + rot[i + 1][2]) / 2, i))
    for _, i in reversed(sorted(bonds)):
        p, q = rot[i], rot[i + 1]
        d.line([CX + p[0] * scale * p[3], CY - p[1] * scale * p[3],
                CX + q[0] * scale * q[3], CY - q[1] * scale * q[3]],
               fill=bond_col, width=max(3, int(scale * 0.16)))
    for idx in sorted(range(N), key=lambda i: -rot[i][2]):
        x, y, z, persp = rot[idx]
        sx, sy = CX + x * scale * persp, CY - y * scale * persp
        r = scale * 0.44 * persp
        base = H_COL if SEQ[idx] else P_COL
        d.ellipse([sx - r, sy - r, sx + r, sy + r], fill=base)
        lite = tuple(min(255, c + (255 - c) * 55 // 100) for c in base)
        hr = r * 0.45
        d.ellipse([sx - r * 0.35 - hr, sy - r * 0.4 - hr,
                   sx - r * 0.35 + hr, sy - r * 0.4 + hr], fill=lite)
    return img

def caption(img, left, right, sub=None):
    d = ImageDraw.Draw(img)
    d.text((60, H - 130), left, font=F_BIG, fill=WHITE)
    tw = d.textlength(right, font=F_MED)
    d.text((W - 60 - tw, H - 122), right, font=F_MED, fill=DIM)
    if sub:
        d.text((60, H - 82), sub, font=F_MED, fill=DIM)

def card(lines, sub=None):
    img = Image.new("RGB", (W, H), (4, 4, 8))
    d = ImageDraw.Draw(img)
    y = H // 2 - 120
    for ln in lines:
        tw = d.textlength(ln, font=F_TITLE)
        d.text(((W - tw) / 2, y), ln, font=F_TITLE, fill=WHITE)
        y += 70
    if sub:
        tw = d.textlength(sub, font=F_MED)
        d.text(((W - tw) / 2, y + 4), sub, font=F_MED, fill=DIM)
    return img

frames = []  # (img, hold_ms)
frames.append((card(["ANASTASIS"],
                     "molecular dynamics that runs backward exactly — and proves it"), 1900))

BOND_F, BOND_B = (120, 130, 150), (190, 150, 90)
BEST_STEP, BEST_POS_INT, BEST_E = bestat[-1]
best_pts = decode(BEST_POS_INT)

def state_at(snaps_sorted, frac_idx):
    pass

fsteps = sorted(F_snaps)
az = -35.0
scale = 30.0
shown_best = False
for si in range(len(fsteps) - 1):
    s0, s1 = fsteps[si], fsteps[si + 1]
    p0, p1 = decode(F_snaps[s0]), decode(F_snaps[s1])
    for sub in range(3):
        t = sub / 3
        pts = interp(p0, p1, t)
        step_now = int(s0 + (s1 - s0) * t)
        tgt = min(140.0, max(20.0, 250.0 / max(radius_of(pts), 1.2)))
        scale += (tgt - scale) * 0.07
        im = draw_frame(pts, az, BOND_F, scale)
        az += 0.22
        caption(im, f"STEP {step_now:,}", f"E = {energy(p0) if sub == 0 else energy(p1)}",
                "folding · 21 residues · 3D HP lattice")
        frames.append((im, 85))
    if not shown_best and s1 >= BEST_STEP:
        im = draw_frame(best_pts, az, BOND_F, min(140.0, max(20.0, 250.0 / max(radius_of(best_pts), 1.2))))
        az += 0.22
        caption(im, f"STEP {BEST_STEP:,}", f"E = {BEST_E}",
                "best conformation found · hydrophobic core formed")
        frames.append((im, 1500))
        shown_best = True

im = draw_frame(decode(F_snaps[STEPS]), az, BOND_F, scale)
caption(im, f"{STEPS:,} STEPS", f"E = {final_e} · best {best_e}",
        "unfold needs only the move tape · no conformation was stored")
frames.append((im, 2000))

usteps = sorted(U_snaps, reverse=True)
for si in range(len(usteps) - 1):
    s0, s1 = usteps[si], usteps[si + 1]
    p0, p1 = decode(U_snaps[s0]), decode(U_snaps[s1])
    for sub in range(3):
        t = sub / 3
        pts = interp(p0, p1, t)
        step_now = int(s0 + (s1 - s0) * t)
        tgt = min(140.0, max(20.0, 250.0 / max(radius_of(pts), 1.2)))
        scale += (tgt - scale) * 0.07
        im = draw_frame(pts, az, BOND_B, scale)
        az += 0.22
        caption(im, f"UNFOLDING · STEP {step_now:,}", f"E = {energy(p0) if sub == 0 else energy(p1)}",
                "uncall down the tape · inverse derived by the compiler")
        frames.append((im, 85))

im = draw_frame(decode(U_snaps[0]), az, BOND_B, scale)
caption(im, "STEP 0 — BIT-IDENTICAL", "recovered = 1",
        "the starting rod, exactly · no snapshot was ever taken by the kernel")
frames.append((im, 2100))

frames.append((card([f"{STEPS:,} steps there and back.",
                      "max|Δ| 0 · 0 garbage bits · 4,664 gates"],
                     "ANASTASIS · reversible molecular dynamics"), 2600))

print(f"frames={len(frames)} runtime={sum(h for _, h in frames)/1000:.1f}s")

import imageio
writer = imageio.get_writer(OUT_MP4, fps=30, codec="libx264",
                            pixelformat="yuv420p", ffmpeg_params=["-crf", "19", "-preset", "medium"])
for im, hold in frames:
    arr = np.asarray(im)
    for _ in range(max(1, round(hold / 1000 * 30))):
        writer.append_data(arr)
writer.close()
print("mp4 written:", OUT_MP4)

gif_frames = []
for im, hold in frames:
    small = im.resize((640, round(640 * H / W)), Image.LANCZOS)
    p = small.convert("P", palette=Image.ADAPTIVE, colors=128)
    p.info["duration"] = int(hold)
    gif_frames.append(p)
gif_frames[0].save(OUT_GIF, save_all=True, append_images=gif_frames[1:], loop=0, optimize=True)
print("gif written:", OUT_GIF)
