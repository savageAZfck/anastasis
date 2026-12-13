#!/usr/bin/env python3
"""Render a recorded PTY take to video.

The byte stream is the genuine session (real shell, real commands, real
output). The renderer reconstructs the terminal screen from the stream.
Playback compression: the marked compute region is sped up 10x and any
idle gap > 3s is sped up 20x; a TIMELAPSE badge is burned in whenever
the frame's source time is inside a compressed region. All text shown
is verbatim program/shell output.
"""
import base64, codecs, json, math, sys
from PIL import Image, ImageDraw, ImageFont
import numpy as np

EVENTS = json.load(open("/tmp/take_events.json"))
OUT_MP4 = "demo/anastasis_live_take.mp4"
OUT_GIF = "demo/anastasis_live_take.gif"

COLS, ROWS = 100, 34
FONT_PATH = "/System/Library/Fonts/SFNSMono.ttf"
FONT_SIZE = 20
LINE_H = 25
MARGIN_X, MARGIN_Y = 36, 30
W = MARGIN_X * 2 + COLS * 12 + 8
H = MARGIN_Y * 2 + ROWS * LINE_H + 34

FG_COLORS = {
    None: (210, 220, 235), 31: (255, 110, 110), 32: (90, 230, 140),
    33: (255, 210, 110), 34: (120, 180, 255), 35: (255, 140, 255),
    36: (110, 225, 255), 37: (240, 244, 250),
    91: (255, 140, 140), 92: (140, 255, 170), 93: (255, 225, 150),
    94: (150, 200, 255), 96: (160, 240, 255), 97: (255, 255, 255),
}

class Term:
    def __init__(self):
        self.lines = [[(" ", None, False)] * COLS]
        self.row = 0
        self.col = 0
        self.fg = None
        self.bold = False
        self.inverse = False
        self.state = "norm"
        self.csi = ""
        self.decoder = codecs.getincrementaldecoder("utf-8")("replace")

    def _ensure(self):
        while self.row >= len(self.lines):
            self.lines.append([(" ", None, False)] * COLS)

    def _newline(self):
        self.row += 1
        self.col = 0
        self._ensure()

    def _put(self, ch):
        if self.inverse and ch == "%":
            return  # zsh partial-line marker artifact
        if self.col >= COLS:
            self._newline()
        self._ensure()
        self.lines[self.row][self.col] = (ch, self.fg, self.bold)
        self.col += 1

    def _sgr(self, params):
        if not params:
            params = [0]
        for p in params:
            if p == 0:
                self.fg, self.bold, self.inverse = None, False, False
            elif p == 1:
                self.bold = True
            elif p == 7:
                self.inverse = True
            elif p == 22:
                self.bold = False
            elif p == 27:
                self.inverse = False
            elif p == 39:
                self.fg = None
            elif 30 <= p <= 37 or 90 <= p <= 97:
                self.fg = p

    def _csi(self, final):
        raw = self.csi
        priv = raw.startswith("?")
        nums = []
        for part in raw.lstrip("?").split(";"):
            try:
                nums.append(int(part) if part else 0)
            except ValueError:
                nums.append(0)
        if priv:
            return
        if final == "m":
            self._sgr(nums)
        elif final == "J":
            mode = nums[0] if nums else 0
            if mode == 0:
                for c in range(self.col, COLS):
                    self.lines[self.row][c] = (" ", None, False)
                del self.lines[self.row + 1:]
            elif mode == 2:
                self.lines = [[(" ", None, False)] * COLS]
                self.row = self.col = 0
                self._ensure()
        elif final == "K":
            mode = nums[0] if nums else 0
            if mode == 0:
                for c in range(self.col, COLS):
                    self.lines[self.row][c] = (" ", None, False)
            elif mode == 2:
                self.lines[self.row] = [(" ", None, False)] * COLS
        elif final in "Hf":
            self.row = max(0, (nums[0] - 1) if len(nums) > 0 and nums[0] else 0)
            self.col = max(0, (nums[1] - 1) if len(nums) > 1 and nums[1] else 0)
            self._ensure()
        elif final == "A":
            self.row = max(0, self.row - (nums[0] or 1))
        elif final == "B":
            self.row += nums[0] or 1
            self._ensure()
        elif final == "C":
            self.col = min(COLS - 1, self.col + (nums[0] or 1))
        elif final == "D":
            self.col = max(0, self.col - (nums[0] or 1))
        elif final == "G":
            self.col = max(0, (nums[0] - 1) if nums and nums[0] else 0)

    def feed(self, data: bytes):
        text = self.decoder.decode(data)
        for ch in text:
            o = ord(ch)
            if self.state == "esc":
                if ch == "[":
                    self.state = "csi"
                    self.csi = ""
                elif ch == "]":
                    self.state = "osc"
                else:
                    self.state = "norm"
                continue
            if self.state == "osc":
                if ch == "\x07":
                    self.state = "norm"
                continue
            if self.state == "csi":
                if "@" <= ch <= "~":
                    self._csi(ch)
                    self.csi = ""
                    self.state = "norm"
                else:
                    self.csi += ch
                continue
            if ch == "\x1b":
                self.state = "esc"
            elif ch == "\r":
                self.col = 0
            elif ch == "\n":
                self._newline()
            elif ch == "\b":
                self.col = max(0, self.col - 1)
            elif ch == "\t":
                nxt = (self.col // 8 + 1) * 8
                while self.col < nxt and self.col < COLS:
                    self._put(" ")
            elif ch == "\x07" or o < 32:
                pass
            else:
                self._put(ch)

    def visible_lines(self):
        end = self.row + 1
        start = max(0, end - ROWS)
        view = self.lines[start:end]
        while len(view) < ROWS:
            view.append([(" ", None, False)] * COLS)
        return view

# ---- timeline mapping with honest compression ----
marks = [(e["t"], e["mark"]) for e in EVENTS if "mark" in e]
cstart = next(t for t, m in marks if m == "compress_start")
cend = next(t for t, m in marks if m == "compress_end")
data_events = [(e["t"], base64.b64decode(e["data"])) for e in EVENTS if "data" in e]
t_end = data_events[-1][0] + 1.0

def factor_at(t0, t1):
    mid = (t0 + t1) / 2
    if cstart <= mid <= cend:
        return 10.0
    if t1 - t0 > 3.0:
        return 20.0
    return 1.0

# breakpoints: (real_t, video_t)
bounds = sorted({0.0, cstart, cend, t_end} | {t for t, _ in data_events})
bp = [(0.0, 0.0)]
vt = 0.0
for a, b in zip(bounds, bounds[1:]):
    vt += (b - a) / factor_at(a, b)
    bp.append((b, vt))

def real_to_video(t):
    for (r0, v0), (r1, v1) in zip(bp, bp[1:]):
        if r0 <= t <= r1:
            return v0 + (v1 - v0) * (t - r0) / max(r1 - r0, 1e-9)
    return bp[-1][1]

def video_to_real(v):
    for (r0, v0), (r1, v1) in zip(bp, bp[1:]):
        if v0 <= v <= v1:
            return r0 + (r1 - r0) * (v - v0) / max(v1 - v0, 1e-9)
    return bp[-1][0]

def is_compressed(real_t):
    if cstart <= real_t <= cend:
        return True
    # inside an idle gap > 3s between data events?
    prev = 0.0
    for t, _ in data_events:
        if prev < real_t <= t and t - prev > 3.0:
            return True
        prev = t
    return False

font = ImageFont.truetype(FONT_PATH, FONT_SIZE)
try:
    font_bold = ImageFont.truetype("/System/Library/Fonts/Supplementary/Arial Bold.ttf", FONT_SIZE)
except Exception:
    font_bold = font
badge_font = ImageFont.truetype(FONT_PATH, 17)
CHAR_W = font.getlength("M")

def draw_screen(term, timelapse):
    img = Image.new("RGB", (W, H), (10, 13, 20))
    d = ImageDraw.Draw(img)
    d.rounded_rectangle([6, 6, W - 6, H - 6], radius=10, outline=(52, 62, 82), width=2)
    view = term.visible_lines()
    for r, line in enumerate(view):
        y = MARGIN_Y + r * LINE_H
        c = 0
        while c < COLS:
            ch, fg, bold = line[c]
            if ch == " " and fg is None and not bold:
                c += 1
                continue
            run = [ch]
            c2 = c + 1
            while c2 < COLS and line[c2][1] == fg and line[c2][2] == bold and line[c2][0] != " ":
                run.append(line[c2][0])
                c2 += 1
            f = font_bold if bold else font
            d.text((MARGIN_X + c * CHAR_W, y), "".join(run), font=f,
                   fill=FG_COLORS.get(fg, FG_COLORS[None]))
            c = c2
        # cursor block at end of active line
    if timelapse:
        label = "TIMELAPSE - output verbatim"
        tw = badge_font.getlength(label)
        x0 = W - MARGIN_X - tw - 18
        d.rounded_rectangle([x0, 12, W - MARGIN_X + 4, 40], radius=6,
                            fill=(58, 44, 16), outline=(150, 120, 60))
        d.text((x0 + 10, 16), label, font=badge_font, fill=(255, 214, 140))
    return img

FPS = 24
PAD = 0.7
total_video = bp[-1][1] + PAD * 2
n_frames = int(total_video * FPS)
print(f"real={t_end:.1f}s video={total_video:.1f}s frames={n_frames} char_w={CHAR_W:.2f}")

term = Term()
ev_i = 0
frames = []
for fi in range(n_frames):
    v = fi / FPS - PAD
    rt = 0.0 if v <= 0 else min(video_to_real(v), t_end)
    while ev_i < len(data_events) and data_events[ev_i][0] <= rt:
        term.feed(data_events[ev_i][1])
        ev_i += 1
    frames.append(draw_screen(term, is_compressed(rt)))

import imageio
writer = imageio.get_writer(OUT_MP4, fps=FPS, codec="libx264",
                            pixelformat="yuv420p", ffmpeg_params=["-crf", "20", "-preset", "medium"])
for im in frames:
    writer.append_data(np.asarray(im.resize((1280, 928), Image.LANCZOS)))
writer.close()
print("mp4 written:", OUT_MP4)

gif_frames = []
for im in frames[::3]:
    small = im.resize((800, round(800 * H / W)), Image.LANCZOS)
    p = small.convert("P", palette=Image.ADAPTIVE, colors=160)
    p.info["duration"] = int(1000 / (FPS / 3))
    gif_frames.append(p)
gif_frames[0].save(OUT_GIF, save_all=True, append_images=gif_frames[1:], loop=0, optimize=True)
print("gif written:", OUT_GIF, "frames:", len(gif_frames))
