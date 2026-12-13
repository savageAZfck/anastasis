#!/usr/bin/env python3
"""Record a REAL terminal take (v2): prompt-detection instead of sentinels.
zsh emits ESC[J$ (clear-to-eol + PS1) only when a command has finished and
the prompt is redrawn; typed echo can never contain that sequence.
Output: JSON events to /tmp/take_events.json (overwrites v1).
"""
import base64, fcntl, json, os, pty, select, struct, subprocess, termios, time

ROOT = "/Users/adamclark/Documents/Documents - savag3’s MacBook Air/Default Project/anastasis"
COYOTE = os.path.expanduser("~/coyote-apple/target/release/coyote-apple")
PROMPT = b"\x1b[J$ "
EVENTS = []
T0 = time.monotonic()

def rec(data: bytes):
    EVENTS.append({"t": round(time.monotonic() - T0, 3),
                   "data": base64.b64encode(data).decode()})

def mark(name):
    EVENTS.append({"mark": name, "t": round(time.monotonic() - T0, 3)})

master, slave = pty.openpty()
fcntl.ioctl(slave, termios.TIOCSWINSZ, struct.pack("HHHH", 34, 100, 0, 0))
env = dict(os.environ)
env.update({"TERM": "xterm-256color", "PS1": "$ ", "COYOTE": COYOTE,
            "HOME": os.path.expanduser("~")})
proc = subprocess.Popen(["/bin/zsh", "-f", "-i"], stdin=slave, stdout=slave,
                        stderr=slave, cwd=ROOT, env=env, close_fds=True)
os.close(slave)

def drain_until_prompt(timeout):
    buf = b""
    deadline = time.monotonic() + timeout
    while PROMPT not in buf and time.monotonic() < deadline:
        r, _, _ = select.select([master], [], [], 0.25)
        if r:
            try:
                chunk = os.read(master, 65536)
            except OSError:
                break
            if not chunk:
                break
            rec(chunk)
            buf += chunk
    return PROMPT in buf

def drain_quiet(quiet=0.8, maxwait=6):
    last = time.monotonic()
    deadline = last + maxwait
    while time.monotonic() < deadline:
        r, _, _ = select.select([master], [], [], 0.2)
        if r:
            try:
                chunk = os.read(master, 65536)
            except OSError:
                break
            if chunk:
                rec(chunk)
                last = time.monotonic()
        elif time.monotonic() - last > quiet:
            break

def send(cmd: str):
    n = len(cmd)
    step = max(1, n // 6)
    for i in range(0, n, step):
        os.write(master, cmd[i:i + step].encode())
        time.sleep(0.045)
    os.write(master, b"\n")
    time.sleep(0.15)

def run(cmd, timeout=60, label=""):
    ok = drain_until_prompt(timeout)
    print(f"[{time.monotonic()-T0:7.1f}s] {label or cmd[:60]}... prompt={'OK' if ok else 'TIMEOUT'}")
    return ok

time.sleep(0.8)
drain_quiet(0.5, 3)

send("echo '# ANASTASIS Phase 2: 3D reversible folding, live run'")
run("title", label="title echo")
send("./bin/anastasis version")
run("version", label="version")
send("sed -n '13,23p' src/hp3d.cy")
run("kernel", label="show kernel")
send("echo '# apply(pos, mv) is an involution. uncall runs it backward.'")
run("kernel-note", label="kernel note")

mark("compress_start")
send("( s=0; while true; do printf '\\r  folding... %ss elapsed' $s; s=$((s+1)); sleep 1; done ) & TICK=$!; "
     "time $COYOTE run src/hp3d.cy; kill $TICK 2>/dev/null; echo")
run("compute", timeout=400, label="hp3d fold+unfold (stock)")
mark("compress_end")

send("$COYOTE revcheck src/hp3d.cy")
run("revcheck", timeout=120, label="revcheck")
send("$COYOTE rev_emit src/hp3d.cy 2>/dev/null | grep -E '\"gates\":|garbage_bits_max|landauer_floor|\"verdict\"'")
run("rev_emit", timeout=120, label="rev_emit grep")
send("$COYOTE certify --check certs/hp3d.cert.json 2>&1 | tail -2")
run("certify", timeout=900, label="certify --check")
send("echo; echo '300,000 steps - best E=-12 - recovered=1 - 4,664 gates - 0 garbage bits'")
run("verdict", label="verdict echo")
send("echo 'Reproduce from the repo root: ./bin/anastasis demo'")
run("reproduce", label="reproduce line")

time.sleep(0.8)
drain_quiet(0.5, 3)
try:
    os.write(master, b"exit\n")
    time.sleep(0.4)
    proc.terminate()
except Exception:
    pass

json.dump(EVENTS, open("/tmp/take_events.json", "w"))
print(f"saved {len(EVENTS)} events, real duration {time.monotonic()-T0:.1f}s")
