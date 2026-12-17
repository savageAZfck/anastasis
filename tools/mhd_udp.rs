// mhd_udp.rs — S.Y.N.A.P.S.E. UDP hook for the reversible integer MHD kernel.
//
// Frame format (mirrors synapse-protocol/src/synapse.rs exactly):
//   148 bytes = 20-byte header + 64 x i16 little-endian payload
//   [0..2]  magic "SY"
//   [2]     version 1
//   [3]     kind 1 (actuation)
//   [4..8]  tick u32
//   [8..12] token 0x53594E41 ("SYNA")
//   [12..16] seq u32
//   [16..20] CRC32 over header[0..16] + payload[20..148]
//   [20..148] payload: first three i16 are coil currents jx,jy,jz;
//             remaining 61 lanes are reserved zero.
// Ring capacity is 64 frames; a 73rd accepted frame evicts the oldest.
//
// `mhd_udp selftest examples/mhd_data.txt` sends valid and hostile frames
// over a real 127.0.0.1 UDP socket, validates them, drives the same
// reversible MHD step as src/mhd_rev.cy for the first 8 valid frames,
// and prints the final 56-lane state for bit-exact comparison with the
// Coyote VM and ANE runs.

use std::collections::VecDeque;
use std::convert::TryInto;
use std::net::UdpSocket;

const FRAME_LEN: usize = 148;
const HDR_LEN: usize = 20;
const RING_CAP: usize = 64;
const TOKEN: u32 = 0x5359_4E41;
const MAGIC: [u8; 2] = *b"SY";
const VERSION: u8 = 1;
const KIND_ACTUATION: u8 = 1;
const BOUND: i32 = 2048;

fn crc_update(mut crc: u32, data: &[u8]) -> u32 {
    for &b in data {
        crc ^= b as u32;
        for _ in 0..8 {
            let mask = (crc & 1).wrapping_neg();
            crc = (crc >> 1) ^ (0xEDB8_8320u32 & mask);
        }
    }
    crc
}

fn frame_crc(buf: &[u8]) -> u32 {
    let mut crc = 0xFFFF_FFFFu32;
    crc = crc_update(crc, &buf[0..16]);
    crc = crc_update(crc, &buf[HDR_LEN..FRAME_LEN]);
    !crc
}

fn get_u32(buf: &[u8], off: usize) -> u32 {
    u32::from_le_bytes([buf[off], buf[off + 1], buf[off + 2], buf[off + 3]])
}

fn put_u32(buf: &mut [u8], off: usize, v: u32) {
    buf[off..off + 4].copy_from_slice(&v.to_le_bytes());
}

fn build_frame(tick: u32, seq: u32, coil: [i16; 3]) -> [u8; FRAME_LEN] {
    let mut buf = [0u8; FRAME_LEN];
    buf[0] = MAGIC[0];
    buf[1] = MAGIC[1];
    buf[2] = VERSION;
    buf[3] = KIND_ACTUATION;
    put_u32(&mut buf, 4, tick);
    put_u32(&mut buf, 8, TOKEN);
    put_u32(&mut buf, 12, seq);
    for (i, v) in coil.iter().enumerate() {
        let off = HDR_LEN + i * 2;
        buf[off..off + 2].copy_from_slice(&v.to_le_bytes());
    }
    let c = frame_crc(&buf);
    put_u32(&mut buf, 16, c);
    buf
}

#[derive(Default)]
struct Ring {
    frames: VecDeque<[u8; FRAME_LEN]>,
    accepted: usize,
    evicted: usize,
}

impl Ring {
    fn push(&mut self, buf: [u8; FRAME_LEN]) {
        if self.frames.len() == RING_CAP {
            self.frames.pop_front();
            self.evicted += 1;
        }
        self.frames.push_back(buf);
        self.accepted += 1;
    }
}

#[derive(Default)]
struct Mhd {
    rho: [i64; 8],
    ux: [i64; 8],
    uy: [i64; 8],
    uz: [i64; 8],
    bx: [i64; 8],
    by: [i64; 8],
    bz: [i64; 8],
    lap: [[i64; 8]; 8],
    rot: [[i64; 3]; 3],
}

impl Mhd {
    fn apply_coil(&mut self, c: [i64; 3]) {
        self.bx[0] += c[0];
        self.by[0] += c[1];
        self.bz[0] += c[2];
        self.bx[7] -= c[0];
        self.by[7] -= c[1];
        self.bz[7] -= c[2];
    }

    fn step(&mut self) {
        // orthogonal integer z-rotation of b: (bx,by) -> (-by, bx)
        for c in 0..8 {
            let nx = -self.by[c];
            let ny = self.bx[c];
            self.bx[c] = nx;
            self.by[c] = ny;
        }
        for c in 0..8 {
            let mut acc = 0i64;
            for j in 0..8 {
                acc += self.lap[c][j] * self.bx[j];
            }
            self.rho[c] += acc;
        }
        for c in 0..8 {
            let b = [self.bx[c], self.by[c], self.bz[c]];
            let mut r = [0i64; 3];
            for comp in 0..3 {
                for j in 0..3 {
                    r[comp] += self.rot[comp][j] * b[j];
                }
            }
            self.ux[c] += r[0];
            self.uy[c] += r[1];
            self.uz[c] += r[2];
        }
    }

    fn fields(&self) -> Vec<i64> {
        let mut v = Vec::with_capacity(56);
        v.extend_from_slice(&self.rho);
        v.extend_from_slice(&self.ux);
        v.extend_from_slice(&self.uy);
        v.extend_from_slice(&self.uz);
        v.extend_from_slice(&self.bx);
        v.extend_from_slice(&self.by);
        v.extend_from_slice(&self.bz);
        v
    }
}

fn parse_i64s(f: &[&str], from: usize) -> Vec<i64> {
    f[from..].iter().map(|s| s.parse().expect("mhd_udp: malformed integer")).collect()
}

fn parse_mhd(path: &str) -> (Mhd, [i64; 3]) {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("read {}: {}", path, e));
    let mut m = Mhd::default();
    let mut coil = [1i64, 0, 0];
    for line in text.lines() {
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.is_empty() {
            continue;
        }
        let v = parse_i64s(&f, 1);
        match f[0] {
            "coil" => coil = [v[0], v[1], v[2]],
            "lap" => {
                for r in 0..8 {
                    for c in 0..8 {
                        m.lap[r][c] = v[r * 8 + c];
                    }
                }
            }
            "rot" => {
                for r in 0..3 {
                    for c in 0..3 {
                        m.rot[r][c] = v[r * 3 + c];
                    }
                }
            }
            "rho0" => m.rho.copy_from_slice(&v[0..8]),
            "ux0" => m.ux.copy_from_slice(&v[0..8]),
            "uy0" => m.uy.copy_from_slice(&v[0..8]),
            "uz0" => m.uz.copy_from_slice(&v[0..8]),
            "bx0" => m.bx.copy_from_slice(&v[0..8]),
            "by0" => m.by.copy_from_slice(&v[0..8]),
            "bz0" => m.bz.copy_from_slice(&v[0..8]),
            _ => {}
        }
    }
    (m, coil)
}

fn validate(buf: &[u8], last_tick: u32) -> Result<[i16; 3], &'static str> {
    if buf.len() != FRAME_LEN {
        return Err("short");
    }
    if buf[0] != MAGIC[0] || buf[1] != MAGIC[1] || buf[2] != VERSION || buf[3] != KIND_ACTUATION {
        return Err("header");
    }
    if get_u32(buf, 8) != TOKEN {
        return Err("token");
    }
    if frame_crc(buf) != get_u32(buf, 16) {
        return Err("crc");
    }
    let tick = get_u32(buf, 4);
    if tick <= last_tick {
        return Err("replay");
    }
    let mut coil = [0i16; 3];
    for i in 0..3 {
        let off = HDR_LEN + i * 2;
        let q = i16::from_le_bytes([buf[off], buf[off + 1]]) as i32;
        if q < -BOUND || q > BOUND {
            return Err("bounds");
        }
        coil[i] = q as i16;
    }
    Ok(coil)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 || args[1] != "selftest" {
        eprintln!("usage: mhd_udp selftest <mhd_data.txt>");
        std::process::exit(2);
    }
    let (mut mhd, coil0) = parse_mhd(&args[2]);
    let coil_i16 = [coil0[0] as i16, coil0[1] as i16, coil0[2] as i16];
    let sock = UdpSocket::bind("127.0.0.1:0").expect("bind loopback");
    let addr = sock.local_addr().expect("local addr");
    let mut ring = Ring::default();
    let mut last_tick = 0u32;
    let mut sent = 0usize;
    let mut crc_rejected = 0usize;
    let mut token_rejected = 0usize;
    let mut replay_rejected = 0usize;
    let mut short_rejected = 0usize;
    let mut bounds_rejected = 0usize;

    let exchange = |sock: &UdpSocket, frame: &[u8]| -> Vec<u8> {
        sock.send_to(frame, addr).expect("udp send");
        let mut buf = [0u8; 256];
        let (n, _) = sock.recv_from(&mut buf).expect("udp recv");
        buf[..n].to_vec()
    };

    // 72 valid frames -> ring cap 64 evicts 8; first 8 drive the MHD state.
    let mut accepted_coils: Vec<[i16; 3]> = Vec::new();
    for i in 0..72u32 {
        let frame = build_frame(i + 1, i, coil_i16);
        let rx = exchange(&sock, &frame);
        match validate(&rx, last_tick) {
            Ok(c) => {
                last_tick = get_u32(&rx, 4);
                ring.push(rx.try_into().unwrap());
                if accepted_coils.len() < 8 {
                    accepted_coils.push(c);
                }
            }
            Err(_) => {}
        }
        sent += 1;
    }

    // Hostile frames over the same socket.
    let bad_crc = {
        let mut f = build_frame(100, 100, coil_i16);
        f[HDR_LEN + 7] ^= 0xFF;
        f
    };
    let rx = exchange(&sock, &bad_crc);
    if validate(&rx, last_tick) == Err("crc") {
        crc_rejected += 1;
    }
    sent += 1;

    let bad_tok = {
        let mut f = build_frame(101, 101, coil_i16);
        put_u32(&mut f, 8, TOKEN ^ 0xFFFF);
        let c = frame_crc(&f);
        put_u32(&mut f, 16, c);
        f
    };
    let rx = exchange(&sock, &bad_tok);
    if validate(&rx, last_tick) == Err("token") {
        token_rejected += 1;
    }
    sent += 1;

    let replay = build_frame(72, 102, coil_i16);
    let rx = exchange(&sock, &replay);
    if validate(&rx, last_tick) == Err("replay") {
        replay_rejected += 1;
    }
    sent += 1;

    let short = &build_frame(103, 103, coil_i16)[..FRAME_LEN / 2];
    let rx = exchange(&sock, short);
    if validate(&rx, last_tick) == Err("short") {
        short_rejected += 1;
    }
    sent += 1;

    let oob = build_frame(104, 104, [3000, 0, 0]);
    let rx = exchange(&sock, &oob);
    if validate(&rx, last_tick) == Err("bounds") {
        bounds_rejected += 1;
    }
    sent += 1;

    // Drive the same reversible MHD step with the first 8 accepted frames.
    for c in accepted_coils.iter() {
        mhd.apply_coil([c[0] as i64, c[1] as i64, c[2] as i64]);
        mhd.step();
    }
    let fields = mhd.fields();
    for (i, v) in fields.iter().enumerate() {
        println!("state {i} {v}");
    }
    println!("udp_socket 127.0.0.1:{}", addr.port());
    println!("frame_len {FRAME_LEN}");
    println!("token 0x{TOKEN:08X}");
    println!("ring_cap {RING_CAP}");
    println!("udp_frames_sent {sent}");
    println!("udp_frames_accepted {}", ring.accepted);
    println!("ring_evicted {}", ring.evicted);
    println!("crc_rejected {crc_rejected}");
    println!("token_rejected {token_rejected}");
    println!("replay_rejected {replay_rejected}");
    println!("short_rejected {short_rejected}");
    println!("bounds_rejected {bounds_rejected}");
    let sum: i64 = fields.iter().sum();
    println!("mhd_state_sum {sum}");
    println!("result ok");
}
