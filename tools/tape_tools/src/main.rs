//! anastasis-tape-tools — provenance tooling for ANASTASIS artifacts,
//! built on the published savageAZfck crates:
//!   manitou            — SHA-256 manifests + drift verification
//!   eidolon-replay     — signed counterfactual divergence reports
//!   flight_tape        — hash-chained flight-recorder bundles
//!   touchstone-identity— Ed25519 attestations over certificates
//!
//! Subcommands:
//!   manifest <root> <repo-id> [-o out.json] [--sign-seed HEX]
//!   verify-manifest <root> <manifest.json>
//!   fork-sign <fork_output.txt> [--seed-hex HEX] [-o report.json]
//!   bundle <output.txt> <workdir> [--subject NAME --version V]
//!   verify-bundle <bundle_dir>
//!   sign-cert <cert.json> [--seed-hex HEX] [-o attestation.json]

use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::{SystemTime, UNIX_EPOCH};

use ed25519_dalek::{SigningKey, VerifyingKey};
use serde_json::{json, Value};

fn flag_val(args: &[String], flag: &str) -> Option<String> {
    args.iter()
        .position(|a| a == flag)
        .and_then(|i| args.get(i + 1).cloned())
}

fn seed32(hex_s: &str) -> Result<[u8; 32], String> {
    let bytes = hex::decode(hex_s).map_err(|e| format!("bad seed hex: {e}"))?;
    bytes
        .try_into()
        .map_err(|_| "seed must be 32 bytes (64 hex chars)".to_string())
}

fn now_secs() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0)
}

fn cmd_manifest(args: &[String]) -> ExitCode {
    let root = args.get(0).map(PathBuf::from);
    let repo_id = args.get(1).cloned();
    let (Some(root), Some(repo_id)) = (root, repo_id) else {
        eprintln!("usage: manifest <root> <repo-id> [-o out.json] [--sign-seed HEX]");
        return ExitCode::from(2);
    };
    let manifest = if let Some(seed_hex) = flag_val(args, "--sign-seed") {
        match seed32(&seed_hex) {
            Ok(seed) => {
                let key = SigningKey::from_bytes(&seed);
                match manitou::record_signed(&root, &repo_id, &key) {
                    Ok(m) => m,
                    Err(e) => {
                        eprintln!("✗ record_signed: {e}");
                        return ExitCode::from(1);
                    }
                }
            }
            Err(e) => {
                eprintln!("✗ {e}");
                return ExitCode::from(2);
            }
        }
    } else {
        match manitou::record(&root, &repo_id) {
            Ok(m) => m,
            Err(e) => {
                eprintln!("✗ record: {e}");
                return ExitCode::from(1);
            }
        }
    };
    let text = serde_json::to_string_pretty(&manifest).unwrap();
    if let Some(out) = flag_val(args, "--out").or_else(|| flag_val(args, "-o")) {
        if let Err(e) = std::fs::write(&out, &text) {
            eprintln!("✗ write {out}: {e}");
            return ExitCode::from(1);
        }
        println!(
            "manifest: {} files -> {out}{}",
            manifest.files.len(),
            if manifest.signature.is_some() { " (signed)" } else { "" }
        );
    } else {
        println!("{text}");
    }
    ExitCode::SUCCESS
}

fn cmd_verify_manifest(args: &[String]) -> ExitCode {
    let (Some(root), Some(mpath)) = (args.get(0).map(PathBuf::from), args.get(1).map(PathBuf::from))
    else {
        eprintln!("usage: verify-manifest <root> <manifest.json>");
        return ExitCode::from(2);
    };
    let manifest: manitou::Manifest = match std::fs::File::open(&mpath)
        .map_err(|e| e.to_string())
        .and_then(|f| serde_json::from_reader(f).map_err(|e| e.to_string()))
    {
        Ok(m) => m,
        Err(e) => {
            eprintln!("✗ read manifest: {e}");
            return ExitCode::from(2);
        }
    };
    let mut ok = true;
    match manitou::verify(&root, &manifest) {
        manitou::Verification::Verified => {
            println!("✓ manifest verified — no drift ({} files)", manifest.files.len());
        }
        manitou::Verification::Drifted(d) => {
            ok = false;
            println!("✗ drift detected");
            for f in &d.added {
                println!("  added:   {f}");
            }
            for f in &d.missing {
                println!("  missing: {f}");
            }
            for f in &d.changed {
                println!("  changed: {f}");
            }
        }
        manitou::Verification::Unverifiable(s) => {
            eprintln!("✗ unverifiable: {s}");
            return ExitCode::from(2);
        }
    }
    if let (Some(sig), Some(pub_hex)) = (&manifest.signature, &manifest.public_key) {
        let _ = sig;
        match hex::decode(pub_hex)
            .ok()
            .and_then(|b| <[u8; 32]>::try_from(b.as_slice()).ok())
            .and_then(|arr| VerifyingKey::from_bytes(&arr).ok())
        {
            Some(vk) if manifest.verify_signature(&vk) => {
                println!("✓ manifest signature valid (pubkey {})", &pub_hex[..16.min(pub_hex.len())]);
            }
            _ => {
                ok = false;
                println!("✗ manifest signature INVALID");
            }
        }
    }
    if ok { ExitCode::SUCCESS } else { ExitCode::from(1) }
}

fn parse_packed_pos(line: &str, tag: &str) -> Option<u64> {
    // lines shaped: "TAG <pos> <more...>"
    let mut it = line.split_whitespace();
    if it.next()? != tag {
        return None;
    }
    it.next()?.parse::<i64>().ok().map(|v| v as u64)
}

fn cmd_fork_sign(args: &[String]) -> ExitCode {
    let Some(path) = args.get(0).map(PathBuf::from) else {
        eprintln!("usage: fork-sign <fork_output.txt> [--seed-hex HEX] [-o report.json]");
        return ExitCode::from(2);
    };
    let text = match std::fs::read_to_string(&path) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("✗ read {path:?}: {e}");
            return ExitCode::from(2);
        }
    };
    let (mut base_pos, mut cf_pos) = (None, None);
    for line in text.lines() {
        if let Some(p) = parse_packed_pos(line, "BASELINE") {
            base_pos = Some(p);
        }
        if let Some(p) = parse_packed_pos(line, "COUNTERFACTUAL") {
            cf_pos = Some(p);
        }
    }
    let (Some(base_pos), Some(cf_pos)) = (base_pos, cf_pos) else {
        eprintln!("✗ fork output missing BASELINE/COUNTERFACTUAL lines");
        return ExitCode::from(2);
    };
    let bonds = |pos: u64| -> Vec<u64> { (0..20).map(|b| (pos >> (3 * b)) & 7).collect() };
    let (base, cf) = (bonds(base_pos), bonds(cf_pos));
    let entries: Vec<Value> = (0..20usize)
        .map(|b| json!({"bond": b, "base": base[b], "cf": cf[b]}))
        .collect();
    let issuer = if let Some(seed_hex) = flag_val(args, "--seed-hex") {
        match seed32(&seed_hex) {
            Ok(seed) => eidolon_replay::Identity::from_bytes(&seed),
            Err(e) => {
                eprintln!("✗ {e}");
                return ExitCode::from(2);
            }
        }
    } else {
        let id = eidolon_replay::Identity::generate();
        eprintln!(
            "warning: ephemeral issuer key generated (pubkey {}); pass --seed-hex for a stable issuer",
            id.public_key()
        );
        id
    };
    let chain_tip = match manitou::sha256_file(&path) {
        Ok(h) => h,
        Err(e) => {
            eprintln!("✗ sha256: {e}");
            return ExitCode::from(1);
        }
    };
    let actual = |e: &Value| json!({"dir": e["base"]});
    let alternate = |e: &Value| json!({"dir": e["cf"]});
    let report = match eidolon_replay::replay_diff(
        &issuer,
        "anastasis-fork-replay",
        &chain_tip,
        "hp3d-contact(6,15)x4",
        "hp3d-stock",
        &entries,
        &actual,
        &alternate,
    ) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("✗ replay_diff: {e}");
            return ExitCode::from(1);
        }
    };
    if let Err(e) = eidolon_replay::verify_replay(&report, &entries, &actual, &alternate) {
        eprintln!("✗ verify_replay failed: {e}");
        return ExitCode::from(1);
    }
    let divs = report.divergences.len();
    let out_text = serde_json::to_string_pretty(&report).unwrap();
    if let Some(out) = flag_val(args, "--out").or_else(|| flag_val(args, "-o")) {
        if let Err(e) = std::fs::write(&out, &out_text) {
            eprintln!("✗ write {out}: {e}");
            return ExitCode::from(1);
        }
        println!("fork-sign: {divs}/{} bonds diverged -> {out} (signature verified)", report.span);
    } else {
        println!("fork-sign: {divs}/{} bonds diverged (signature verified)", report.span);
        println!("{out_text}");
    }
    ExitCode::SUCCESS
}

fn cmd_bundle(args: &[String]) -> ExitCode {
    let (Some(src), Some(workdir)) = (
        args.get(0).map(PathBuf::from),
        args.get(1).map(PathBuf::from),
    ) else {
        eprintln!("usage: bundle <output.txt> <workdir> [--subject NAME --version V]");
        return ExitCode::from(2);
    };
    let text = match std::fs::read_to_string(&src) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("✗ read {src:?}: {e}");
            return ExitCode::from(2);
        }
    };
    let mut ring = match flight_tape::Ring::open(&workdir, flight_tape::RingConfig::default()) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("✗ ring open: {e}");
            return ExitCode::from(1);
        }
    };
    let mut n = 0usize;
    for line in text.lines() {
        if line.trim().is_empty() {
            continue;
        }
        if let Err(e) = ring.record("fork_line", "anastasis", json!({"line": line})) {
            eprintln!("✗ record: {e}");
            return ExitCode::from(1);
        }
        n += 1;
    }
    let subject = flag_val(args, "--subject").unwrap_or_else(|| "anastasis-fork-replay".into());
    let version = flag_val(args, "--version").unwrap_or_else(|| "0.18.0".into());
    let trigger = flight_tape::FreezeTrigger {
        kind: "manual".into(),
        detail: format!("bundle of {src:?} ({n} lines)"),
        ts: now_secs(),
    };
    match flight_tape::freeze::freeze(&ring, trigger, &subject, &version, &[], vec![]) {
        Ok(b) => {
            println!("bundle frozen: {} frames -> {}", b.frames, b.dir.display());
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("✗ freeze: {e}");
            ExitCode::from(1)
        }
    }
}

fn cmd_verify_bundle(args: &[String]) -> ExitCode {
    let Some(dir) = args.get(0).map(PathBuf::from) else {
        eprintln!("usage: verify-bundle <bundle_dir>");
        return ExitCode::from(2);
    };
    match flight_tape::verify_bundle(&dir) {
        Ok(r) => {
            println!(
                "frames_checked={} chain_ok={} manifest_ok={} signature_ok={}",
                r.frames_checked, r.chain_ok, r.manifest_ok, r.signature_ok
            );
            for p in &r.problems {
                println!("  problem: {p}");
            }
            if r.ok() {
                println!("✓ bundle verified");
                ExitCode::SUCCESS
            } else {
                println!("✗ bundle verification failed");
                ExitCode::from(1)
            }
        }
        Err(e) => {
            eprintln!("✗ verify_bundle: {e}");
            ExitCode::from(1)
        }
    }
}

fn cmd_sign_cert(args: &[String]) -> ExitCode {
    let Some(path) = args.get(0).map(PathBuf::from) else {
        eprintln!("usage: sign-cert <cert.json> [--seed-hex HEX] [-o attestation.json]");
        return ExitCode::from(2);
    };
    let digest = match manitou::sha256_file(&path) {
        Ok(d) => d,
        Err(e) => {
            eprintln!("✗ sha256 {path:?}: {e}");
            return ExitCode::from(2);
        }
    };
    let signer = if let Some(seed_hex) = flag_val(args, "--seed-hex") {
        match seed32(&seed_hex) {
            Ok(seed) => touchstone_identity::Ed25519Signer::from_bytes(seed),
            Err(e) => {
                eprintln!("✗ {e}");
                return ExitCode::from(2);
            }
        }
    } else {
        let s = touchstone_identity::Ed25519Signer::generate();
        eprintln!(
            "warning: ephemeral signer generated; secret_hex={} (store it to re-sign)",
            s.secret_hex()
        );
        s
    };
    let checks = vec![touchstone_core::CheckResult {
        id: "anastasis.certificate".into(),
        organ: touchstone_core::Organ::Audit,
        status: touchstone_core::Status::Pass,
        evidence: json!({"cert_sha256": digest, "file": path.display().to_string()}),
        control: false,
    }];
    let verdict = touchstone_core::verdict_for(&checks);
    let host = std::env::var("HOSTNAME").unwrap_or_else(|_| "macos-arm64".into());
    let mut doc = touchstone_core::Attestation {
        spec: "anastasis-cert/1".into(),
        subject: touchstone_core::Subject {
            name: "anastasis".into(),
            version: "0.18.0".into(),
            host,
        },
        timestamp: chrono::Utc::now().to_rfc3339(),
        checks,
        verdict,
        signature: None,
    };
    signer.sign_attestation(&mut doc);
    match touchstone_identity::verify_attestation(&doc) {
        Ok(true) => println!("✓ attestation signed and verified (pubkey {})", signer.public_hex()),
        Ok(false) => {
            eprintln!("✗ attestation self-verify FAILED");
            return ExitCode::from(1);
        }
        Err(e) => {
            eprintln!("✗ verify_attestation: {e}");
            return ExitCode::from(1);
        }
    }
    let text = serde_json::to_string_pretty(&doc).unwrap();
    if let Some(out) = flag_val(args, "--out").or_else(|| flag_val(args, "-o")) {
        if let Err(e) = std::fs::write(&out, &text) {
            eprintln!("✗ write {out}: {e}");
            return ExitCode::from(1);
        }
        println!("attestation -> {out}");
    } else {
        println!("{text}");
    }
    ExitCode::SUCCESS
}

fn sha256_hex(data: &[u8]) -> String {
    use sha2::Digest;
    hex::encode(sha2::Sha256::digest(data))
}

fn cmd_witness(args: &[String]) -> ExitCode {
    let Some(path) = args.get(0).map(PathBuf::from) else {
        eprintln!("usage: witness <fork_output.txt> [--seed-a HEX --seed-b HEX] [-o outdir]");
        return ExitCode::from(2);
    };
    let text = match std::fs::read_to_string(&path) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("✗ read {path:?}: {e}");
            return ExitCode::from(2);
        }
    };
    let (mut fork_pos_s, mut base_pos_s) = (None::<String>, None::<String>);
    for line in text.lines() {
        let mut it = line.split_whitespace();
        match it.next() {
            Some("FORK") => {
                let _seq = it.next();
                fork_pos_s = it.next().map(|s| s.to_string());
            }
            Some("BASELINE") => {
                base_pos_s = it.next().map(|s| s.to_string());
            }
            _ => {}
        }
    }
    let (Some(fork_pos_s), Some(_base_pos_s)) = (fork_pos_s, base_pos_s) else {
        eprintln!("✗ fork output missing FORK/BASELINE lines");
        return ExitCode::from(2);
    };
    let seed_of = |flag: &str, label: &str| -> Result<[u8; 32], String> {
        if let Some(h) = flag_val(args, flag) {
            seed32(&h)
        } else {
            use sha2::Digest;
            let mut hasher = sha2::Sha256::new();
            hasher.update(label.as_bytes());
            Ok(hasher.finalize().into())
        }
    };
    let (seed_a, seed_b) = match (seed_of("--seed-a", "anastasis-witness-A"), seed_of("--seed-b", "anastasis-witness-B")) {
        (Ok(a), Ok(b)) => (a, b),
        (Err(e), _) | (_, Err(e)) => {
            eprintln!("✗ {e}");
            return ExitCode::from(2);
        }
    };
    let alice = kola_witness::Identity::from_bytes(&seed_a);
    let bob = kola_witness::Identity::from_bytes(&seed_b);

    // A's chain: the fork-replay tape (seq 50000 = fork point, 100000 = baseline tip)
    let tip = match manitou::sha256_file(&path) {
        Ok(h) => h,
        Err(e) => {
            eprintln!("✗ sha256: {e}");
            return ExitCode::from(1);
        }
    };
    let fork_hash = sha256_hex(fork_pos_s.as_bytes());
    let mut history: std::collections::BTreeMap<u64, String> = std::collections::BTreeMap::new();
    history.insert(50000, fork_hash);
    history.insert(100000, tip.clone());
    let head_a = kola_witness::ChainHead::new("anastasis-fork-replay", 100000, &tip);
    let head_b = kola_witness::ChainHead::new(
        "auditor-genesis",
        1,
        &sha256_hex(b"auditor-genesis"),
    );

    let mut ja = kola_witness::WitnessJournal::new(alice.public_key());
    let mut jb = kola_witness::WitnessJournal::new(bob.public_key());
    if let Err(e) = kola_witness::exchange(&alice, &mut ja, &bob, &mut jb, &head_a, &head_b) {
        eprintln!("✗ exchange: {e}");
        return ExitCode::from(1);
    }
    // Bob (auditor) attested Alice's chain head: audit it against history.
    let report = kola_witness::audit_against_history(&jb, &alice.public_key(), "anastasis-fork-replay", &history);
    println!(
        "audit: checked={} confirmed={} contradicted={}",
        report.checked,
        report.confirmed,
        report.contradicted.len()
    );
    let mut ok = report.checked >= 1 && report.confirmed == report.checked && report.contradicted.is_empty();

    // Tamper self-test: flip one hex char in a copy of Bob's journal and
    // confirm the audit now contradicts it (the witness chain catches it).
    let tampered_text = kola_witness::journal_to_json(&jb).unwrap_or_default();
    if let Ok(mut jb2) = kola_witness::journal_from_json(&tampered_text) {
        if let Some(ev) = jb2.events.iter_mut().find(|e| e.direction == "issued") {
            let h = &mut ev.attestation.head.tip_hash;
            let first = h.chars().next().unwrap_or('0');
            let flipped = if first == '0' { '1' } else { '0' };
            *h = format!("{flipped}{}", &h[1..]);
        }
        let bad = kola_witness::audit_against_history(&jb2, &alice.public_key(), "anastasis-fork-replay", &history);
        println!(
            "tamper-test: contradicted={} (expected >=1)",
            bad.contradicted.len()
        );
        ok = ok && !bad.contradicted.is_empty();
    }

    if let Some(outdir) = flag_val(args, "--out").or_else(|| flag_val(args, "-o")) {
        let dir = PathBuf::from(&outdir);
        if let Err(e) = std::fs::create_dir_all(&dir) {
            eprintln!("✗ create {outdir}: {e}");
            return ExitCode::from(1);
        }
        for (name, j) in [("witness_a.json", &ja), ("witness_b.json", &jb)] {
            match kola_witness::journal_to_json(j) {
                Ok(s) => {
                    if let Err(e) = std::fs::write(dir.join(name), &s) {
                        eprintln!("✗ write {name}: {e}");
                        return ExitCode::from(1);
                    }
                }
                Err(e) => {
                    eprintln!("✗ journal_to_json: {e}");
                    return ExitCode::from(1);
                }
            }
        }
        println!("journals -> {outdir}/witness_{{a,b}}.json");
    }
    if ok {
        println!("✓ mutual witness exchange verified (incl. tamper detection)");
        ExitCode::SUCCESS
    } else {
        println!("✗ witness verification failed");
        ExitCode::from(1)
    }
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().collect();
    let Some(cmd) = args.get(1) else {
        eprintln!("usage: anastasis-tape-tools <manifest|verify-manifest|fork-sign|bundle|verify-bundle|sign-cert|witness> ...");
        return ExitCode::from(2);
    };
    let rest: Vec<String> = args.iter().skip(2).cloned().collect();
    match cmd.as_str() {
        "manifest" => cmd_manifest(&rest),
        "verify-manifest" => cmd_verify_manifest(&rest),
        "fork-sign" => cmd_fork_sign(&rest),
        "bundle" => cmd_bundle(&rest),
        "verify-bundle" => cmd_verify_bundle(&rest),
        "sign-cert" => cmd_sign_cert(&rest),
        "witness" => cmd_witness(&rest),
        other => {
            eprintln!("unknown subcommand: {other}");
            ExitCode::from(2)
        }
    }
}
