// tools/tape_tensor_rev.cy — Phase 17: host-stratum tape for the i64
// tensor rev kernel (src/offlattice_tensor_rev.cy).
//
//   coyote-apple run src/offlattice_tensor_rev.cy --cpu > run15.txt
//   coyote-apple run tools/tape_tensor_rev.cy --cpu
//   ./bin/anastasis seal-host tensor_rev   (does both steps)
//   ./bin/anastasis verify tapes/offlattice_tensor_rev.tape
//
// Pure Coyote. The tape binds the program, its certificate, the run
// parameters, and one SHA-256 over the marker-delimited trajectory
// section (final state + recovery), so the generic host-tape verifier
// replays it with no tensor-specific code paths. Nothing in the tape
// is a timing, so regenerating it from the same inputs is
// byte-identical.

cap fs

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

host fn quoted(s: str) -> str {
    return "\"" + s + "\"";
}

// commit only the model's own trajectory, between its explicit markers,
// so engine chatter cannot enter the digest.
host fn canonical(text: str) -> str {
    let lines = split(text, "\n");
    var buf = "";
    var on = 0;
    var i = 0;
    while i < len(lines) {
        let ln = lines[i];
        if ln == "anastasis_begin" { on = 1; }
        if on == 1 { buf = buf + ln + "\n"; }
        if ln == "anastasis_end" { on = 0; }
        i += 1;
    }
    return buf;
}

host fn main() -> i64 {
    let program = "src/offlattice_tensor_rev.cy";
    let cert = "certs/offlattice_tensor_rev.cert.json";
    let run = read_file("run15.txt");
    let digest = sha256(canonical(run));
    let recovered = num_after(run, "recovered");
    var rec = "false";
    if recovered == 1 { rec = "true"; }

    var t = "{\n";
    t = t + "  \"format\": \"anastasis-tape/1\",\n";
    t = t + "  \"program\": " + quoted(program) + ",\n";
    t = t + "  \"program_sha256\": " + quoted(sha256(read_file(program))) + ",\n";
    t = t + "  \"certificate\": " + quoted(cert) + ",\n";
    t = t + "  \"certificate_sha256\": " + quoted(sha256(read_file(cert))) + ",\n";
    t = t + "  \"run\": {\n";
    t = t + "    \"mode\": \"host\",\n";
    t = t + "    \"function\": \"main\",\n";
    t = t + "    \"residues\": " + str(num_after(run, "residues")) + ",\n";
    t = t + "    \"steps\": " + str(num_after(run, "steps")) + ",\n";
    t = t + "    \"force_terms\": " + str(num_after(run, "force_terms")) + ",\n";
    t = t + "    \"recovered\": " + rec + "\n";
    t = t + "  },\n";
    t = t + "  \"digest\": {\n";
    t = t + "    \"algorithm\": \"sha256\",\n";
    t = t + "    \"scope\": \"model stdout: i64 tensor rev trajectory and bit-exact rewind\",\n";
    t = t + "    \"value\": " + quoted(digest) + "\n";
    t = t + "  }\n";
    t = t + "}\n";

    write_file("tapes/offlattice_tensor_rev.tape", t);
    print("wrote tapes/offlattice_tensor_rev.tape");
    return 0;
}
