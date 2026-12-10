// tools/t.cy — write the ANASTASIS t for the tensor rung.
//
//   coyote-apple revscale src/cipher.cy --lanes 1000000 --steps 10000 \
//       --threads 8 --stream > run7.txt
//   coyote-apple run tools/t.cy --cpu
//
// Pure Coyote. The t binds four independent artifacts by hash: the
// program, its certificate, the emitted schedule's run parameters, and
// the streaming digest of the whole forward trajectory. Nothing in the
// t is a timing, so regenerating it from the same inputs is
// byte-identical.

cap fs

host fn line_with(text: str, key: str) -> str {
    let lines = split(text, "\n");
    var i = 0;
    while i < len(lines) {
        if contains(lines[i], key) {
            return lines[i];
        }
        i += 1;
    }
    return "";
}

host fn last_token(s: str) -> str {
    let p = split(s, " ");
    var i = len(p) - 1;
    while i >= 0 {
        if len(p[i]) > 0 {
            return p[i];
        }
        i -= 1;
    }
    return "";
}

// the integer value of the token immediately after `key`.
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

// `revscale — <file>  [<fn>]` -> `<fn>`
host fn fn_name(text: str) -> str {
    let top = line_with(text, "revscale —");
    let a = split(top, "[");
    if len(a) < 2 {
        return "?";
    }
    let b = split(a[1], "]");
    return b[0];
}

host fn quoted(s: str) -> str {
    return "\"" + s + "\"";
}

host fn main() -> i64 {
    let program = "src/cipher.cy";
    let cert = "certs/cipher.cert.json";
    let run = read_file("run7.txt");
    let digest = last_token(line_with(run, "streaming sha256"));
    let recovered = contains(line_with(run, "recovered"), "1/1");
    var rec = "false";
    if recovered {
        rec = "true";
    }

    var t = "{\n";
    t = t + "  \"format\": \"anastasis-tape/1\",\n";
    t = t + "  \"program\": " + quoted(program) + ",\n";
    t = t + "  \"program_sha256\": " + quoted(sha256(read_file(program))) + ",\n";
    t = t + "  \"certificate\": " + quoted(cert) + ",\n";
    t = t + "  \"certificate_sha256\": " + quoted(sha256(read_file(cert))) + ",\n";
    t = t + "  \"run\": {\n";
    t = t + "    \"mode\": \"revscale\",\n";
    t = t + "    \"function\": " + quoted(fn_name(run)) + ",\n";
    t = t + "    \"lanes\": " + str(num_after(run, "lanes")) + ",\n";
    t = t + "    \"steps\": " + str(num_after(run, "steps")) + ",\n";
    t = t + "    \"state_bytes\": " + str(num_after(run, "state")) + ",\n";
    t = t + "    \"naive_tape_bytes\": " + str(num_after(run, "tape")) + ",\n";
    t = t + "    \"recovered\": " + rec + "\n";
    t = t + "  },\n";
    t = t + "  \"digest\": {\n";
    t = t + "    \"algorithm\": \"sha256\",\n";
    t = t + "    \"scope\": \"forward trajectory\",\n";
    t = t + "    \"value\": " + quoted(digest) + "\n";
    t = t + "  }\n";
    t = t + "}\n";

    write_file("tapes/cipher.tape", t);
    print("wrote tapes/cipher.tape");
    return 0;
}
