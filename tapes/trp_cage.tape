{
  "format": "anastasis-tape/1",
  "program": "src/trp_cage.cy",
  "program_sha256": "48d389e6abcaa77b9557d7331d081ad2ed5371ff2a0074659c300138ffe00d4a",
  "certificate": "certs/trp_cage.cert.json",
  "certificate_sha256": "542b7e20c6d6242ceb59781fdb9b9a24a68858d700e8000c12baad9f73086648",
  "run": {
    "mode": "host",
    "function": "main",
    "residues": 20,
    "steps": 100000,
    "recovered": true
  },
  "digest": {
    "algorithm": "sha256",
    "scope": "model stdout: forward fold and bit-exact rewind",
    "value": "25e5250e8ad77bca5a996aa90a50d831be79856be0bf3eb2bdebf5ac22dfe6f4"
  }
}
