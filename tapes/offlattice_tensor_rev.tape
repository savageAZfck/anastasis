{
  "format": "anastasis-tape/1",
  "program": "src/offlattice_tensor_rev.cy",
  "program_sha256": "f64f4f6c9b1caeaf0f1b9404020aa5e645c96e2d704cdce5d4b443ca82464ba6",
  "certificate": "certs/offlattice_tensor_rev.cert.json",
  "certificate_sha256": "c05415d6eaca9e93a09865c7aeaac5bf94d0d1f1c23406e0c05160273c54ee94",
  "run": {
    "mode": "host",
    "function": "main",
    "residues": 20,
    "steps": 16,
    "force_terms": 87,
    "recovered": true
  },
  "digest": {
    "algorithm": "sha256",
    "scope": "model stdout: i64 tensor rev trajectory and bit-exact rewind",
    "value": "1801320b7f99d0bac52562cce357b020efde344149677815758c92bbe7165dd8"
  }
}
