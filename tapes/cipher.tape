{
  "format": "anastasis-tape/1",
  "program": "src/cipher.cy",
  "program_sha256": "19ea7c9f7a4bf22db83f11cf946b44a5b9236967424a9fca1072725ebe48f67f",
  "certificate": "certs/cipher.cert.json",
  "certificate_sha256": "5bdf854cf0569091edd6528304eedc4595ff50390290bf0749a917185d89f73a",
  "run": {
    "mode": "revscale",
    "function": "coupling",
    "lanes": 1000000,
    "steps": 10000,
    "state_bytes": 4000000,
    "naive_tape_bytes": 40000000000,
    "recovered": true
  },
  "digest": {
    "algorithm": "sha256",
    "scope": "forward trajectory",
    "value": "e899590cd8682dc99c8ee6721a7b43b539f7e26e3d5e40825569056968db2f46"
  }
}
