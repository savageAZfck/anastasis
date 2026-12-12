{
  "format": "anastasis-tape/1",
  "program": "src/offlattice.cy",
  "program_sha256": "929d1b322ec64c49ae66fa9401aa74c5dad0d40735192f96ed7d903d8e3e5ea8",
  "certificate": "certs/offlattice.cert.json",
  "certificate_sha256": "89ef40b2723ea451bcaff5844c91465678b38ec60485fa456238619534a2c48f",
  "run": {
    "mode": "host",
    "function": "main",
    "residues": 20,
    "steps": 2000,
    "contacts": 33,
    "recovered": true
  },
  "digest": {
    "algorithm": "sha256",
    "scope": "model stdout: forward off-lattice simulation and bit-exact rewind",
    "value": "181f51d2f4c7bc101871d46ef12504f690aea426f9751ebddf73b9d8d05986bb"
  }
}
