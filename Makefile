# ANASTASIS — run a molecule backward, and prove every bit of energy.

COYOTE  ?= coyote-apple
MODEL   ?= src/hp2d.cy
MODEL3D ?= src/hp3d.cy
MODEL4  ?= src/nbody.cy
MODEL5  ?= src/chain.cy
MODEL6  ?= src/cipher.cy
MODEL9  ?= src/trp_cage.cy
TRP_FASTA ?= examples/trp_cage_1l2y.fasta

# Phase 7 headline scale: 10^6 lanes × 10^4 steps, eight lanes-split threads.
# (The acceptance run — 10^6 × 10^5 — is `make scale-full`.)
SCALE_LANES ?= 1000000
SCALE_STEPS ?= 10000
SCALE_THREADS ?= 8

.PHONY: all prove prove3d prove4 prove5 prove6 prove7 prove8 prove9 \
        run run3d run4 run5 run6 run7 scale scale-full \
        tape verify-tape demo doctor \
        emit emit3d emit4 emit5 emit6 therm therm3d therm4 therm5 therm6 \
        cert cert3d cert4 cert5 cert6 verify verify3d verify4 verify5 verify6 \
        gen render import export seal-host verify-protein \
        gen9 run9 emit9 therm9 cert9 verify9 \
        clean

all: prove prove3d prove4 prove5 prove6 prove7 prove8 prove9

prove:
	COYOTE=$(COYOTE) ./tests/prove.sh

prove3d:
	COYOTE=$(COYOTE) ./tests/prove3d.sh

prove4:
	COYOTE=$(COYOTE) ./tests/prove4.sh

prove5:
	COYOTE=$(COYOTE) ./tests/prove5.sh

prove6:
	COYOTE=$(COYOTE) ./tests/prove6.sh

prove7:
	COYOTE=$(COYOTE) ./tests/prove7.sh

prove8:
	COYOTE=$(COYOTE) ./tests/prove8.sh

# Phase 9 — real protein ingestion, PDB export, host tape.
prove9:
	COYOTE=$(COYOTE) ./tests/prove9.sh

import:
	./bin/anastasis import $(TRP_FASTA) --out $(MODEL9) \
		--steps $(or $(STEPS9),100000) --seed 123456789

export:
	./bin/anastasis export --pdb docs/trp_cage_folded.pdb

seal-host:
	./bin/anastasis seal-host

verify-protein:
	./bin/anastasis verify tapes/trp_cage.tape

run:
	$(COYOTE) run $(MODEL) --cpu > run.txt

run3d:
	$(COYOTE) run $(MODEL3D) --cpu > run3d.txt

run4:
	$(COYOTE) run $(MODEL4) --cpu > run4.txt

run5:
	$(COYOTE) run $(MODEL5) --cpu > run5.txt

# The tensor rung prints the measured CNOT schedule; the renderer reads it.
run6:
	$(COYOTE) rev_emit $(MODEL6) --tensor -o netlists/cipher.net.json > run6.txt

# The scale rung prints live-state vs naive-tape bytes; the renderer reads it.
run7:
	$(COYOTE) revscale $(MODEL6) --lanes $(SCALE_LANES) --steps $(SCALE_STEPS) \
		--threads $(SCALE_THREADS) > run7.txt

# Phase 7 acceptance: 10^6 lanes × 10^5 steps, inverse within 2× forward.
scale:
	$(COYOTE) revscale $(MODEL6) --lanes $(SCALE_LANES) --steps $(SCALE_STEPS) \
		--threads $(SCALE_THREADS) --stream --baseline

scale-full:
	$(COYOTE) revscale $(MODEL6) --lanes 1000000 --steps 100000 --threads 8 --baseline

emit:
	$(COYOTE) rev_emit $(MODEL) -o netlists/hp2d.net.json

emit3d:
	$(COYOTE) rev_emit $(MODEL3D) -o netlists/hp3d.net.json

emit4:
	$(COYOTE) rev_emit $(MODEL4) -o /tmp/nbody.net.json

emit5:
	$(COYOTE) rev_emit $(MODEL5) -o /tmp/chain.net.json

emit6:
	$(COYOTE) rev_emit $(MODEL6) --tensor -o netlists/cipher.net.json

therm:
	$(COYOTE) therm $(MODEL)

therm3d:
	$(COYOTE) therm $(MODEL3D)

therm4:
	$(COYOTE) therm $(MODEL4)

therm5:
	$(COYOTE) therm $(MODEL5)

therm6:
	$(COYOTE) therm $(MODEL6)

cert:
	$(COYOTE) certify $(MODEL) -o certs/hp2d.cert.json

cert3d:
	$(COYOTE) certify $(MODEL3D) -o certs/hp3d.cert.json

cert4:
	$(COYOTE) certify $(MODEL4) -o certs/nbody.cert.json

cert5:
	$(COYOTE) certify $(MODEL5) -o certs/chain.cert.json

cert6:
	$(COYOTE) certify $(MODEL6) -o certs/cipher.cert.json

verify:
	$(COYOTE) certify --check certs/hp2d.cert.json

verify3d:
	$(COYOTE) certify --check certs/hp3d.cert.json

verify4:
	$(COYOTE) certify --check certs/nbody.cert.json

verify5:
	$(COYOTE) certify --check certs/chain.cert.json

verify6:
	$(COYOTE) certify --check certs/cipher.cert.json

# Phase 9 — the protein model (Trp-cage, emitted from the FASTA).
run9:
	$(COYOTE) run $(MODEL9) --cpu > run9.txt

emit9:
	$(COYOTE) rev_emit $(MODEL9) -o /tmp/trp_cage.net.json

therm9:
	$(COYOTE) therm $(MODEL9)

cert9:
	$(COYOTE) certify $(MODEL9) -o certs/trp_cage.cert.json

verify9:
	$(COYOTE) certify --check certs/trp_cage.cert.json

# Regenerate the model source with the Coyote generator.
gen:
	$(COYOTE) run tools/gen_chain.cy --cpu

# Regenerate every committed figure from the models, in Coyote.
render:
	$(COYOTE) run $(MODEL) --cpu > run.txt
	$(COYOTE) run $(MODEL3D) --cpu > run3d.txt
	$(COYOTE) run $(MODEL4) --cpu > run4.txt
	$(COYOTE) run $(MODEL5) --cpu > run5.txt
	$(COYOTE) rev_emit $(MODEL6) --tensor -o netlists/cipher.net.json > run6.txt
	$(COYOTE) revscale $(MODEL6) --lanes $(SCALE_LANES) --steps $(SCALE_STEPS) \
		--threads $(SCALE_THREADS) > run7.txt
	$(COYOTE) run tools/render.cy --cpu

# Phase 8 — product surface. The CLI is a deterministic driver over the engine.
tape:
	./bin/anastasis tape

verify-tape:
	./bin/anastasis verify tapes/cipher.tape

demo:
	./bin/anastasis demo

doctor:
	./bin/anastasis doctor

clean:
	rm -rf coyote_out run.txt run3d.txt run4.txt run5.txt run6.txt run7.txt
