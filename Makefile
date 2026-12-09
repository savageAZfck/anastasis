# ANASTASIS — run a molecule backward, and prove every bit of energy.

COYOTE ?= coyote-apple
MODEL  ?= src/hp2d.cy

.PHONY: all prove run unfold emit therm cert verify render clean

all: prove

prove:
	COYOTE=$(COYOTE) ./tests/prove.sh

run:
	$(COYOTE) run $(MODEL) --cpu | tee run.txt

emit:
	$(COYOTE) rev_emit $(MODEL) -o netlists/hp2d.net.json

therm:
	$(COYOTE) therm $(MODEL)

cert:
	$(COYOTE) certify $(MODEL) -o certs/hp2d.cert.json

verify:
	$(COYOTE) certify --check certs/hp2d.cert.json

render:
	python3 tools/render.py --in run.txt --which best --out docs/fold.svg
	python3 tools/render.py --in run.txt --which best --ascii

clean:
	rm -rf coyote_out run.txt
