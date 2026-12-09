# ANASTASIS — run a molecule backward, and prove every bit of energy.

COYOTE  ?= coyote-apple
MODEL   ?= src/hp2d.cy
MODEL3D ?= src/hp3d.cy

.PHONY: all prove prove3d run run3d emit emit3d therm therm3d \
        cert cert3d verify verify3d render render3d clean

all: prove prove3d

prove:
	COYOTE=$(COYOTE) ./tests/prove.sh

prove3d:
	COYOTE=$(COYOTE) ./tests/prove3d.sh

run:
	$(COYOTE) run $(MODEL) --cpu | tee run.txt

run3d:
	$(COYOTE) run $(MODEL3D) --cpu | tee run3d.txt

emit:
	$(COYOTE) rev_emit $(MODEL) -o netlists/hp2d.net.json

emit3d:
	$(COYOTE) rev_emit $(MODEL3D) -o netlists/hp3d.net.json

therm:
	$(COYOTE) therm $(MODEL)

therm3d:
	$(COYOTE) therm $(MODEL3D)

cert:
	$(COYOTE) certify $(MODEL) -o certs/hp2d.cert.json

cert3d:
	$(COYOTE) certify $(MODEL3D) -o certs/hp3d.cert.json

verify:
	$(COYOTE) certify --check certs/hp2d.cert.json

verify3d:
	$(COYOTE) certify --check certs/hp3d.cert.json

render:
	python3 tools/render.py --in run.txt --which best --out docs/fold.svg
	python3 tools/render.py --in run.txt --which best --ascii

render3d:
	python3 tools/render.py --in run3d.txt --model $(MODEL3D) \
		--which best --out docs/fold3d.svg
	python3 tools/render.py --in run3d.txt --model $(MODEL3D) \
		--which best --ascii

clean:
	rm -rf coyote_out run.txt run3d.txt
