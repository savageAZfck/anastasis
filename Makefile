# ANASTASIS — run a molecule backward, and prove every bit of energy.

COYOTE  ?= coyote-apple
MODEL   ?= src/hp2d.cy
MODEL3D ?= src/hp3d.cy
MODEL4  ?= src/nbody.cy

.PHONY: all prove prove3d prove4 run run3d run4 emit emit3d emit4 \
        therm therm3d therm4 cert cert3d cert4 verify verify3d verify4 \
        render clean

all: prove prove3d prove4

prove:
	COYOTE=$(COYOTE) ./tests/prove.sh

prove3d:
	COYOTE=$(COYOTE) ./tests/prove3d.sh

prove4:
	COYOTE=$(COYOTE) ./tests/prove4.sh

run:
	$(COYOTE) run $(MODEL) --cpu > run.txt

run3d:
	$(COYOTE) run $(MODEL3D) --cpu > run3d.txt

run4:
	$(COYOTE) run $(MODEL4) --cpu > run4.txt

emit:
	$(COYOTE) rev_emit $(MODEL) -o netlists/hp2d.net.json

emit3d:
	$(COYOTE) rev_emit $(MODEL3D) -o netlists/hp3d.net.json

emit4:
	$(COYOTE) rev_emit $(MODEL4) -o /tmp/nbody.net.json

therm:
	$(COYOTE) therm $(MODEL)

therm3d:
	$(COYOTE) therm $(MODEL3D)

therm4:
	$(COYOTE) therm $(MODEL4)

cert:
	$(COYOTE) certify $(MODEL) -o certs/hp2d.cert.json

cert3d:
	$(COYOTE) certify $(MODEL3D) -o certs/hp3d.cert.json

cert4:
	$(COYOTE) certify $(MODEL4) -o certs/nbody.cert.json

verify:
	$(COYOTE) certify --check certs/hp2d.cert.json

verify3d:
	$(COYOTE) certify --check certs/hp3d.cert.json

verify4:
	$(COYOTE) certify --check certs/nbody.cert.json

# Regenerate every committed figure from the models, in Coyote.
render:
	$(COYOTE) run $(MODEL) --cpu > run.txt
	$(COYOTE) run $(MODEL3D) --cpu > run3d.txt
	$(COYOTE) run $(MODEL4) --cpu > run4.txt
	$(COYOTE) run tools/render.cy --cpu

clean:
	rm -rf coyote_out run.txt run3d.txt run4.txt
