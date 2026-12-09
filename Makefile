# ANASTASIS — run a molecule backward, and prove every bit of energy.

COYOTE  ?= coyote-apple
MODEL   ?= src/hp2d.cy
MODEL3D ?= src/hp3d.cy
MODEL4  ?= src/nbody.cy
MODEL5  ?= src/chain.cy

.PHONY: all prove prove3d prove4 prove5 run run3d run4 run5 \
        emit emit3d emit4 emit5 therm therm3d therm4 therm5 \
        cert cert3d cert4 cert5 verify verify3d verify4 verify5 \
        gen render clean

all: prove prove3d prove4 prove5

prove:
	COYOTE=$(COYOTE) ./tests/prove.sh

prove3d:
	COYOTE=$(COYOTE) ./tests/prove3d.sh

prove4:
	COYOTE=$(COYOTE) ./tests/prove4.sh

prove5:
	COYOTE=$(COYOTE) ./tests/prove5.sh

run:
	$(COYOTE) run $(MODEL) --cpu > run.txt

run3d:
	$(COYOTE) run $(MODEL3D) --cpu > run3d.txt

run4:
	$(COYOTE) run $(MODEL4) --cpu > run4.txt

run5:
	$(COYOTE) run $(MODEL5) --cpu > run5.txt

emit:
	$(COYOTE) rev_emit $(MODEL) -o netlists/hp2d.net.json

emit3d:
	$(COYOTE) rev_emit $(MODEL3D) -o netlists/hp3d.net.json

emit4:
	$(COYOTE) rev_emit $(MODEL4) -o /tmp/nbody.net.json

emit5:
	$(COYOTE) rev_emit $(MODEL5) -o /tmp/chain.net.json

therm:
	$(COYOTE) therm $(MODEL)

therm3d:
	$(COYOTE) therm $(MODEL3D)

therm4:
	$(COYOTE) therm $(MODEL4)

therm5:
	$(COYOTE) therm $(MODEL5)

cert:
	$(COYOTE) certify $(MODEL) -o certs/hp2d.cert.json

cert3d:
	$(COYOTE) certify $(MODEL3D) -o certs/hp3d.cert.json

cert4:
	$(COYOTE) certify $(MODEL4) -o certs/nbody.cert.json

cert5:
	$(COYOTE) certify $(MODEL5) -o certs/chain.cert.json

verify:
	$(COYOTE) certify --check certs/hp2d.cert.json

verify3d:
	$(COYOTE) certify --check certs/hp3d.cert.json

verify4:
	$(COYOTE) certify --check certs/nbody.cert.json

verify5:
	$(COYOTE) certify --check certs/chain.cert.json

# Regenerate the model source with the Coyote generator.
gen:
	$(COYOTE) run tools/gen_chain.cy --cpu

# Regenerate every committed figure from the models, in Coyote.
render:
	$(COYOTE) run $(MODEL) --cpu > run.txt
	$(COYOTE) run $(MODEL3D) --cpu > run3d.txt
	$(COYOTE) run $(MODEL4) --cpu > run4.txt
	$(COYOTE) run $(MODEL5) --cpu > run5.txt
	$(COYOTE) run tools/render.cy --cpu

clean:
	rm -rf coyote_out run.txt run3d.txt run4.txt run5.txt
