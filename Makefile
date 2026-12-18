# ANASTASIS — run a molecule backward, and prove every bit of energy.

COYOTE  ?= coyote-apple
MODEL   ?= src/hp2d.cy
MODEL3D ?= src/hp3d.cy
MODEL3DA ?= src/hp3d_anneal.cy
MODELFF ?= src/ff_train.cy
MODEL4  ?= src/nbody.cy
MODEL5  ?= src/chain.cy
MODEL6  ?= src/cipher.cy
MODEL9  ?= src/trp_cage.cy
MODEL10 ?= src/offlattice.cy
MODEL11 ?= src/offlattice_tensor.cy
MODEL13 ?= src/offlattice_tensor12.cy
MODEL14 ?= src/offlattice_tensor.cy
MODEL15 ?= src/offlattice_tensor_rev.cy
MODEL16 ?= src/offlattice_tensor_rev12.cy
MODEL18 ?= src/offlattice_tensor_step.cy
TRP_FASTA ?= examples/trp_cage_1l2y.fasta
PDB10 ?= examples/pdb/1L2Y.pdb

# Phase 7 headline scale: 10^6 lanes × 10^4 steps, eight lanes-split threads.
# (The acceptance run — 10^6 × 10^5 — is `make scale-full`.)
SCALE_LANES ?= 1000000
SCALE_STEPS ?= 10000
SCALE_THREADS ?= 8

.PHONY: all prove prove3d prove3d_anneal prove_ff prove_fork prove_blind prove_prod prove_prereg prove_docking prove_scale_mesh prove_ane_revtrain prove_mhd prove_verilog prove4 prove5 prove6 prove7 prove8 prove9 prove10 prove11 prove12 prove13 prove14 prove15 prove16 prove17 prove18 \
        run run3d run3d_anneal run4 run5 run6 run7 scale scale-full \
        tape verify-tape demo doctor \
        emit emit3d emit3d_anneal emit4 emit5 emit6 therm therm3d therm3d_anneal therm4 therm5 therm6 \
        cert cert3d cert3d_anneal cert_ff cert_fork cert_blind cert4 cert5 cert6 verify verify3d verify3d_anneal verify4 verify5 verify6 \
        gen render import export seal-host verify-protein \
        gen9 run9 emit9 therm9 cert9 verify9 \
        gen10 run10 emit10 therm10 cert10 verify10 import10 export10 seal10 \
        gen11 run11 emit11 therm11 cert11 verify11 \
        gen12 run12 build12 \
        gen13 run13 emit13 therm13 cert13 verify13 \
        enc14 \
        gen15 run15 emit15 therm15 cert15 verify15 \
        gen16 run16 emit16 therm16 cert16 verify16 \
        gen18 run18 emit18 therm18 cert18 verify18 \
        verify-offlattice \
        clean

all: prove prove3d prove3d_anneal prove_ff prove_fork prove_blind prove_prod prove_prereg prove_docking prove_scale_mesh prove_ane_revtrain prove_mhd prove_verilog prove4 prove5 prove6 prove7 prove8 prove9 prove10 prove11 prove12 prove13 prove14 prove15 prove16 prove17 prove18

prove:
	COYOTE=$(COYOTE) ./tests/prove.sh

prove3d:
	COYOTE=$(COYOTE) ./tests/prove3d.sh

prove3d_anneal:
	COYOTE=$(COYOTE) ./tests/prove3d_anneal.sh

prove_ff:
	COYOTE=$(COYOTE) ./tests/prove_ff.sh

prove_fork:
	COYOTE=$(COYOTE) ./tests/prove_fork.sh

prove_blind:
	COYOTE=$(COYOTE) ./tests/prove_blind.sh

prove_prod:
	COYOTE=$(COYOTE) ./tests/prove_prod.sh

prove_prereg:
	COYOTE=$(COYOTE) ./tests/prove_prereg.sh

prove_docking:
	COYOTE=$(COYOTE) ./tests/prove_docking.sh

prove_scale_mesh:
	COYOTE=$(COYOTE) ./tests/prove_scale_mesh.sh

prove_ane_revtrain:
	COYOTE=$(COYOTE) ./tests/prove_ane_revtrain.sh

prove_mhd:
	COYOTE=$(COYOTE) ./tests/prove_mhd.sh

prove_verilog:
	COYOTE=$(COYOTE) ./tests/prove_verilog.sh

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

# Phase 10 — off-lattice continuous protein MD in exact Q-format.
prove10:
	COYOTE=$(COYOTE) ./tests/prove10.sh

# Phase 11 — tensor off-lattice MD: safetensors params + tensor kernel.
prove11:
	COYOTE=$(COYOTE) ./tests/prove11.sh

# Phase 12 — the tensor step compiled to a CoreML graph for Apple silicon.
prove12:
	COYOTE=$(COYOTE) ./tests/prove12.sh

# Phase 13 — second structure: the n-generic generator on 12 residues.
prove13:
	COYOTE=$(COYOTE) ./tests/prove13.sh

# Phase 14 — encrypted reversible MD: Yao-garbled gate netlists of the
# exact tensor steps, with inverse recovery in label space.
prove14:
	COYOTE=$(COYOTE) ./tests/prove14.sh

# Phase 15 — first-class i64 tensor rev rung: the tensor kernel itself
# lowers to zero-garbage gates, no scalar fallback.
prove15:
	COYOTE=$(COYOTE) ./tests/prove15.sh

# Phase 16 — the i64 rev kernel on the second structure (12 residues).
prove16:
	COYOTE=$(COYOTE) ./tests/prove16.sh

# Phase 17 — one-command tensor pipeline + tensor_rev tape.
prove17:
	COYOTE=$(COYOTE) ./tests/prove17.sh

# Phase 18 — composed-step i64 tensor rev kernel (one rev fn end to end).
prove18:
	COYOTE=$(COYOTE) ./tests/prove18.sh

import:
	./bin/anastasis import $(TRP_FASTA) --out $(MODEL9) \
		--steps $(or $(STEPS9),100000) --seed 123456789

import10:
	./bin/anastasis import-pdb $(PDB10) --out $(MODEL10) \
		--steps $(or $(STEPS10),2000)

export10:
	./bin/anastasis export-offlattice --pdb docs/offlattice_folded.pdb \
		--input examples/offlattice_1l2y.input --source 1L2Y

seal10:
	./bin/anastasis seal-host offlattice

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

run3d_anneal:
	$(COYOTE) run $(MODEL3DA) --cpu > run3d_anneal.txt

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

emit3d_anneal:
	$(COYOTE) rev_emit $(MODEL3DA) -o netlists/hp3d_anneal.net.json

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

therm3d_anneal:
	$(COYOTE) therm $(MODEL3DA)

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

cert3d_anneal:
	$(COYOTE) certify $(MODEL3DA) -o certs/hp3d_anneal.cert.json

cert_ff:
	$(COYOTE) certify $(MODELFF) -o certs/ff_train.cert.json

cert_fork:
	$(COYOTE) certify src/fork_replay.cy -o certs/fork_replay.cert.json

cert_blind:
	$(COYOTE) certify src/blind_md.cy -o certs/blind_md.cert.json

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

verify3d_anneal:
	$(COYOTE) certify --check certs/hp3d_anneal.cert.json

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

# Phase 10 — the off-lattice continuous model.
gen10:
	./bin/anastasis import-pdb $(PDB10) --out $(MODEL10) --steps $(or $(STEPS10),2000)

run10:
	$(COYOTE) run $(MODEL10) --cpu > run10.txt

emit10:
	$(COYOTE) rev_emit $(MODEL10) -o netlists/offlattice.net.json

therm10:
	$(COYOTE) therm $(MODEL10)

cert10:
	$(COYOTE) certify $(MODEL10) -o certs/offlattice.cert.json

verify10:
	$(COYOTE) certify --check certs/offlattice.cert.json

verify-offlattice:
	./bin/anastasis verify tapes/offlattice.tape

# Phase 11 — tensor form: packed safetensors parameters + tensor kernel
# proven bitwise-identical to the scalar reversible core.
gen11:
	./bin/anastasis gen11

run11:
	$(COYOTE) run $(MODEL11) --cpu > run11.txt

emit11:
	$(COYOTE) rev_emit $(MODEL11) -o netlists/offlattice_tensor.net.json

therm11:
	$(COYOTE) therm $(MODEL11)

cert11:
	$(COYOTE) certify $(MODEL11) -o certs/offlattice_tensor.cert.json

verify11:
	$(COYOTE) certify --check certs/offlattice_tensor.cert.json

# Phase 12 — silicon-compiled graph: build the .mlpackage from the packed
# data, compile it natively, measure the compute plan, execute it.
MIL_SPEC_DIR ?= $(HOME)/mil_spec

gen12:
	./bin/anastasis gen12

build12:
	mkdir -p tools/ane_build
	sed "s|@MIL_SPEC_DIR@|$(MIL_SPEC_DIR)|" tools/ane_build/Cargo.toml.in > tools/ane_build/Cargo.toml
	cd tools/ane_build && PATH="$$HOME/.cargo/bin:$$PATH" cargo build --release --quiet

tape_tools:
	cd tools/tape_tools && PATH="$$HOME/.cargo/bin:$$PATH" cargo build --release --quiet

tape_manifest: tape_tools
	tools/tape_tools/target/release/anastasis-tape-tools manifest models/hwx anastasis-hwx -o manifests/models-hwx.manifest.json

tape_verify: tape_tools
	tools/tape_tools/target/release/anastasis-tape-tools verify-manifest models/hwx manifests/models-hwx.manifest.json

run12:
	$(MAKE) build12
	tools/ane_build/target/release/anastasis-ane-build build examples/offlattice_tensor_data.txt models/hwx
	tools/ane_build/target/release/anastasis-ane-build run models/hwx examples/offlattice_tensor_data.txt 16 1 > run12.txt
	grep -E '^(state|max_abs_state|steps_done|batch) ' run12.txt | tail -4

# Phase 13 — generality: same generator, second structure (12 residues).
gen13:
	./bin/anastasis gen13

run13:
	$(COYOTE) run $(MODEL13) --cpu > run13.txt

emit13:
	$(COYOTE) rev_emit $(MODEL13) -o netlists/offlattice_tensor12.net.json

therm13:
	$(COYOTE) therm $(MODEL13)

cert13:
	$(COYOTE) certify $(MODEL13) -o certs/offlattice_tensor12.cert.json

verify13:
	$(COYOTE) certify --check certs/offlattice_tensor12.cert.json

# Phase 14 — garble both tensor steps (each wire gets two 128-bit labels;
# forward and backward tables; wrong-key probes counted exhaustively).
enc14:
	./bin/anastasis enc14

# Phase 15 — i64 tensor rev kernel: kick/drift as rev fns over static
# i64 tensors, lowered directly by the tensor gate pass.
gen15:
	./bin/anastasis gen15

run15:
	$(COYOTE) run $(MODEL15) --cpu > run15.txt

emit15:
	$(COYOTE) rev_emit $(MODEL15) --tensor -o netlists/offlattice_tensor_rev.net.json

therm15:
	$(COYOTE) therm $(MODEL15)

cert15:
	$(COYOTE) certify $(MODEL15) -o certs/offlattice_tensor_rev.cert.json

verify15:
	$(COYOTE) certify --check certs/offlattice_tensor_rev.cert.json

# Phase 16 — 12-residue i64 rev kernel (same generator, second structure).
gen16:
	./bin/anastasis gen16

run16:
	$(COYOTE) run $(MODEL16) --cpu > run16.txt

emit16:
	$(COYOTE) rev_emit $(MODEL16) --tensor -o netlists/offlattice_tensor_rev12.net.json

therm16:
	$(COYOTE) therm $(MODEL16)

cert16:
	$(COYOTE) certify $(MODEL16) -o certs/offlattice_tensor_rev12.cert.json

verify16:
	$(COYOTE) certify --check certs/offlattice_tensor_rev12.cert.json

# Phase 18 — composed step: one rev host fn over tensor-field state.
gen18:
	./bin/anastasis gen18

run18:
	$(COYOTE) run $(MODEL18) --cpu > run18.txt

emit18:
	$(COYOTE) rev_emit $(MODEL18) -o netlists/offlattice_tensor_step.net.json

therm18:
	$(COYOTE) therm $(MODEL18)

cert18:
	$(COYOTE) certify $(MODEL18) -o certs/offlattice_tensor_step.cert.json

verify18:
	$(COYOTE) certify --check certs/offlattice_tensor_step.cert.json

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

# 4K60 cinematic proof film (pure Rust renderer + procedural soundtrack).
FFMPEG ?= $(firstword $(wildcard $(HOME)/Library/*/*/lib/*/site-packages/imageio_ffmpeg/binaries/ffmpeg-*))
demo_hq:
	@mkdir -p build demo/fonts
	@[ -f demo/fonts/display.bin ] || swift demo/gen_font_atlas.swift demo/fonts
	rustc -O --edition 2021 demo/render_hq.rs -o build/render_hq
	FFMPEG="$(FFMPEG)" ./build/render_hq demo/anastasis_showcase_4k60.mp4

doctor:
	./bin/anastasis doctor

clean:
	rm -rf coyote_out run.txt run3d.txt run4.txt run5.txt run6.txt run7.txt
