# GNU Make and GNU Fortran. Override FC and LIBS at the command line if needed.
FC = gfortran
FFLAGS = -O3 -ffree-line-length-none -fwrapv
OMP = -fopenmp
ifeq ($(shell uname -s),Darwin)
LIBS = -framework Accelerate
else
LIBS = -llapack -lblas
endif
export OMP_NUM_THREADS ?= 4
export OPENBLAS_NUM_THREADS ?= 1
export VECLIB_MAXIMUM_THREADS ?= 2
K = src/kernels
D = src/dynamics
G = src/gs
A = src/analysis
COMMON = src/common.f90
DIAG = $(COMMON) $(K)/1dchain-solver.f90
CHAIN = $(K)/lg_rng.f90 $(K)/1dchain-geometry.f90 $(K)/1dchain-loops.f90
SQ = $(K)/rvb_precision.f90 $(K)/rvb_rng.f90 $(K)/rvb_lattice.f90 $(K)/rvb_sampler.f90 $(K)/rvb_linalg.f90
APPS = 1dchain-opt 1dchain-l30-opt 2dsquare-opt broaden 1dchain-l30-check 1dchain-mf 2dsquare-mf replay 1dchain-branches statistics 1dchain-grpa 2dsquare-grpa 1dchain-fgrpa 1dchain-l30-grpa measure-ground 1dchain-reconstruct 1dchain-l30-reconstruct
.PHONY: all check full-mf smoke dirs clean verify-data test test-cli test-numerics orbits
BRVB_RESULTS_DIR ?= results
export BRVB_RESULTS_DIR
all: dirs $(addprefix bin/,$(APPS))
dirs:
	@mkdir -p bin "$(BRVB_RESULTS_DIR)"
# A separate module directory per target also permits a parallel make.
$(addprefix bin/,$(APPS)) bin/test_numerics: | dirs
define compile
	@mkdir -p $@.modules
	$(FC) $(FFLAGS) $(EXTRA) -J$@.modules $^ $(LIBS) -o $@
endef
bin/1dchain-opt: $(COMMON) $(K)/lg_rng.f90 $(K)/rvb_precision.f90 $(K)/rvb_linalg.f90 $(G)/parent-loops.f90 $(G)/1dchain-updates.f90 $(G)/1dchain-opt.f90
	$(compile)
bin/2dsquare-opt: $(COMMON) $(SQ) $(G)/2dsquare-opt.f90
	$(compile)
bin/1dchain-l30-opt: $(COMMON) $(K)/lg_rng.f90 $(G)/1dchain-l30-permanent.f90 $(G)/1dchain-l30-sr.f90 $(G)/1dchain-l30-opt.f90
	$(compile)
bin/broaden: $(COMMON) $(A)/broaden.f90
	$(compile)
bin/1dchain-l30-check: $(COMMON) $(A)/1dchain-l30-check.f90
	$(compile)
bin/1dchain-mf: $(COMMON) $(D)/1dchain-mf.f90
	$(compile)
bin/2dsquare-mf bin/1dchain-l30-grpa: EXTRA = $(OMP)
bin/2dsquare-mf: $(COMMON) $(D)/2dsquare-mf.f90
	$(compile)
bin/replay: $(COMMON) $(A)/replay.f90
	$(compile)
bin/1dchain-branches: $(COMMON) $(A)/1dchain-branches.f90
	$(compile)
bin/statistics: $(COMMON) $(A)/statistics.f90
	$(compile)
bin/1dchain-grpa: $(DIAG) $(CHAIN) $(D)/1dchain-grpa.f90
	$(compile)
bin/2dsquare-grpa: $(COMMON) $(SQ) $(K)/rvb_triplet.f90 $(K)/2dsquare-solver.f90 $(D)/2dsquare-grpa.f90
	$(compile)
bin/1dchain-fgrpa: $(DIAG) $(K)/lg_rng.f90 $(D)/1dchain-fgrpa.f90
	$(compile)
bin/1dchain-l30-grpa: $(DIAG) $(D)/1dchain-l30-basis.f90 $(D)/1dchain-l30-grpa.f90
	$(compile)
bin/measure-ground: $(COMMON) $(K)/lg_rng.f90 $(G)/parent-loops.f90 $(G)/measure-ground.f90
	$(compile)
bin/1dchain-reconstruct: $(DIAG) $(A)/1dchain-reconstruct.f90
	$(compile)
bin/1dchain-l30-reconstruct: $(DIAG) $(A)/1dchain-l30-reconstruct.f90
	$(compile)
bin/test_numerics: $(DIAG) $(K)/2dsquare-solver.f90 tests/test_numerics.f90
	$(compile)
test-numerics: bin/test_numerics
	./bin/test_numerics
test-cli: all
	sh tests/cli.sh
test: check test-numerics test-cli test-gs gs-smoke
orbits: bin/1dchain-l30-grpa
	./bin/1dchain-l30-grpa -2
check: all verify-data
	./bin/1dchain-mf
	./bin/2dsquare-mf
	./bin/1dchain-reconstruct
	./bin/1dchain-l30-reconstruct
	./bin/1dchain-l30-check F09_matrix_poles
	./bin/replay
	./bin/1dchain-branches
	./bin/statistics
	./bin/1dchain-l30-grpa
	@echo "Reference checks passed."
full-mf: all
	./bin/2dsquare-mf 1
smoke: all
	@set -e; for s in 1 2 3 4; do ./bin/1dchain-grpa $$s 127 128 16 128; done
	./bin/2dsquare-grpa 12 0 64 8 128
	./bin/1dchain-fgrpa 64 1 128
	./bin/measure-ground 2 2 64 64
	@echo "Small runs only. Do not use smoke-test estimates as production data."
verify-data:
	@if command -v sha256sum >/dev/null; then sha256sum --quiet -c SHA256SUMS; else shasum -a 256 --quiet -c SHA256SUMS; fi
	@echo "Data checksums passed."
clean:
	@rm -f $(addprefix bin/,$(APPS)) bin/test_numerics bin/graph30 bin/lanczos30 bin/projector bin/1dchain-full-ab.so bin/test_gs
	@for p in $(APPS) test_numerics test_gs; do rm -f bin/$$p.modules/*.mod; rmdir bin/$$p.modules 2>/dev/null || true; done

# Optional independent ED benchmark, using the same reduced L=30 ring.
CXXFLAGS = -O3 -std=c++20 -pthread
bin/graph30: benchmarks/lanczos/graph.cpp benchmarks/lanczos/geometry.hpp | dirs
	$(CXX) $(CXXFLAGS) $< -o $@
bin/lanczos30: benchmarks/lanczos/lanczos.cpp benchmarks/lanczos/geometry.hpp | dirs
	$(CXX) $(CXXFLAGS) $< $(LIBS) -o $@
.PHONY: ed-build ed
ed-build: bin/graph30 bin/lanczos30
ED_THREADS ?= 4
ED_Q ?= 3 5 7 9 11 13 15
ed: ed-build
	cd "$(BRVB_RESULTS_DIR)" && "$(CURDIR)/bin/graph30"
	cd "$(BRVB_RESULTS_DIR)" && "$(CURDIR)/bin/lanczos30" $(ED_THREADS) 288 $(ED_Q)

bin/projector: benchmarks/qmc/projector.cpp | dirs
	$(CXX) $(CXXFLAGS) $< -o $@
.PHONY: qmc-smoke
qmc-smoke: bin/projector
	./bin/projector 2 2 10 2 20 "$(BRVB_RESULTS_DIR)/demo" 731
	python3 benchmarks/qmc/reduce.py "$(BRVB_RESULTS_DIR)/demo" --block-size 20 --out "$(BRVB_RESULTS_DIR)/demo.dat"

.PHONY: plots validate ed-check help
plots:
	python3 tools/plot.py
validate: verify-data
	python3 tools/verify.py
ed-check: ed
	python3 tests/check_ed.py
help:
	@echo "make test        Build, check archived results, unit tests and CLI"
	@echo "make gs-smoke    Exercise the three Fortran ground-state optimizers"
	@echo "make full-ab     Build optional unrestricted spin-half sampler"
	@echo "make smoke       Tiny sampler runs, not production estimates"
	@echo "make full-mf     Recompute the square-lattice continuum"
	@echo "make orbits      Check the 30-site symmetry reduction"
	@echo "make ed-check    Optional independent Lanczos comparison"
	@echo "make plots       Optional plots from archived numerical data"

# Optional unrestricted 128 x 128 AB calculation. Python supplies the SR driver.
.PHONY: full-ab full-ab-smoke gs-smoke
full-ab: bin/1dchain-full-ab.so
bin/1dchain-full-ab.so: $(G)/1dchain-full-ab.cpp | dirs
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -o $@
full-ab-smoke: full-ab
	python3 $(G)/1dchain-full-ab.py --steps 1 --samples 128 --warmup 64 --seed 618
gs-smoke: all
	sh tests/optimization.sh

.PHONY: test-gs
bin/test_gs: $(COMMON) $(K)/lg_rng.f90 $(K)/rvb_precision.f90 $(K)/rvb_linalg.f90 $(G)/1dchain-updates.f90 $(G)/1dchain-l30-permanent.f90 $(G)/1dchain-l30-sr.f90 tests/test_gs.f90 | dirs
	$(compile)
test-gs: bin/test_gs
	./bin/test_gs
