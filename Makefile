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
COMMON = src/common.f90
DIAG = $(COMMON) src/solve.f90
CHAIN = $(K)/lg_rng.f90 $(K)/chain_geometry.f90 $(K)/chain_loop_core.f90
SQ = $(K)/rvb_precision.f90 $(K)/rvb_rng.f90 $(K)/rvb_lattice.f90 $(K)/rvb_sampler.f90 $(K)/rvb_linalg.f90 $(K)/rvb_triplet.f90
APPS = broaden check30 chain_mf square_mf replay branches statistics chain_mc square_mc ufs l30 parent reconstruct reconstruct30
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
bin/broaden: $(COMMON) src/broaden.f90
	$(compile)
bin/check30: $(COMMON) src/check30.f90
	$(compile)
bin/chain_mf: $(COMMON) src/chain_mf.f90
	$(compile)
bin/square_mf bin/l30: EXTRA = $(OMP)
bin/square_mf: $(COMMON) src/square_mf.f90
	$(compile)
bin/replay: $(COMMON) src/replay.f90
	$(compile)
bin/branches: $(COMMON) src/branches.f90
	$(compile)
bin/statistics: $(COMMON) src/statistics.f90
	$(compile)
bin/chain_mc: $(DIAG) $(CHAIN) src/chain_mc.f90
	$(compile)
bin/square_mc: $(COMMON) $(SQ) src/square_solver.f90 src/square_mc.f90
	$(compile)
bin/ufs: $(DIAG) $(K)/lg_rng.f90 src/ufs.f90
	$(compile)
bin/l30: $(DIAG) src/l30.f90 src/l30_run.f90
	$(compile)
bin/parent: $(COMMON) $(K)/lg_rng.f90 src/parent.f90
	$(compile)
bin/reconstruct: $(DIAG) src/reconstruct.f90
	$(compile)
bin/reconstruct30: $(DIAG) src/reconstruct30.f90
	$(compile)
bin/test_numerics: $(DIAG) src/square_solver.f90 tests/test_numerics.f90
	$(compile)
test-numerics: bin/test_numerics
	./bin/test_numerics
test-cli: all
	sh tests/cli.sh
test: check test-numerics test-cli
orbits: bin/l30
	./bin/l30 -2
check: all verify-data
	./bin/chain_mf
	./bin/square_mf
	./bin/reconstruct
	./bin/reconstruct30
	./bin/check30 F09_matrix_poles
	./bin/replay
	./bin/branches
	./bin/statistics
	./bin/l30
	@echo "Reference checks passed."
full-mf: all
	./bin/square_mf 1
smoke: all
	@set -e; for s in 1 2 3 4; do ./bin/chain_mc $$s 127 128 16 128; done
	./bin/square_mc 12 0 64 8 128
	./bin/ufs 64 1 128
	./bin/parent 2 2 64 64
	@echo "Small runs only. Do not use smoke-test estimates as production data."
verify-data:
	@if command -v sha256sum >/dev/null; then sha256sum --quiet -c SHA256SUMS; else shasum -a 256 --quiet -c SHA256SUMS; fi
	@echo "Data checksums passed."
clean:
	@rm -f $(addprefix bin/,$(APPS)) bin/test_numerics bin/graph30 bin/lanczos30 bin/projector
	@for p in $(APPS) test_numerics; do rm -f bin/$$p.modules/*.mod; rmdir bin/$$p.modules 2>/dev/null || true; done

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
	@echo "make smoke       Tiny sampler runs, not production estimates"
	@echo "make full-mf     Recompute the square-lattice continuum"
	@echo "make orbits      Check the 30-site symmetry reduction"
	@echo "make ed-check    Optional independent Lanczos comparison"
	@echo "make plots       Optional plots from archived numerical data"
