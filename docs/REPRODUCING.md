# Reproduction guide

Choose a starting point according to the numerical question. The [figure guide](FIGURES.md) identifies the files, physical channels and window conventions.

| Goal | Command from the repository root | Starting point |
| --- | --- | --- |
| Verify the downloaded numbers | `make verify-data` | SHA-256 manifest, no compilation |
| Check all 107 table dimensions and source IDs | `make validate` | Python standard library and checksum utility |
| Build and repeat the reference calculations | `make -j 3 test` | Frozen inputs, matrices, blocks and poles |
| Draw selected results | `python3 tools/plot.py 4 6 8 11` | Archived grids and curves |
| Recompute the square-lattice mean-field continuum | `make full-mf` | Thermodynamic momentum integration |
| Check optimization and transfer amplitudes to GRPA | `make gs-smoke` | Local training and holdout samples |
| Exercise the samplers with tiny runs | `make smoke` | Fixed bond amplitudes and seeds |
| Verify 30-site symmetry reduction | `make orbits` | Spin configurations |
| Recompute the 30-site ED comparison | `make ED_THREADS=3 ed-check` | Spin Hamiltonian, C++20 and NumPy |
| Exercise the square-lattice projector benchmark | `make qmc-smoke` | Two short chains, C++20 and NumPy |

## Build and output

The default build uses GNU Fortran, GNU Make, OpenMP and a BLAS/LAPACK installation with 32-bit integer arguments. Linux links with `-llapack -lblas`. macOS links with Accelerate. You can override `FC`, `FFLAGS`, `OMP` and `LIBS`, for example `make LIBS="-lopenblas" test` with a suitable OpenBLAS installation. Keep signed integer wrapping for the random number routines. Run `make clean` after changing compilers. It removes compiled targets and leaves results intact.

Use `make` to build the Fortran programs under `bin/`. The default table root is `data/`. Generated files under `results/` may be replaced when a command is repeated. For a separate run, set `BRVB_RESULTS_DIR` and create the directory before running a binary directly. The Fortran tools and plotter accept `BRVB_DATA_DIR`. The catalogue and checksum checks always verify the packaged tables. Set `OMP_NUM_THREADS` for OpenMP and limit BLAS threads separately to avoid oversubscription. The project requires no cluster account.

## Reconstruct the chain spectra

```sh
make -j 3
./bin/1dchain-reconstruct
./bin/1dchain-l30-reconstruct
./bin/1dchain-l30-check F09_matrix_poles
./bin/replay
./bin/1dchain-branches
./bin/statistics
```

For each of the four 256-site spin values, `BRVB_matrices.dat` has 129 rows with 4,226 entries each. A row is $j$, the archived absolute cutoff $\tau$, a 64-component physical source $s$, and two packed real symmetric matrices of 2,080 entries each. Unpack each upper triangle in column order $(1,1),(1,2),(2,2),(1,3),\ldots$. The basis distances are $1,3,\ldots,127$. The matrices are $O$ and $K=(H-E_0 O)/J$. **The energy shift has already been applied.**

The real solver [1dchain-solver.f90](../src/kernels/1dchain-solver.f90) protects a nonzero physical source in the overlap metric before truncating its orthogonal complement. The stored cutoff includes the overlap error estimate. The residual numerical floor removes roundoff copies of the source. When there is no protected source and no admissible mode, the solver can return zero modes. Reconstructed weight is checked against $s^T O s$. For an independently sampled static result, finite-sampling differences can remain.

The [reconstruction](../src/analysis/1dchain-reconstruct.f90) checks the sequence of retained modes, energies and transverse weights against the archived pole list, with an absolute tolerance of $10^{-7}$ for energy in units of $J$ and for weight. The source sum tolerance is $10^{-8}$. The 516 sectors contain 9,374 retained modes. A small reconstruction residual measures consistency of the numerical pipeline. It cannot be used as a Monte Carlo uncertainty.

For the 30-site ring, each `matrix_n.dat` has 184 rows. Each row contains an entire overlap row and then a centered Hamiltonian row. Index one represents the source and 183 indices span the largest variational basis. Solve the nested bases $R=0,3,\ldots,8$ for $n=3,5,\ldots,15$ and $q=2\pi n/30$. The reconstruction checks all 3,381 modes. The plotted two-spinon and enlarged spectra use $R=0$ and $8$.

## Change the broadening

The arguments are the figure directory, method, channel, Gaussian standard deviation, maximum frequency, frequency step and an optional span for F09. Frequencies are in units of $J$. The Gaussian has unit area on the real line. A finite display window can miss tails and negative-frequency weight.

```sh
./bin/broaden F04 BRVB dot 0.08 6 0.002
./bin/broaden F08 FGRPA mp 0.08 3.5 0.002
./bin/broaden F09 BRVB zz 0.05 3.141 0.001 8
./bin/broaden F13 BRVB zz 0.10 6 0.002
```

The first example writes `results/F04_BRVB_dot_custom.dat`. The three channels are `mp`, `zz` and `dot`. Chain F04, F06, F08 and F11 support BRVB and SBMFT. F08 also supports FGRPA. F09 and F13 use BRVB poles. The square-lattice replot honors the archived display mask. The plotter reads the original grids, so inspect a custom grid directly when varying the width. Integrating a clipped heatmap cannot recover the sum rule. Use the discrete moments from `bin/statistics`.

## Fresh samples

The following runs are small examples. Inspect the sources for the exact estimators and update schedule. The spin argument on a chain is $2S$. For the parent sampler, model 5 selects the square lattice.

```sh
# 2S, first j, last j, samples, warmup, seed, thinning
./bin/1dchain-grpa 2 127 128 256 512 25619 4
# nx, ny, samples per chain, chains, warmup, seed
./bin/2dsquare-grpa 12 0 128 8 256 100022
# model, blocks, samples per block, warmup, seed
./bin/measure-ground 2 8 512 128 5231
# uniform Fermi sea, samples, first j, last j, seed, warmup
./bin/1dchain-fgrpa 512 1 4 9757418 2176
```

The single-process chain sampler reuses the archived overlap error floor for each momentum, falling back to the stored cutoff when the error component is unavailable. It also checks the current overlap spectrum. A new production calculation should estimate errors from independent chains again. Use distinct seeds and output paths, examine autocorrelation and block stability, and quantify sensitivity to the overlap cutoff. The square-lattice sampler estimates directional uncertainty across chains.

For a new parent, follow the [optimization guide](OPTIMIZATION.md). The fixed-state runs in `data/table/` store block statistics. In `ground.dat`, the standard error of the energy estimate, its offset from a reference energy and the physical energy variance per site are distinct columns. The error bars in this archive describe the indicated measurements and do not bound variational bias.

## Independent benchmarks

* **30-site ED**. The C++20 graph generator writes the symmetry representatives and neighbor multiplicities. Lanczos uses 288 steps at each of seven momenta. `make ed-check` recomputes the benchmark and compares the ground energy, static norm and longitudinal spectra at $\sigma=0.05J$. The corresponding density tolerance is $10^{-7}$ in $J S^{zz}$. Run `make ed ED_Q="3 5"` for a subset.
* **30-site variational summation**. Running `./bin/1dchain-l30-grpa` without arguments checks basis symmetries. `./bin/1dchain-l30-grpa -2` validates the 1,297,879 symmetry classes of the 155,117,520 configurations at zero magnetization. The much larger `./bin/1dchain-l30-grpa 3` performs a complete variational sum for one momentum. Use `./bin/1dchain-l30-grpa 0` for all seven and then `./bin/1dchain-l30-check`. Budget several GiB of RAM and tens of GB of scratch space for complete summation. The standard test uses the saved matrices.
* **DMRG**. In the optional Python environment, use `python3 -m pip install -r benchmarks/dmrg/requirements.txt`. A short test is `python3 benchmarks/dmrg/ring.py 12`. Use length 256 for the archived finite-chain setup. For an infinite chain, run `python3 benchmarks/dmrg/infinite.py 1 256` with arguments $S$ and bond dimension. The scripts use [TeNPy](https://tenpy.readthedocs.io/).
* **Projector QMC**. The executable accepts projection power, chain count, warmup, blocks, block size, output prefix and seed. The archived 24 by 24 comparison pools eight chains per depth at powers 24 and 36, with 256 and 168 blocks respectively and 500 samples per block. Use a distinct prefix for each run. `benchmarks/qmc/reduce.py` takes one or more prefixes and checks block counts and spin normalization. Raw binary blocks are local products.

## Verification scope

During packaging, the reference tests, all 15 plot views, orbit enumeration, the full square-lattice mean-field integration and the independent 30-site Lanczos benchmark were run on macOS. Short Monte Carlo and projector-QMC runs, a 12-site finite DMRG run and a spin-one infinite DMRG run exercised the other programs. A new full variational configuration sum, a new 256-site finite DMRG optimization and new production Monte Carlo ensembles were not part of this verification.
