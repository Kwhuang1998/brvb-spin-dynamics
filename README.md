# Bosonic RVB spin dynamics

Numerical companion to [*A Bosonic RVB theory of the spin dynamics of quantum antiferromagnets and its applications*](https://arxiv.org/abs/2612.37632) by Ke-Wei Huang and Tao Li. Figure numbers follow [arXiv v1](https://arxiv.org/html/2612.37632v1).

The release covers the periodic 256-site Heisenberg chains with $S=1/2,1,3/2,2$, a 30-site spin-half ring, and the spin-half square lattice. It includes optimized bond amplitudes, measured observables, excitation matrices for the chains, retained poles, spectral grids and independent numerical benchmarks.

**Start with the [figure guide](docs/FIGURES.md)** to find a table, check its normalization or trace the calculation. The [reproduction guide](docs/REPRODUCING.md) explains the executables, sampling and limits of each check.

![Spin-one chain. Projected and mean-field spin spectra, the brightest pole and its integrated window fraction.](docs/F04.png)

*Spin-one chain, $L=256$. The cyan and orange curves mark the lower continuum envelope and two-magnon upper edge. The points at bottom right show the raw window fraction. The solid line uses a screened subset. See [the weight criterion](docs/FIGURES.md#spin-one-weight-and-kinematics).*

## Reproduce the calculations

Use a POSIX shell, GNU Make, GNU Fortran with OpenMP, and BLAS/LAPACK. On macOS the default link uses Accelerate. Run from the repository root.

```sh
git clone https://github.com/Kwhuang1998/brvb-spin-dynamics.git
cd brvb-spin-dynamics
make -j 3 test
```

The test reads the archived data and writes generated files to **results/**. It checks all four chain spectra directly from the overlap and centered Hamiltonian matrices, solves the 30-site variational problem, regenerates mean-field and broadened spectra, and tests the solvers and command-line inputs. It does not launch a production simulation.

## Plot without a Fortran compiler

With Python 3.10 or later, install the optional plotting dependencies in an isolated environment.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 tools/plot.py 4 9 14
python3 tools/plot.py 4 --format pdf
```

Omit the figure numbers to generate all 15 data views under **results/figures/**. These plots show the released numerical series. The layouts differ from the manuscript and exclude digitized third-party overlays.

## Explore the archive

| Location | Contents |
| --- | --- |
| [data](data) | 106 plain-text numerical tables, including the [ground-state summary](data/table/ground.dat) and [input amplitudes](data/inputs) |
| [docs/data_index.tsv](docs/data_index.tsv) | File dimensions and provenance IDs |
| [docs/source_index.tsv](docs/source_index.tsv) | Names, sizes and checksums of the upstream inputs |
| [src](src) | Fortran solvers, frozen-state samplers, mean-field calculations and spectral analysis |
| [benchmarks](benchmarks) | Optional Lanczos, DMRG and projector QMC programs |
| [tests](tests) | Numerical, input-validation and independent ED checks |

Each table uses whitespace-separated numbers. Lines starting with **#** give definitions, including Chinese annotations and column labels. **NaN** marks missing or undefined values. Use `make validate` to check the file inventory, row shapes, provenance links and [checksums](SHA256SUMS).

### Scope

The starting point is the frozen variational state. The repository supports repeating the analysis from measured quantities and running new samples. The original optimization history, cluster submission scripts, every independent chain checkpoint and the full square-lattice matrix archive are outside this release. For the square lattice, analysis starts from retained modes. A successful replay tests numerical consistency with the archive. Statistical convergence and finite-size effects require separate checks.

### Citation and reuse

Cite [Huang and Li, arXiv:2612.37632](https://doi.org/10.48550/arXiv.2612.37632) and record the commit used. GitHub can export [CITATION.cff](CITATION.cff).

* Code and accompanying documentation are under the [MIT License](LICENSE).
* Original numerical data and the example plot are under [CC BY 4.0](data/LICENSE). Credit Ke-Wei Huang and Tao Li, link to this repository and the [license](https://creativecommons.org/licenses/by/4.0/), and describe any changes.
* The paper and third-party material retain their own terms.
