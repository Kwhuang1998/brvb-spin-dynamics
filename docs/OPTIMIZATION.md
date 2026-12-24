# Ground-state optimization

Run **make -j 3** at the repository root. The programs in [src/gs](../src/gs) write new estimates under **results/**. Reproducing the figures uses the original [frozen inputs](../data/inputs) and [measured tables](../data). None of the following short examples is a convergence claim.

| System | Optimization entry | Parameters | Spectrum entry |
| --- | --- | --- | --- |
| 256-site ring, $2S=1,2,3,4$ | [1dchain-opt](../src/gs/1dchain-opt.f90) | 63 log amplitudes at odd distances | [1dchain-grpa](../src/dynamics/1dchain-grpa.f90) |
| 256-site ring, $S=1/2$, full AB check | [1dchain-full-ab](../src/gs/1dchain-full-ab.py) | 16,129 after removing row and column gauges | See the symmetry restriction below |
| 30-site ring, $S=1/2$ | [1dchain-l30-opt](../src/gs/1dchain-l30-opt.f90) | 14 signed distance amplitudes | [1dchain-l30-grpa](../src/dynamics/1dchain-l30-grpa.f90) |
| $24\times24$ square, $S=1/2$ | [2dsquare-opt](../src/gs/2dsquare-opt.f90) | 41 independent log amplitudes after $D_4$ reduction | [2dsquare-grpa](../src/dynamics/2dsquare-grpa.f90) |

## 256-site radial states

```sh
# 2S, iterations, draws per bank, warmup sweeps, seed, method, start
./bin/1dchain-opt 2 4 1024 512 2711 sr c1
BRVB_AMPLITUDES=results/S1_opt.dat ./bin/measure-ground 2 8 512 512 2721
BRVB_AMPLITUDES=results/S1_opt.dat ./bin/1dchain-grpa 2 127 128 256 512 2731 4
```

Each site has $2S$ equivalent spin-half legs. The program fixes $h(1)=1$ and samples two coverings. For $\theta_r=\log h(r)$, the gradient is the covariance of the energy per site with the sum of the two bond counts. The SR metric is the symmetrized cross covariance of the bra and ket counts. An on-site control variate subtracts the known mean $S(S+1)$ from the sampled local spin square. Its coefficient in this local implementation is 1.25.

The **c1** start uses the limiting nearest-neighbor pairing parameter $c=1$. The **mf** start solves the finite-chain mean-field number equation for the requested spin. Both work without the frozen amplitude files. **paper** loads the archived radial coefficients, or the file given by **BRVB_AMPLITUDES**. Use a sample count divisible by eight and at least 16. The output prefixes in spin order are **S12**, **S1**, **S32** and **S2**.

```sh
# Start with SR and continue with fresh L-BFGS memory in a separate directory.
BRVB_RESULTS_DIR=results/sr make dirs
BRVB_RESULTS_DIR=results/sr ./bin/1dchain-opt 3 4 1024 512 3151 sr mf
BRVB_AMPLITUDES=results/sr/S32_opt.dat ./bin/1dchain-opt 3 4 1024 512 3551 lbfgs paper
```

The radial driver clips the SR eigenvalues at $10^{-4}$ and applies a 0.02 diagonal shift. Both search methods limit each log step to 0.04. A correlated line search tests four scales and requires at least 80% effective sample fraction. Independent comparison samples must favor the proposal by more than one combined block standard error. The L-BFGS curvature uses gradients evaluated on the same training sample. The history records accepted updates. A rejected round can leave the amplitudes unchanged, even after a valid solve. The estimates from eight blocks are diagnostics. Use independent chains, check equilibration and vary the block length for a production estimate.

## Spin-half provenance for Figs. 7 and 8

The 64 radial values in [S12_h.dat](../data/inputs/S12_h.dat) were reconstructed from the vector coordinates in Fig. 22 of [Lin, Tang, Lou and Sandvik, *Correlated valence-bond states*](https://arxiv.org/abs/1206.6803). The inferred relative rounding bound is about 0.0494%. The authors' unrounded parameter file was unavailable. This source-derived input is excluded from the project's CC BY grant.

Before the spectrum was frozen, the unrestricted AB continuation completed 12 rounds and accepted zero changes. The frozen parameters therefore coincide with the reconstructed starting state up to gauge and numerical roundoff. This result gives no proof of global optimality. The projected observables and the overlap and Hamiltonian matrices were measured in this project. The plotted bosonic GRPA spectrum was calculated from those matrices. The fermionic spectrum and the 30-site signed state follow separate calculations.

The optional full AB driver uses the original C++ compact-permutation sampler with the Python matrix-free quantum SR solver. Build with a C++20 compiler and install NumPy. The script starts from the reference amplitudes unless given a log-matrix restart.

```sh
make full-ab
python3 src/gs/1dchain-full-ab.py --steps 2 --chains 4 --samples 1024 --warmup 1024 --seed 859
```

The code optimizes all $128^2$ log amplitudes after projecting out 255 gauge directions. It does not impose spatial symmetry. The training and validation chains use different seeds. **S12_full_ab_log.dat** stores the complete gauge-fixed log matrix. For continuation pass it to **--restart** with a new seed. Inspect the printed deviation from a radial state. The momentum-reduced radial GRPA driver assumes translation and reflection symmetry and cannot consume an arbitrary full AB matrix. Averaging a symmetry-broken state into a radial table would change the physical input.

## Signed 30-site state

```sh
# iterations, samples per chain, warmup, seed, start
./bin/1dchain-l30-opt 1 32 16 151 initial
BRVB_AMPLITUDES=results/L30_opt.dat ./bin/1dchain-l30-grpa
```

The first command uses four chains and the [original starting coefficients](../data/inputs/L30_initial.dat). **paper** starts from the frozen Fig. 9 solution. The optimizer fixes $f(1)=1$, includes same-sublattice pairs and uses the permanent with antisymmetric bond orientations. SR acts on $f(2),\ldots,f(15)$. Compare the effective sample fraction, correlated energy decrease and independent validation before retaining a candidate. The selected output is the best verified candidate. The permanent kernel uses a high-precision fallback for cancellations, requiring a GNU Fortran build with 128-bit real support.

The second command checks the basis and source for that particular state. Append an odd integer from 3 to 15 for a costly complete sum in one momentum sector. The fixed energy comparison against the archived state is disabled for a supplied replacement state. The symmetry and norm checks remain active.

## Square lattice

```sh
# iterations, samples, warmup, seed, stage, start
./bin/2dsquare-opt 4 1024 512 451 1 mf
BRVB_AMPLITUDES=results/square_opt.dat ./bin/2dsquare-grpa 12 0 128 8 512 901
```

The **mf** start uses the native $g=0$ square-lattice pairing amplitudes. **paper** loads a frozen or explicitly supplied table. The SR direction uses the quantum metric with a separate Fisher-distance step bound. The stage (1 through 7) controls the initial step size and maximum log update. The output averages up to 128 **post-update** log-amplitude vectors and is measured again with a fresh seed. This local convention lets a single-step run show the update. The original long jobs averaged pre-update samples and used distributed blocks. The archived spectra use the selected plateau amplitudes, independent of these examples.

## What the tests establish

**make test** checks gradients by finite differences, including an exact sum over all 20 zero-magnetization states of a six-site ring. It checks metric and curvature updates and passes fresh radial, square and signed amplitudes into the corresponding spectrum programs. **make full-ab-smoke** runs the optional unrestricted calculation. File names ending in **_opt_history.dat** track iteration diagnostics. A missing trial is represented by NaN.

The portable drivers preserve the estimators and update rules while replacing cluster scheduling and distributed stopping logic with explicit iteration budgets. A new optimization can produce a different state. Keep new runs in distinct output directories, record parameters and seeds, and resample the spectral matrices and their errors before interpreting a changed state.
