# From a figure to the numbers

Numbering follows [arXiv:2612.37632v1](https://arxiv.org/html/2612.37632v1). Each directory contains the values used to construct the corresponding figure. The plotter includes some diagnostics such as unsmoothed weights and longer distances. The archived tables keep their original frequency ranges and precision.

| Figure | Physical quantity | Files to start with | Numerical route |
| --- | --- | --- | --- |
| [1](../data/F01) | Bulk SBMFT gap | gap_bulk | 1dchain-mf |
| [2](../data/F02) | Spin 1 correlations and static structure factor | correlation, structure | 1dchain-mf, replay, iDMRG |
| [3](../data/F03) | Spin 1 string, angle π | string, string_blocks | 1dchain-mf, statistics, iDMRG |
| [4](../data/F04) | Spin 1 dynamics, thresholds and weight | BRVB_matrices, BRVB_poles, thresholds, bright_weights, Z_curve | 1dchain-reconstruct, 1dchain-branches, replay |
| [5](../data/F05) | Spin 2 correlations, structure factor and string at π/2 | correlation, structure, string | 1dchain-mf, replay, statistics, iDMRG |
| [6](../data/F06) | Spin 2 dynamics | BRVB_matrices, BRVB_sectors, branch, LSWT | 1dchain-reconstruct, 1dchain-branches, replay |
| [7](../data/F07) | Spin 1/2 correlations and structure factor | correlation, structure, benchmarks/ring | replay, periodic DMRG |
| [8](../data/F08) | Spin 1/2 dynamics | BRVB_matrices, BRVB_poles, SBMFT_poles, FGRPA_poles, edges | 1dchain-reconstruct, replay, 1dchain-fgrpa |
| [9](../data/F09) | 30-site spin 1/2 ring, two and four spinons | matrix_*, BRVB_poles, BRVB_curves, benchmarks/lanczos_* | 1dchain-l30-reconstruct, 1dchain-l30-check, Lanczos |
| [10](../data/F10) | Spin 3/2 correlations and structure factor | correlation, structure | 1dchain-mf, replay, iDMRG |
| [11](../data/F11) | Spin 3/2 dynamics | BRVB_matrices, BRVB_sectors, LSWT | 1dchain-reconstruct, replay |
| [12](../data/F12) | Square-lattice correlations and structure factor | static_full, correlation, structure, benchmarks/qmc_* | statistics, projector QMC |
| [13](../data/F13) | Square-lattice dynamics | BRVB_path, BRVB_poles, BRVB_sectors, SBMFT_path, SBMFT_continuum | replay, 2dsquare-mf |
| [14](../data/F14) | Main peak along Γ–X–M | BRVB_peak, overlap_errors | replay |
| [15](../data/F15) | Longitudinal cuts at X and D | BRVB_XD | replay |

Names above omit the .dat suffix. The [benchmarks](../data/benchmarks) are shared across figures. The [table directory](../data/table) contains five fixed-state block series, the reported ground-state estimates, mean-field parameters and a separate energy-crossing diagnostic. Source IDs link the [catalogue](data_index.tsv) to an [inventory of upstream inputs](source_index.tsv). Some inputs are identified by their hashes only and are unnecessary for replay.

The [optimization guide](OPTIMIZATION.md) explains how to train a new parent and documents the reconstructed input for the spin-half chain.

## Channels and axes

* Energies and Gaussian standard deviations are in units of $J$. The lattice spacing and $\hbar$ are one. On the 256-site ring, $q/\pi=j/128$ for $j=0,\ldots,128$.
* Real-space $C(r)=\langle \mathbf S_0\cdot\mathbf S_r\rangle$ includes the self term at $r=0$. Plots start at one site. The chain structure factor is the periodic Fourier sum including the self term. The square-lattice static plot uses $S(\mathbf q)/N$, with $N=576$.
* Each grid has frequency in the first column and one spectrum per remaining column. The chain grids in F04, F06, F08 and F11 store $J S^{-+}$ with $\sigma=0.08J$. For the isotropic singlet, multiply by $1/2$ for the longitudinal channel or $3/2$ for the spin dot product. **F09, F13 and F15 already use $J S^{zz}$.** Weight columns in pole tables are integrated weights.
* The color transform is applied only during rendering. The asinh scale in the plotting example has linear width 0.004. The spin-half heatmaps display the shared range up to $3.5J$. The dashed curves in F08 are exact two-spinon kinematic bounds. In F06 and F11 the dashed curves are the reference $2\sqrt{S(S+1)}\,|\sin q|$ in units of $J$.
* For integer spins the string observable is $-\langle S^z_0 \exp(i\theta\sum_{k=1}^{r-1}S^z_k)S^z_r\rangle$. The endpoints lie outside the exponential. The integer-spin iDMRG tables use $\theta=\pi/S$.

## Spin-one weight and kinematics

The authors estimate the onset near **$q_c\simeq0.24\pi$** from the drop in quasiparticle weight on moving toward smaller momentum. This is an approximate reading of the weight trend. The code does not impose a universal numerical threshold on $Z$.

For a reproducible window statistic, locate the positive-frequency maximum of the positive-energy poles broadened at $0.08J$. Sum the discrete positive-energy weights within $0.18J$ of that ridge and divide by the total transverse weight of all retained modes, including any modes at negative frequency. Close split peaks can contribute together. [bright_weights.dat](../data/F04/bright_weights.dat) supplies the raw fractions for several windows, the largest single-pole fraction, and an independent static estimate. The denominator for Z18 is **I_all**. The trend in [Z_curve.dat](../data/F04/Z_curve.dat) uses screened data starting at $j=36$ ($0.28125\pi$). Its interpolated points are correlated. Use the raw table for smaller momenta.

A separate calculation in [1dchain-branches.f90](../src/analysis/1dchain-branches.f90) compares the brightest positive pole with a two-particle minimum at fixed total momentum. Interpolating the change of sign between $j=35$ and $36$ gives $q_{\rm cross}/\pi=0.280177833$. This quantity and the weight estimate answer different questions. For the archived threshold curves, the construction keeps the branch from $j=36$ onwards, computes the lower envelope including two and three excitations, then repeats the convolution with that envelope. The cyan line is the smaller lower edge and the orange line the two-particle upper edge.

For spin 2, inspect **only_one** and **Z18_resolved** in [branch.dat](../data/F06/branch.dat). A single retained basis direction can exhaust the retained weight by construction. It cannot establish an exact eigenstate. The raw pole at $\pi$ and a gap inferred from a dispersion fit are distinct observables.

## Square lattice

The projected spectrum uses the $24\times24$ run. The momentum path is $\Gamma=(0,0)$, $X=(\pi,0)$, $M=(\pi,\pi)$, $D=(\pi/2,\pi/2)$ and back to $\Gamma$. The F13 projected grid uses the **show** column in BRVB_poles. Raw moments keep every retained mode. The thermodynamic SBMFT grid excludes the elastic Bragg peak and uses a separate momentum mesh. Use the matching path table for each grid.

F14 uses the maximum after averaging spectra over square-lattice symmetry images, with $\sigma=0.10J$. The secondary peak-position column uses $0.05J$. At Γ the intensity vanishes and the peak is undefined. F15 uses $\sigma=0.05J$. Broadening a discrete spectrum changes its peak heights and can change the positions of overlapping maxima.

## Literature comparisons

The release includes calculations produced for this project. For the external curves and panels consult the original works cited by [the paper](https://arxiv.org/abs/2612.37632), including [White and Affleck](https://arxiv.org/abs/0712.3785), [Ferrari, Parola, Sorella and Becca](https://arxiv.org/abs/1803.02359), [Ferrari and Becca](https://arxiv.org/abs/1805.09287) and [Shao et al.](https://arxiv.org/abs/1708.03232). The F08 fermionic calculation is the project's own 256-site run.
