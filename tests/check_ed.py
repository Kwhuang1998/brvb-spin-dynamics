"""Compare regenerated Lanczos spectra with the archived 288-step runs."""

import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks" / "lanczos"))
from spectrum import spectral_density


def main():
    out = Path(os.environ.get("BRVB_RESULTS_DIR", "results")) / "matrices"
    for j in range(3, 16, 2):
        orig = spectral_density(Path("data/benchmarks") / f"lanczos_{j}.dat")
        new = spectral_density(out / f"ed_{j}_288.txt")
        np.testing.assert_allclose(new[:2], orig[:2], atol=1.0e-10, rtol=0.0)
        np.testing.assert_allclose(new[2], orig[2], atol=1.0e-7, rtol=0.0)
        print(f"n={j:2d}  max |delta JSzz| = {np.max(abs(orig[2]-new[2])):.3g}")


if __name__ == "__main__":
    main()
