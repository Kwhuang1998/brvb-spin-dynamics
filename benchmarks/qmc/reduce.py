"""Average complete projector-QMC blocks and apply square-lattice symmetry."""

import argparse
from pathlib import Path

import numpy as np


def estimates(prefix, block_size=500):
    paths = sorted(prefix.parent.glob(prefix.name + "_*.bin"))
    if len(paths) < 2:
        raise ValueError(f"{prefix} needs at least two independent chains")
    blocks = [np.fromfile(path, dtype=np.int64).reshape(-1, 24, 24) for path in paths]
    counts = {len(a) for a in blocks}
    if len(counts) != 1 or 0 in counts:
        raise ValueError("use complete, equal-length chains within each run")
    counts = counts.pop()
    a = np.stack(blocks)
    if not np.all(a[:, :, 0, 0] == 576 * block_size):
        raise ValueError("check lattice size, block size, or endianness")
    sign = (-1.0) ** np.indices((24, 24)).sum(0)
    c = a.mean(1) * 0.75 / (576 * block_size) * sign
    r = (-np.arange(24)) % 24
    c = 0.5 * (c + c[:, r, :])
    c = 0.5 * (c + c[:, :, r])
    c = 0.5 * (c + c.transpose(0, 2, 1))
    s = np.fft.fft2(c).real / 576
    np.testing.assert_allclose(s[:, 0, 0], 0, atol=1e-12)
    np.testing.assert_allclose(s.sum((1, 2)), 0.75, atol=1e-12)
    return counts * len(paths), np.stack([c, s], axis=1)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("prefix", type=Path, nargs="+")
    p.add_argument("--block-size", type=int, default=500)
    p.add_argument("--out", type=Path, default=Path("results/qmc.dat"))
    args = p.parse_args()
    runs = [estimates(s, args.block_size) for s in args.prefix]
    total = sum(n for n, _ in runs)
    means = sum(n * m.mean(0) for n, m in runs) / total
    errors = np.sqrt(sum(n**2 * m.var(0, ddof=1) / len(m) for n, m in runs)) / total
    ix, iy = np.indices((24, 24))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(
        args.out,
        np.stack([ix, iy, means[0], errors[0], means[1], errors[1]], axis=-1).reshape(
            -1, 6
        ),
        header="ix iy Cdot SE_C Sdot/N SE_S",
    )
