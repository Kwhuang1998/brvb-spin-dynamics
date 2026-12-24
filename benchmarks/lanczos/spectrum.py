"""Convert a 288-step Lanczos table to the Fig. 9 longitudinal density."""

import numpy as np


def spectral_density(file):
    d = np.loadtxt(file)
    if d.shape != (289, 2):
        raise ValueError("Expected 288 Lanczos steps")
    norm, energy = d[0]
    diag, off = d[1:].T
    e, v = np.linalg.eigh(np.diag(diag) + np.diag(off[:-1], 1) + np.diag(off[:-1], -1))
    w = norm * v[0] ** 2
    g = np.arange(3142) * 0.001
    y = (
        np.exp(-0.5 * ((g[:, None] - e[None, :]) / 0.05) ** 2)
        @ w
        / (np.sqrt(2 * np.pi) * 0.05)
    )
    return energy, norm, y
