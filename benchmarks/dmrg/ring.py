"""Finite two-site DMRG for an antiferromagnetic spin-half ring.  J = 1."""

import os
from pathlib import Path
import numpy as np, sys, json, time, tenpy
from tenpy.algorithms.dmrg import TwoSiteDMRGEngine
from tenpy.networks.mps import MPS
from tenpy.models.spins import SpinModel

L = int(sys.argv[1]) if len(sys.argv) > 1 else 256
if L < 8 or L % 2:
    raise SystemExit("expected an even L >= 8")
schedule = (
    [16, 32, 64, 96, 144, 192, 256, 256, 352, 352, 448, 448]
    if L > 32
    else [16, 32, 64, 96, 144, 192, 256, 256]
)
out = Path(os.environ.get("BRVB_RESULTS_DIR", "results"))
out.mkdir(parents=True, exist_ok=True)
t0 = time.time()
model = SpinModel(
    dict(
        S=0.5,
        L=L,
        lattice="Chain",
        bc_MPS="finite",
        bc_x="periodic",
        order="default",
        conserve="Sz",
        Jx=1.0,
        Jy=1.0,
        Jz=1.0,
    )
)
assert not model.lat.bc[0] and np.array_equal(model.lat.order[:, 0], np.arange(L))


def prod(vec):
    return MPS.from_product_state(
        model.lat.mps_sites(), vec, bc="finite", unit_cell_width=L
    )


n = prod(["up", "down"] * (L // 2))
psi = n.add(prod(["down", "up"] * (L // 2)), 2**-0.5, 2**-0.5)
psi.norm = 1.0
opts = dict(
    mixer=False,
    combine=True,
    N_sweeps_check=1,
    diag_method="lanczos",
    trunc_params=dict(chi_max=schedule[0], svd_min=2.0e-13),
    lanczos_params=dict(N_max=36, N_min=3, P_tol=1.0e-10, E_tol=1.0e-12),
    P_tol_to_trunc=0.02,
    E_tol_to_trunc=None,
)
eng = TwoSiteDMRGEngine(psi, model, opts)
eng.pre_run_initialize()
print(
    "TeNPy",
    tenpy.__version__,
    "chi",
    model.H_MPO.chi[:5],
    "time",
    time.time() - t0,
    flush=True,
)
for i, chi in enumerate(schedule, 1):
    eng.trunc_params["chi_max"] = chi
    t = time.time()
    E, psi = eng.run_iteration()
    d = dict(
        sweep=i,
        chi=chi,
        E=float(E),
        eper=float(E / L),
        trunc=float(eng.sweep_stats["max_trunc_err"][-1]),
        S=float(eng.sweep_stats["max_S"][-1]),
        time=time.time() - t,
        total_time=time.time() - t0,
    )
    print(json.dumps(d), flush=True)


def ba_energy(L):
    # Real ground-state rapidities, J=1, no additive shift of H.
    I = np.arange(L // 2) - (L // 2 - 1) / 2.0
    u = np.arcsinh(np.tan(2 * np.pi * I / L)) / np.pi
    for _ in range(25):
        d = u[:, None] - u[None, :]
        f = 2 * L * np.arctan(2 * u) - 2 * np.pi * I - 2 * np.arctan(d).sum(1)
        if abs(f).max() < 2.0e-12:
            break
        g = 2 / (1 + d * d)
        H = np.diag(4 * L / (1 + 4 * u * u) - g.sum(1)) + g
        u -= np.linalg.solve(H, f)
    assert np.max(abs(f)) < 2.0e-12 and max(abs(u + u[::-1])) < 1.0e-12
    return 0.25 - np.sum(0.5 / (u * u + 0.25)) / L


# Translational average on the same state, including the wraparound bond.
psi.canonical_form()
mpo = SpinModel(
    dict(
        S=0.5,
        L=L,
        lattice="Chain",
        bc_MPS="finite",
        bc_x="periodic",
        order="default",
        conserve="Sz",
        Jx=1.0,
        Jy=1.0,
        Jz=1.0,
    )
).H_MPO
e = float(mpo.expectation_value(psi)) / L
print("MPO E/L", e, "t", time.time() - t0, flush=True)
zz = psi.correlation_function("Sz", "Sz", hermitian=True).real
print(
    "zz",
    time.time() - t0,
    "3Szz(pi)",
    (3 * np.fft.fft(zz, axis=-1)[:, L // 2].real * (-1.0) ** np.arange(L)).mean(),
    flush=True,
)
pm = psi.correlation_function("Sp", "Sm", hermitian=True).real
# Off-site <S- S+> is the transpose of <S+ S->; on-site Sx^2+Sy^2=1/2.
xy = 0.5 * (pm + pm.T)
np.fill_diagonal(xy, 0.5)
M = zz + xy


def by_dist(B):
    i = np.arange(L)
    return B[i[:, None], (i[:, None] + i[None, :]) % L]


c = by_dist(M).mean(axis=0)
z = by_dist(zz).mean(axis=0)
assert max(abs(c[1:] - c[:0:-1])) < 5e-12
assert abs(c[1] - e) < 1.0e-9 and np.max(abs(np.diag(M) - 0.75)) < 1.0e-9
sq = np.fft.fft(c).real
szz = np.fft.fft(z).real
assert abs(sq.mean() - 0.75) < 1.0e-10 and min(sq) > -1.0e-9

print("Energy/site MPS and Bethe reference", e, ba_energy(L))
np.savetxt(
    out / f"DMRG_L{L}.csv",
    np.c_[
        np.arange(L // 2 + 1),
        np.arange(L // 2 + 1) * 2 / L,
        c[: L // 2 + 1],
        sq[: L // 2 + 1],
        z[: L // 2 + 1],
        szz[: L // 2 + 1],
    ],
    delimiter=",",
    header="r_or_j,q_over_pi,Cdot,Sdot,Czz,Szz",
    comments="",
)
