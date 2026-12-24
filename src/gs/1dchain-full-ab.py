"""Full positive AB loop-gas and matrix-free, centered quantum SR."""

import argparse
import ctypes
import os
from pathlib import Path
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if not (ROOT / "bin/1dchain-full-ab.so").is_file():
    raise SystemExit("Run make full-ab in the repository root first.")
LIB = ctypes.CDLL(str(ROOT / "bin/1dchain-full-ab.so"))
D = ctypes.POINTER(ctypes.c_double)
I = ctypes.POINTER(ctypes.c_int)
B = ctypes.POINTER(ctypes.c_uint8)
LIB.rvb_full_create.argtypes = [ctypes.c_int, D, ctypes.c_uint64, ctypes.c_int]
LIB.rvb_full_create.restype = ctypes.c_void_p
for fn in (
    LIB.rvb_full_destroy,
    LIB.rvb_full_moments,
    LIB.rvb_full_cross_apply,
    LIB.rvb_full_logweights,
):
    fn.restype = None
LIB.rvb_full_destroy.argtypes = [ctypes.c_void_p]
LIB.rvb_full_sample.argtypes = [
    ctypes.c_void_p,
    ctypes.c_longlong,
    ctypes.c_longlong,
    ctypes.c_int,
    D,
    B,
]
LIB.rvb_full_sample.restype = ctypes.c_int
LIB.rvb_full_acceptance.argtypes = [ctypes.c_void_p]
LIB.rvb_full_acceptance.restype = ctypes.c_double
LIB.rvb_full_cover.argtypes = [ctypes.c_void_p, I, I, D]
LIB.rvb_full_cover.restype = ctypes.c_int
LIB.rvb_full_moments.argtypes = [ctypes.c_int, ctypes.c_longlong, B, D, D, D]
LIB.rvb_full_cross_apply.argtypes = [ctypes.c_int, ctypes.c_longlong, B, D, D, D]
LIB.rvb_full_logweights.argtypes = [ctypes.c_int, ctypes.c_longlong, B, D, D]


def gauge_project(x):
    """Remove row/column rescalings, which multiply every covering equally.

    This is an exact parameter gauge, NOT any spatial-symmetry projection.
    A full M*M log matrix has (M-1)^2 physical gauge-fixed coordinates.
    """
    a = np.asarray(x, dtype=float)
    M = int(round(np.sqrt(a.size)))
    a = a.reshape(M, M)
    return np.ascontiguousarray(
        a - a.mean(0, keepdims=True) - a.mean(1, keepdims=True) + a.mean()
    ).ravel()


def from_radial(L, radial):
    M = L // 2
    d = np.abs(2 * np.arange(M)[:, None] - (2 * np.arange(M)[None, :] + 1))
    d = np.minimum(d, L - d)
    h = np.asarray(radial)[d // 2]
    return gauge_project(np.log(h))


class Chain:
    def __init__(self, L, theta, seed, init):
        if L < 4 or L > 512 or L % 2:
            raise ValueError("invalid ring size")
        self.L = L
        self.M = L // 2
        self.K = self.M**2
        theta = np.asarray(theta, dtype=float).reshape(self.M, self.M)
        h = np.ascontiguousarray(np.exp(theta))
        if not np.all(np.isfinite(h)) or np.any(h <= 0):
            raise ValueError("invalid full matrix")
        self.ptr = LIB.rvb_full_create(L, h.ctypes.data_as(D), seed, init)
        if not self.ptr:
            raise ValueError("native full AB chain creation failed")

    def sample(self, samples, warmup, thin):
        if not self.ptr or samples < 1 or warmup < 0 or thin < 1:
            raise ValueError("invalid sampling parameters")
        e = np.empty(samples)
        covers = np.empty((samples, 2, self.M), dtype=np.uint8)
        code = LIB.rvb_full_sample(
            self.ptr,
            warmup,
            samples,
            thin,
            e.ctypes.data_as(D),
            covers.ctypes.data_as(B),
        )
        if code:
            raise RuntimeError("native sampling failed: %d" % code)
        if not np.all(np.isfinite(e)):
            raise ArithmeticError("nonfinite energy")
        return Bank(e, covers)

    def cover(self, p, q):
        p = np.ascontiguousarray(p, dtype=np.int32)
        q = np.ascontiguousarray(q, dtype=np.int32)
        result = np.empty(2)
        if not self.ptr or p.shape != (self.M,) or q.shape != (self.M,):
            raise ValueError("wrong permutation size")
        if LIB.rvb_full_cover(
            self.ptr, p.ctypes.data_as(I), q.ctypes.data_as(I), result.ctypes.data_as(D)
        ):
            raise ValueError("invalid permutations")
        return result

    @property
    def acceptance(self):
        if not self.ptr:
            raise ValueError("closed sampler")
        return LIB.rvb_full_acceptance(self.ptr)

    def close(self):
        if self.ptr:
            LIB.rvb_full_destroy(self.ptr)
            self.ptr = None


class Bank:
    def __init__(self, e, covers, weights=None):
        self.e = np.ascontiguousarray(e, dtype=float)
        self.covers = np.ascontiguousarray(covers, dtype=np.uint8)
        self.n = len(self.e)
        self.M = self.covers.shape[2]
        self.K = self.M**2
        if (
            self.covers.shape != (self.n, 2, self.M)
            or self.n == 0
            or self.covers.max() >= self.M
        ):
            raise ValueError("invalid permutations")
        self.weights = (
            None if weights is None else np.ascontiguousarray(weights, dtype=float)
        )
        if self.weights is not None:
            assert self.weights.shape == (self.n,) and np.all(self.weights >= 0)
            assert abs(self.weights.sum() - 1) < 1e-12

    @property
    def wp(self):
        return self.weights.ctypes.data_as(D) if self.weights is not None else None

    def moments(self, block_size):
        out = np.empty((4, self.K))
        LIB.rvb_full_moments(
            self.M,
            self.n,
            self.covers.ctypes.data_as(B),
            self.e.ctypes.data_as(D),
            self.wp,
            out.ctypes.data_as(D),
        )
        energy = float(self.e.mean() if self.weights is None else self.weights @ self.e)
        if self.weights is None:
            if self.n % block_size:
                raise ValueError("incomplete statistical block")
            blocks = self.e.reshape(-1, block_size).mean(1)
        else:
            blocks = np.array([energy])
        return dict(
            samples=self.n,
            energy=energy,
            ket=out[0],
            bra=out[1],
            energy_counts=out[2],
            cross_diag=out[3],
            block_energy=blocks,
        )

    def cross_apply(self, v):
        v = np.ascontiguousarray(v, dtype=float)
        out = np.empty(self.K)
        if v.size != self.K:
            raise ValueError("bad vector size")
        LIB.rvb_full_cross_apply(
            self.M,
            self.n,
            self.covers.ctypes.data_as(B),
            self.wp,
            v.ctypes.data_as(D),
            out.ctypes.data_as(D),
        )
        return out

    def logweights(self, delta):
        delta = np.ascontiguousarray(delta, dtype=float)
        out = np.empty(self.n)
        if delta.size != self.K:
            raise ValueError("bad step size")
        LIB.rvb_full_logweights(
            self.M,
            self.n,
            self.covers.ctypes.data_as(B),
            delta.ctypes.data_as(D),
            out.ctypes.data_as(D),
        )
        return out


def pool(records):
    n = sum(r["samples"] for r in records)
    st = {
        k: sum(np.asarray(r[k]) * r["samples"] for r in records) / n
        for k in ["energy", "ket", "bra", "energy_counts", "cross_diag"]
    }
    st["gradient"] = gauge_project(
        st["energy_counts"] - st["energy"] * (st["ket"] + st["bra"])
    )
    st["metric_diag"] = st["cross_diag"] - st["ket"] * st["bra"]
    means = np.array([r["energy"] for r in records])
    blocks = np.concatenate([r["block_energy"] for r in records])
    st["chain_standard_error"] = (
        float(means.std(ddof=1) / np.sqrt(len(means))) if len(means) > 1 else 0.0
    )
    st["block_standard_error"] = (
        float(blocks.std(ddof=1) / np.sqrt(len(blocks))) if len(blocks) > 1 else 0.0
    )
    st["standard_error"] = max(st["chain_standard_error"], st["block_standard_error"])
    st["samples"] = n
    return st


def centered_apply(raw_apply, stats, v):
    v = gauge_project(v)
    mp = stats["ket"]
    mq = stats["bra"]
    out = raw_apply(v) - 0.5 * (mp * np.dot(mq, v) + mq * np.dot(mp, v))
    return gauge_project(out)


def sr_direction(apply_metric, stats, settings):
    """Solve (S + diagonal_shift + damping*I) delta = -learning_rate*g.

    The exact quantum bra-ket covariance is used, never Cov(n_bra+n_ket).
    Sampling can make it indefinite. Increase Tikhonov damping upon negative
    CG curvature or a failed residual check; every final proposal also receives
    fresh independent energy verification in the runner.
    """
    start = time.monotonic()
    g = gauge_project(stats["gradient"])
    gn = np.linalg.norm(g)
    diag = np.maximum(0.0, stats["metric_diag"])
    shift = settings["quantum_diagonal_shift"] * diag
    lam = settings["damping_initial"]
    attempts = []
    maxiter = settings["cg_max_iterations"]
    tol = settings["cg_relative_tolerance"]
    for attempt in range(settings["damping_max_attempts"]):

        def A(v):
            return gauge_project(apply_metric(v) + shift * v + lam * v)

        def P(v):
            return gauge_project(v / (lam + diag + shift))

        x = np.zeros_like(g)
        r = g.copy()
        z = P(r)
        p = z.copy()
        rz = float(r @ z)
        status = "zero_gradient" if gn < 1e-18 else "iteration_limit"
        iterations = 0
        curvature_min = None
        for k in range(maxiter if gn >= 1e-18 else 0):
            ap = A(p)
            curv = float(p @ ap)
            pn = float(p @ p)
            rayleigh = curv / max(pn, 1e-300)
            curvature_min = (
                rayleigh if curvature_min is None else min(curvature_min, rayleigh)
            )
            if not np.isfinite(curv) or curv <= 1e-14 * pn:
                status = "nonpositive_curvature"
                break
            alpha = rz / curv
            x += alpha * p
            r -= alpha * ap
            iterations = k + 1
            if np.linalg.norm(r) <= tol * gn:
                status = "converged"
                break
            z = P(r)
            newrz = float(r @ z)
            if not np.isfinite(newrz) or newrz <= 0:
                status = "invalid_preconditioned_residual"
                break
            p = z + (newrz / rz) * p
            rz = newrz
        relative_residual = float(np.linalg.norm(A(x) - g) / max(gn, 1e-300))
        attempts.append(
            dict(
                damping=lam,
                iterations=iterations,
                status=status,
                relative_residual=relative_residual,
                min_sampled_curvature=curvature_min,
            )
        )
        if status in ["converged", "zero_gradient"] and relative_residual <= max(
            2 * tol, 1e-12
        ):
            delta = gauge_project(-settings["learning_rate"] * x)
            maximum = float(np.max(np.abs(delta), initial=0.0))
            factor = 1.0
            if maximum > settings["trust_max_log_step"]:
                factor = settings["trust_max_log_step"] / maximum
                delta *= factor
            return delta, dict(
                method="matrix_free_quantum_sr_pcg",
                gauge="zero log row and column means",
                regularization="Tikhonov damping plus nonnegative diagonal shift",
                attempts=attempts,
                damping=lam,
                relative_residual=relative_residual,
                unclipped_max_log_step=maximum,
                trust_factor=factor,
                max_log_step=float(np.max(np.abs(delta), initial=0.0)),
                directional_derivative=float(g @ delta),
                wall_seconds=time.monotonic() - start,
            )
        lam *= settings["damping_growth"]
    raise RuntimeError("regularized quantum SR did not converge: " + str(attempts))


def symmetry_diagnostics(theta):
    a = np.asarray(theta).reshape(int(np.sqrt(len(theta))), -1)
    M = len(a)
    d = np.abs(2 * np.arange(M)[:, None] - (2 * np.arange(M)[None, :] + 1))
    d = np.minimum(d, 2 * M - d)
    means = np.zeros_like(a)
    for r in np.unique(d):
        means[d == r] = a[d == r].mean()
    return dict(
        radial_log_rms=float(np.sqrt(np.mean((a - means) ** 2))),
        radial_log_max=float(np.max(np.abs(a - means))),
        row_mean_max=float(np.max(np.abs(a.mean(1)))),
        column_mean_max=float(np.max(np.abs(a.mean(0)))),
    )


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=1)
    parser.add_argument(
        "--samples",
        type=int,
        default=1024,
        help="measurements per independent chain, multiple of 16",
    )
    parser.add_argument("--warmup", type=int, default=1024)
    parser.add_argument(
        "--chains",
        type=int,
        default=4,
        help="even, half used for proposals and half held out",
    )
    parser.add_argument("--seed", type=int, default=18723)
    parser.add_argument(
        "--restart", type=Path, help="128 by 128 matrix of log amplitudes"
    )
    args = parser.parse_args()
    if (
        args.samples < 32
        or args.samples % 16
        or args.steps < 0
        or args.warmup < 0
        or args.seed < 1
        or args.chains < 4
        or args.chains % 2
    ):
        parser.error("check steps, seed, samples, warmup and chain count")
    path = Path(os.environ.get("BRVB_RESULTS_DIR", ROOT / "results"))
    path.mkdir(parents=True, exist_ok=True)
    data = Path(os.environ.get("BRVB_DATA_DIR", ROOT / "data"))
    if args.restart:
        a = np.loadtxt(args.restart)
        if a.shape != (128, 128) or not np.isfinite(a).all():
            parser.error("invalid restart matrix")
        theta = gauge_project(a)
    else:
        source = Path(os.environ.get("BRVB_AMPLITUDES", data / "inputs/S12_h.dat"))
        radial = np.loadtxt(source)
        if (
            radial.shape != (64, 2)
            or not np.array_equal(radial[:, 0], np.arange(1, 128, 2))
            or not np.all(radial[:, 1] > 0)
        ):
            parser.error("invalid radial input")
        theta = from_radial(256, radial[:, 1])
    half = args.chains // 2
    block = args.samples // 16
    settings = dict(
        learning_rate=0.25,
        trust_max_log_step=0.04,
        quantum_diagonal_shift=0.02,
        damping_initial=0.0001,
        damping_growth=4.0,
        damping_max_attempts=10,
        cg_relative_tolerance=0.0002,
        cg_max_iterations=180,
    )

    def sample(state, first, num):
        banks = []
        for c in range(num):
            chain = Chain(256, state, first + c, c % 2)
            try:
                banks.append(chain.sample(args.samples, args.warmup, 2))
            finally:
                chain.close()
        return banks, pool([bank.moments(block) for bank in banks])

    def ess(weights):
        return weights.sum() ** 2 / (weights.size * np.sum(weights**2))

    def export():
        np.savetxt(
            path / "S12_full_ab_log.dat",
            theta.reshape(128, 128),
            header="log h(A,B) in zero row/column mean gauge",
        )

    export()
    with (path / "S12_full_ab_history.dat").open("w") as log:
        print(
            "# step E_hold SE_hold E_trial SE_trial selected_scale accepted damping",
            file=log,
        )
        for it in range(args.steps):
            key = args.seed + it * 2 * args.chains
            banks, train = sample(theta, key, half)
            _, hold = sample(theta, key + half, half)

            def raw(v):
                return sum(bank.cross_apply(v) for bank in banks) / half

            delta, info = sr_direction(
                lambda v: centered_apply(raw, train, v), train, settings
            )
            lw = np.stack([b.logweights(delta) for b in banks])
            energy = np.stack([b.e for b in banks])
            scale, best = 0.0, train["energy"]
            for factor in [1.0, 0.5, 0.25, 0.125]:
                w = np.exp(factor * (lw - lw.max()))
                checks = (ess(w), ess(w.reshape(-1, block).sum(1)), ess(w.sum(1)))
                estimate = np.sum(energy * w) / w.sum()
                if min(checks) >= 0.8 and estimate < best:
                    scale, best = factor, estimate
            accepted = False
            e_trial = se_trial = np.nan
            if scale:
                candidate = gauge_project(theta + scale * delta)
                _, trial = sample(candidate, key + args.chains, args.chains)
                e_trial = trial["energy"]
                se_trial = trial["standard_error"]
                accepted = (
                    e_trial + np.hypot(se_trial, hold["standard_error"])
                    < hold["energy"]
                )
                if accepted:
                    theta = candidate
                    export()
            print(
                it + 1,
                hold["energy"],
                hold["standard_error"],
                e_trial,
                se_trial,
                scale,
                int(accepted),
                info["damping"],
                file=log,
                flush=True,
            )
    print("Final log-amplitude diagnostics", symmetry_diagnostics(theta))


if __name__ == "__main__":
    run()
