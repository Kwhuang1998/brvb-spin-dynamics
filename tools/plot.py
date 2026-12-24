"""Redraw the released data. Examples: python3 tools/plot.py 4 9 --format pdf"""

import argparse
import os
from pathlib import Path
import sys

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks" / "lanczos"))
from spectrum import spectral_density

DATA = Path(os.environ.get("BRVB_DATA_DIR", ROOT / "data"))
SPIN = {
    2: "1",
    3: "1",
    4: "1",
    5: "2",
    6: "2",
    7: "1/2",
    8: "1/2",
    10: "3/2",
    11: "3/2",
}
BLUE, ORANGE, VIOLET = "#007d85", "#c84c1b", "#6654b9"
PATH = [0, 1, 2, 2 + 2**-0.5, 2 + 2**0.5]
LABELS = ["Γ", "X", "M", "D", "Γ"]


def read(num, name):
    folder = f"F{num:02d}" if isinstance(num, int) else num
    return np.loadtxt(DATA / folder / f"{name}.dat", ndmin=2, encoding="utf-8")


def panels(n, nrows=1, width=4.5, height=3.25):
    fig, ax = plt.subplots(
        nrows,
        n,
        figsize=(width * n, height * nrows),
        layout="constrained",
        squeeze=False,
    )
    return fig, ax.ravel()


def line(ax, x, y, name, style="-", color=BLUE):
    ax.plot(x, y, style, color=color, lw=1.6, ms=3.6, label=name)


def path_ticks(ax):
    ax.set_xticks(PATH, LABELS)
    ax.set_xlim(PATH[0], PATH[-1])


def gap():
    fig, (ax,) = panels(1, width=6)
    spin, g, approx = read(1, "gap_bulk").T
    line(ax, spin, g, "Bulk SBMFT")
    line(ax, spin, approx, "Asymptotic", "--", ORANGE)
    ax.set(xlabel="$S$", ylabel=r"$\Delta/J$", yscale="log", xticks=[0.5, 1, 1.5, 2])
    return fig


def string_panel(ax, num, limit):
    s = 2 if num == 5 else 1
    v = read(num, "string")
    v = v[v[:, 0] <= limit]
    ax.errorbar(
        v[:, 0], v[:, 1], yerr=v[:, 2], fmt=".-", color=BLUE, label="BRVB", ms=3
    )
    if num == 3:
        line(ax, v[:, 0], v[:, 3], "SBMFT", "--", ORANGE)
    ref = read("benchmarks", f"inf_{2*s}")
    ref = ref[(ref[:, 0] >= 1) & (ref[:, 0] <= limit)]
    line(ax, ref[:, 0], ref[:, 2], "iDMRG", ":", VIOLET)
    angle = r"\pi" if s == 1 else r"\pi/2"
    ax.set(xlabel="$r$ (sites)", ylabel=rf"$O^z(r,{angle})$")


def static(num):
    fig, axes = panels(3 if num == 5 else 2)
    a, b = axes[:2]
    c = read(num, "correlation")[1:]
    sf = read(num, "structure")
    line(a, c[:, 0], c[:, -2], "BRVB")
    line(b, sf[:, 1], sf[:, 2], "BRVB")
    if num != 7:
        line(a, c[:, 0], c[:, -1], "SBMFT", "--", ORANGE)
        line(b, sf[:, 1], sf[:, -1], "SBMFT", "--", ORANGE)
    if num == 7:
        ring = read("benchmarks", "ring")
        r = ring[1:, 0]
        line(a, r, (-1.0) ** r * ring[1:, 2], "DMRG", "--", VIOLET)
        line(b, ring[:, 1], ring[:, 3], "DMRG", "--", VIOLET)
    else:
        twice_spin = {2: 2, 5: 4, 10: 3}[num]
        d = read("benchmarks", f"inf_{twice_spin}")[1:129]
        line(a, d[:, 0], (-1.0) ** d[:, 0] * d[:, 1], "iDMRG", ":", VIOLET)
    a.set(xlabel="$r$ (sites)", ylabel=r"$(-1)^r C(r)$")
    b.set(xlabel=r"$q/\pi$", ylabel="$S(q)$", xlim=(0, 1))
    if num == 5:
        string_panel(axes[2], 5, 128)
    return fig


def spin_one_weight(ax):
    """Fig. 4(d). The onset estimate is independent of the fit interval."""
    raw = read(4, "bright_weights")
    curve = read(4, "Z_curve")
    line(ax, raw[:, 1], raw[:, 11], "Window fraction", "o", VIOLET)
    line(ax, *curve.T, "Screened trend")
    ax.set(xlabel=r"$q/\pi$", ylabel=r"$Z_{0.18}$", xlim=(0, 1))

    # Estimate from the decrease in Z, distinct from the energy crossing.
    qc_over_pi = 0.24
    ax.axvline(qc_over_pi, color=ORANGE, lw=1.15, ls=(0, (4, 3)), zorder=1.5)
    ax.annotate(
        rf"$q_c \simeq {qc_over_pi:.2f}\pi$",
        xy=(qc_over_pi, 0.775),
        xytext=(6, 0),
        textcoords="offset points",
        va="center",
        color=ORANGE,
        fontsize=10,
    )


def maps(num):
    sq = num == 13
    methods = ["BRVB", "SBMFT"] + (["FGRPA"] if num == 8 else [])
    fig, axes = panels(len(methods), 2 if num == 4 else 1, width=4.7, height=3.4)
    for ax, m in zip(axes, methods):
        table = read(num, m + "_grid")
        x = read(num, m + "_path")[:, 3] if sq else np.arange(129) / 128
        norm = mpl.colors.AsinhNorm(linear_width=0.004, vmin=0, vmax=2 if sq else 50)
        image = ax.pcolormesh(
            x,
            table[:, 0],
            table[:, 1:],
            shading="nearest",
            cmap="inferno",
            norm=norm,
            rasterized=True,
        )
        ax.set(
            title={"BRVB": "Bosonic GRPA", "FGRPA": "Fermionic GRPA", "SBMFT": "SBMFT"}[
                m
            ],
            ylabel=r"$\omega/J$",
            ylim=(0, 3.5 if num == 8 else table[-1, 0]),
        )
        if sq:
            path_ticks(ax)
        else:
            ax.set(xlabel=r"$q/\pi$", xlim=(0, 1))
        if num == 8:
            q, low, high = read(8, "edges").T
            ax.plot(q, low, "--", q, high, "--", color="#88e3ff", lw=1)
        if m == "BRVB" and num in (6, 11):
            ax.plot(*read(num, "LSWT").T, "--", color="#88e3ff", lw=1)
        if m == "BRVB" and num == 4:
            t = read(num, "thresholds")
            ax.plot(t[:, 0], t[:, 5], "--", color="#60f4fc", lw=1)
            ax.plot(t[:, 0], t[:, 3], "--", color="#ffbd58", lw=1)
    fig.colorbar(
        image,
        ax=list(axes[: len(methods)]),
        label=r"$J S^{zz}$" if sq else r"$J S^{-+}$",
        extend="max",
        format="%.2g",
        ticks=[0, 0.01, 0.1, 1, 2] if sq else [0, 0.01, 0.1, 1, 10, 50],
    )
    if num == 4:
        a, b = axes[2:]
        dis = read(4, "dispersion")
        line(a, dis[:, 1], dis[:, 2], "Brightest positive pole")
        a.set(xlabel=r"$q/\pi$", ylabel=r"$\omega/J$", xlim=(0, 1))
        spin_one_weight(b)
    return fig


def small_ring():
    fig, axes = panels(2, 4, width=4.6, height=2.15)
    table = read(9, "BRVB_curves")
    for ax, n in zip(axes, range(3, 16, 2)):
        d = table[table[:, 0] == n]
        _, _, ed = spectral_density(DATA / "benchmarks" / f"lanczos_{n}.dat")
        np.testing.assert_allclose(d[:, 2], np.arange(len(ed)) * 0.001, atol=1.0e-10)
        line(ax, d[:, 2], ed, "ED / Lanczos", "-", "#203443")
        line(ax, d[:, 2], d[:, 3], "Two spinons", "--", ORANGE)
        line(ax, d[:, 2], d[:, 4], "Two + four spinons", ":", BLUE)
        ax.set(
            xlim=(0, np.pi),
            xlabel=r"$\omega/J$",
            ylabel=r"$J S^{zz}$",
            title=rf"$q={n}\pi/15$",
        )
    axes[-1].axis("off")
    axes[-1].legend(*axes[0].get_legend_handles_labels(), loc="center")
    return fig


def square_static():
    fig, (a, b, c) = panels(3, width=3.95)
    for dataset, label, ls, color in [
        (12, "BRVB", "o-", BLUE),
        ("benchmarks", "QMC", "--", ORANGE),
    ]:
        r = read(dataset, "correlation" if dataset == 12 else "qmc_corr")
        t = read(dataset, "structure" if dataset == 12 else "qmc_static")
        line(a, r[:, 0], r[:, 1], label, ls, color)
        line(b, t[:, 2], t[:, 3], label, ls, color)
        reduced = np.where(np.isclose(t[:, 2], 2), np.nan, t[:, 3])
        line(c, t[:, 2], 1000 * reduced, label, ls, color)
    a.set(xlabel="$r$ (sites)", ylabel=r"$(-1)^r C(r,0)$")
    b.set_ylabel(r"$S(\mathbf{q})/N$")
    c.set_ylabel(r"$10^3 S(\mathbf{q})/N$  (M omitted)")
    for ax in (b, c):
        path_ticks(ax)
    return fig


def figure(num):
    if num == 1:
        return gap()
    if num in (2, 5, 7, 10):
        return static(num)
    if num == 3:
        fig, axes = panels(2)
        for ax, limit in zip(axes, (16, 128)):
            string_panel(ax, 3, limit)
        return fig
    if num in (4, 6, 8, 11, 13):
        return maps(num)
    if num == 9:
        return small_ring()
    if num == 12:
        return square_static()
    fig, (ax,) = panels(1, width=5.6)
    if num == 14:
        d = read(14, "BRVB_peak")
        line(ax, d[:, 0] / 12, d[:, 8], r"$\sigma=0.10J$", "o-")
        ax.scatter(1, d[d[:, 0] == 12, 8], color=ORANGE, zorder=4)
        ax.set_xticks([0, 1, 2], LABELS[:3])
        ax.set(ylabel=r"$\omega_{\rm peak}/J$", xlim=(0, 2), ylim=(0.85, 2.55))
    else:
        omega, x, d = read(15, "BRVB_XD").T
        line(ax, omega, x, r"$X=(\pi,0)$", "-", ORANGE)
        line(ax, omega, d, r"$D=(\pi/2,\pi/2)$")
        ax.set(xlabel=r"$\omega/J$", ylabel=r"$J S^{zz}$")
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figures", nargs="*", type=int, metavar="N")
    parser.add_argument("--format", choices=("png", "pdf"), default="png")
    args = parser.parse_args()
    if any(n < 1 or n > 15 for n in args.figures):
        parser.error("Use figure numbers 1 to 15.")
    dest = Path(os.environ.get("BRVB_RESULTS_DIR", ROOT / "results")) / "figures"
    dest.mkdir(exist_ok=True, parents=True)
    mpl.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.labelcolor": "#19354a",
            "axes.titleweight": "medium",
            "legend.frameon": False,
            "legend.fontsize": 9,
            "pdf.fonttype": 42,
        }
    )
    for n in args.figures or range(1, 16):
        fig = figure(n)
        if n in SPIN:
            fig.suptitle(rf"$S={SPIN[n]},\quad L=256$")
        for ax in fig.axes:
            if ax.get_legend_handles_labels()[1] and n != 9:
                ax.legend()
                ax.set_axisbelow(True)
                ax.grid(axis="y", color="#e2e8ec", lw=0.7)
        path = dest / f"F{n:02d}.{args.format}"
        fig.savefig(path, dpi=180)
        plt.close(fig)
        print(path)


if __name__ == "__main__":
    main()
