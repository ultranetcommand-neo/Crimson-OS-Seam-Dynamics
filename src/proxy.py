"""Transverse contact-ratio sensitivity, dimensionless open scalar cylinder.

Run python src/proxy.py. Input is the supplied Xue snapshot-curvature table.
Only the ratio of two transverse projected curvature means is borrowed.
proxy_common.csv holds the ordinary GDP denominator fixed for both proxies.
Its changed GTP numerator/denominator combination is a transfer sensitivity
check. The table uses the same ordinary g as the primary model.
This is a parameter substitution, not a fit to material properties, a model
of hydrolysis, or a conversion of angular frequency to laboratory units.

Each configuration gets its own native 300-point grid. The common band and
fixed-frequency values come from new banded complex linear solves. A positive
J is signed power from strand P-1 into strand 0 for exp(-i omega t).
"""

from pathlib import Path
import csv
import os

for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
from scipy.linalg import eig_banded, solve_banded
from scipy.integrate import simpson
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results"
PLOTS = ROOT / "manuscript" / "figures"
Z, SHIFT, G, DRAG = 60, 3, 0.25, 0.03
REFERENCE = 2.188530409858
BAND = np.linspace(2.10, 2.20, 101)


def ratios(common=False):
    with (TABLES / "xue_snapshot_curvatures.csv").open(encoding="utf-8") as file:
        rows = list(csv.DictReader(file))
    result = {"ordinary": 1.0}
    gdp_bulk = None
    for state in ("gdp", "gtp"):
        values = np.array(
            [
                [float(r["transverse_chord_" + key]) for key in ("seam", "ordinary")]
                for r in rows
                if r["state"] == state
            ]
        )
        if len(values) < 1 or not np.all(np.isfinite(values)):
            raise ValueError("Missing or invalid transverse curvature data")
        if state == "gdp":
            gdp_bulk = values[:, 1].mean()
        divisor = gdp_bulk if common else values[:, 1].mean()
        result[state] = values[:, 0].mean() / divisor
    return result


def assemble(p, a, r):
    """Place one copy of each spring in a real, symmetric band matrix."""
    nodes = np.arange(Z * p).reshape(Z, p)
    i = np.r_[nodes[:-1].ravel(), nodes[:, :-1].ravel(), nodes[:-SHIFT, -1]]
    j = np.r_[nodes[1:].ravel(), nodes[:, 1:].ravel(), nodes[SHIFT:, 0]]
    k = np.r_[
        np.repeat(1 + a * (-1.0) ** np.arange(Z - 1), p),
        np.full(Z * (p - 1), G),
        np.full(Z - SHIFT, G * r),
    ]
    width = int(max(j - i))
    band = np.zeros((2 * width + 1, nodes.size))
    band[width + i - j, j] = -k
    band[width + j - i, i] = -k
    band[width] = np.bincount(np.r_[i, j], np.r_[k, k])
    last = nodes.size - 1
    lam = eig_banded(
        band[width:],
        lower=True,
        eigvals_only=True,
        select="i",
        select_range=(last, last),
    )[0]
    f = np.zeros(nodes.size, dtype=complex)
    f[nodes[Z // 2, -1]] = 1
    return band, width, f, i, j, k, np.sqrt(lam)


def evaluate(network, w):
    matrix, width, force, i, j, k, _ = network
    op = matrix.astype(complex)
    op[width] -= w * w + 1j * DRAG * w
    u = solve_banded((width, width), op, force, check_finite=False)
    work = w / 2 * (force.conj() * u).imag
    loss = DRAG * w * w / 2 * abs(u) ** 2
    flow = w / 2 * k * (u[i].conj() * u[j]).imag
    # Last Z-SHIFT contacts comprise the closure. Verify locally and globally.
    current = flow[-(Z - SHIFT) :].sum()
    net = np.bincount(i, flow, minlength=u.size) - np.bincount(
        j, flow, minlength=u.size
    )
    err = max(abs(work - loss - net))
    pin = work.sum()
    total_err = abs(pin - loss.sum()) / pin
    if not (pin > 0 and err < 1e-10 and total_err < 1e-10):
        raise ArithmeticError(f"Power balance failed at {w}")
    return dict(
        omega=w,
        power_in=pin,
        J_seam=current,
        pct=100 * current / pin,
        max_node_error=err,
        relative_total_error=total_err,
    )


def cases(common=False):
    data, summary = [], []
    for state, ratio in ratios(common).items():
        if common and state != "gtp":
            continue  # Ordinary and GDP were already solved with these parameters.
        for p in (12, 13):
            for a in (0.0, 0.2):
                model = assemble(p, a, ratio)
                top = model[-1]
                meta = dict(
                    P=p,
                    Z=Z,
                    s=SHIFT,
                    g=G,
                    gamma=DRAG,
                    a=a,
                    proxy=state,
                    ratio=ratio,
                    seam_stiffness=G * ratio,
                    omega_max=top,
                )
                native = [] if common else np.linspace(0.02, 1.05 * top, 300)
                values = {}
                for source, grid in (
                    ("native", native),
                    ("band", BAND),
                    ("fixed", [REFERENCE]),
                ):
                    trials = [evaluate(model, w) for w in grid]
                    data.extend(
                        dict(**meta, grid=source, index=t, **v)
                        for t, v in enumerate(trials)
                    )
                    values[source] = np.array([v["pct"] for v in trials])
                y = values["band"]
                span = BAND[-1] - BAND[0]
                avg = simpson(y, x=BAND) / span
                coarse = simpson(y[::2], x=BAND[::2]) / span
                summary.append(
                    dict(
                        **meta,
                        omega_fixed=REFERENCE,
                        fixed_pct=values["fixed"][0],
                        band_lo=BAND[0],
                        band_hi=BAND[-1],
                        band_signed_mean_pct=avg,
                        band_min_pct=y.min(),
                        band_max_pct=y.max(),
                        abs_quadrature_change_pp=abs(avg - coarse),
                    )
                )
    return data, summary


def write(name, rows):
    with (TABLES / name).open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def plot(data):
    navy, wine, teal, grey = "#112f42", "#aa2147", "#007772", "#53707d"
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8,
            "text.color": navy,
            "axes.labelcolor": navy,
            "axes.titlecolor": navy,
            "axes.titlesize": 9,
            "axes.titleweight": "bold",
            "xtick.color": grey,
            "ytick.color": grey,
            "xtick.major.size": 2,
            "ytick.major.size": 2,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#c7d7da",
            "axes.linewidth": 0.7,
            "legend.frameon": False,
            "svg.hashsalt": "proxy-01",
        }
    )
    fig, axes = plt.subplots(1, 2, figsize=(6.65, 2.35), sharey=True)
    fig.subplots_adjust(left=0.095, right=0.985, top=0.83, bottom=0.31, wspace=0.12)
    for ax, p, letter in zip(axes, (12, 13), "AB"):
        ax.set_title(f"{letter}   {p} strands", loc="left", pad=6)
        ax.axvspan(BAND[0], BAND[-1], lw=0, color="#eaf1f2")
        ax.axvline(REFERENCE, ls=":", color=grey, lw=0.85)
        ax.axhline(0, lw=0.5, color=grey)
        for a, style in [(0.0, "-"), (0.2, "--")]:
            for name, color in [("ordinary", navy), ("gdp", teal), ("gtp", wine)]:
                xy = [
                    (r["omega"], r["pct"])
                    for r in data
                    if r["grid"] == "native"
                    and r["P"] == p
                    and r["a"] == a
                    and r["proxy"] == name
                ]
                ax.plot(
                    *zip(*xy),
                    ls=style,
                    color=color,
                    lw=1.15,
                    alpha=0.55 if a == 0 else 1.0,
                )
        ax.set_ylim(-1, 43)
        ax.set_yticks([0, 10, 20, 30, 40])
        ax.set_xlim(2.06, 2.25)
        ax.set_xticks([2.06, 2.10, 2.14, 2.18, 2.22])
        ax.set_xlabel("Angular frequency ω")
    axes[0].set_ylabel("Net current / input (%)")
    from matplotlib.lines import Line2D

    keys = [
        Line2D([], [], color=c, lw=1.3, ls=s, label=t)
        for c, s, t in [
            (navy, "-", "Ordinary"),
            (teal, "-", "GDP proxy"),
            (wine, "-", "GTP proxy"),
            (grey, "-", "a = 0"),
            (grey, "--", "a = 0.2"),
        ]
    ]
    fig.legend(
        handles=keys,
        loc="lower center",
        ncol=5,
        fontsize=7.5,
        handlelength=2.1,
        columnspacing=1.5,
    )
    PLOTS.mkdir(exist_ok=True, parents=True)
    fig.savefig(PLOTS / "proxy.svg", metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    data, summary = cases()
    write("proxy_spectra.csv", data)
    write("proxy_summary.csv", summary)
    extra, changes = cases(common=True)
    same = [row for row in summary if row["proxy"] != "gtp"]
    write(
        "proxy_common.csv",
        [dict(**row, ordinary_reference="gdp") for row in same + changes],
    )
    plot(data)
    data.extend(extra)
    print(f"{len(data)} direct solves, {len(summary) + len(changes)} distinct cases")
    print(
        "Largest local and relative total power errors",
        max(r["max_node_error"] for r in data),
        max(r["relative_total_error"] for r in data),
    )
