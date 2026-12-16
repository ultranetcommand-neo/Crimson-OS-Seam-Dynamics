"""Draw manuscript figures from the checked CSV tables. No simulation or network."""

from pathlib import Path
import csv
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "manuscript" / "figures"
OUT.mkdir(exist_ok=True)
NAVY = "#112f42"
WINE = "#aa2147"
TEAL = "#007772"
GREY = "#53707d"
PALE = "#c7d7da"
mpl.rcParams.update(
    {
        "font.size": 8,
        "text.color": NAVY,
        "axes.labelcolor": NAVY,
        "xtick.color": GREY,
        "ytick.color": GREY,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": PALE,
        "axes.titlecolor": NAVY,
        "axes.linewidth": 0.7,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
        "axes.titleweight": "bold",
        "axes.titlesize": 9,
        "legend.frameon": False,
        "svg.hashsalt": "seam-power-01",
        "lines.solid_capstyle": "round",
        "font.family": "DejaVu Sans",
    }
)


def rows(name):
    with (ROOT / "results" / name).open() as f:
        return list(csv.DictReader(f))


def save(fig, name):
    fig.savefig(
        OUT / (name + ".svg"),
        bbox_inches="tight",
        pad_inches=0.025,
        metadata={"Date": None},
    )
    plt.close(fig)


def header(ax, s):
    ax.set_title(s, loc="left", pad=8)


def lattice():
    fig, axs = plt.subplots(1, 2, figsize=(6.65, 1.71), gridspec_kw={"wspace": 0.18})
    for panel, ax in enumerate(axs):
        header(ax, ("A   Equal row number", "B   Shifted on strands 0–6")[panel])
        # Draw strand 0 a second time at the right to unwrap the closure.
        for i in range(14):
            ax.plot([i, i], [0, 5], color=PALE, lw=0.72, zorder=-2)
            for t in range(6):
                if i < 12:
                    ax.plot([i, i + 1], [t, t], color=PALE, lw=0.7, zorder=-2)
                if i == 12 and t < 3:
                    ax.plot([i, i + 1], [t, t + 3], color=TEAL, lw=1, zorder=-1)
                active = t == (4 if panel and i % 13 <= 6 else 1)
                ax.scatter(
                    [i],
                    [t],
                    s=24 if active else 4,
                    color=WINE if active else GREY,
                    edgecolors="none",
                )
        m = 6.5 if panel else 12.5
        ax.axvspan(m - 0.37, m + 0.37, color=WINE, alpha=0.12, lw=0, zorder=-3)
        ax.set_xticks([0, 3, 6, 7, 9, 12, 13], ["0", "3", "6", "7", "9", "12", "0′"])
        ax.set_yticks([1, 4], ["30", "33"])
        ax.set_ylim(-0.24, 5.2)
        ax.set_xlim(-0.25, 13.35)
        ax.set_xlabel("Strand index")
        ax.tick_params(length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
    save(fig, "lattice")


def peak():
    tab = [
        r
        for r in rows("drive_highlights.csv")
        if r["case"] == "open_trim_full" and float(r["omega"]) > 2.0
    ]

    def data(label):
        row = next(r for r in tab if r["drive"] == label)
        Q = np.array([float(row["Q" + str(i)]) for i in range(13)])
        return 100 * Q / Q.sum()

    fig, axes = plt.subplots(1, 2, figsize=(6.68, 2.23), gridspec_kw={"wspace": 0.24})
    for k, label in enumerate(["same_tier", "step_at_6"]):
        ax = axes[k]
        header(ax, ["A   Mismatch at 12–0", "B   Mismatch at 6–7"][k])
        ax.bar(
            range(13),
            data(label),
            width=0.78,
            color=[
                WINE if i in [0, 12] else TEAL if i in [6, 7] else "#9bb5bf"
                for i in range(13)
            ],
        )
        ax.axhline(100 / 13, color=NAVY, ls=":", lw=0.9)
        ax.set_ylim(0, 25)
        ax.set_xticks(range(13))
        ax.set_xlabel("Strand index")
        ax.set_yticks([0, 5, 10, 15, 20, 25])
        if k == 0:
            ax.set_ylabel("Share of total loss (%)")
        ax.tick_params(axis="x", labelsize=7.2)
    save(fig, "peak")


def currents():
    tab = rows("power.csv")
    fig, axes = plt.subplots(1, 2, figsize=(6.68, 2.36), gridspec_kw={"wspace": 0.34})
    for a, ax in enumerate(axes):
        header(ax, ["A   Signed closure current", "B   Weak contact, upper band"][a])
        for s, m, col, ls, label in [
            ("3", "1", TEAL, "-", "Full, s = 3"),
            ("3", "0.25", WINE, "-", "Weak, s = 3"),
            ("0", "0.25", NAVY, "--", "Weak, s = 0"),
        ]:
            if (a == 0 and s == "0") or (a == 1 and m == "1"):
                continue
            tr = np.array(
                [
                    [float(r["omega"]), float(r["pct_seam"])]
                    for r in tab
                    if (r["shift"], r["ratio"]) == (s, m) and r["idx"] != "extra"
                ]
            )
            ax.plot(*tr.T, color=col, lw=1.15, ls=ls, label=label)
        ax.axhline(0, color=GREY, lw=0.56)
        ax.set_xlabel("Angular frequency ω")
        if a == 0:
            ax.set_xlim(0, 2.35)
            ax.set_ylim(-34, 69)
            ax.set_ylabel("Net current / input (%)")
            ax.set_xticks([0, 0.5, 1, 1.5, 2])
            ax.legend(ncols=2, fontsize=7, loc="upper center", columnspacing=1.0)
        else:
            ax.set_xlim(1.94, 2.28)
            ax.set_ylim(-0.2, 10.5)
            ax.set_xticks([2.0, 2.1, 2.2])
            ax.axvline(2.1885304098577167, color=GREY, ls=":", lw=1.0)
            ax.legend(ncols=2, fontsize=7, loc="upper center", columnspacing=1.0)
            ax.scatter(
                [2.1885304098577167] * 2, [0.850278, 2.450337], s=15, color=[WINE, NAVY]
            )
    save(fig, "current")


def archive():
    tab = rows("xue_snapshot_curvatures.csv")
    fig, axes = plt.subplots(1, 2, figsize=(6.68, 1.96), gridspec_kw={"wspace": 0.27})
    for i, st in enumerate(("gdp", "gtp")):
        ax = axes[i]
        header(ax, ["A   GDP", "B   GTP"][i])
        seam, ordinary = np.array(
            [
                [float(r["transverse_chord_" + k]) for k in ("seam", "ordinary")]
                for r in tab
                if r["state"] == st
            ]
        ).T
        q = seam / ordinary
        k = 20
        avg = lambda a: np.convolve(a, np.ones(k), "valid")
        ax.plot(q, color="#9db3bd", lw=0.57)
        ax.plot(
            np.arange(k - 1, len(q)),
            avg(seam) / avg(ordinary),
            color=[TEAL, WINE][i],
            lw=1.45,
        )
        ax.set_ylim(0.1, 0.85)
        ax.set_xlim(0, 290)
        ax.set_yticks([0.2, 0.4, 0.6, 0.8])
        ax.set_xlabel("Saved frame index")
        if i == 0:
            ax.set_ylabel("Seam / ordinary")
    save(fig, "curvature")


def arithmetic():
    # A point for each cell in the stated decompositions.
    fig, axes = plt.subplots(
        1,
        2,
        figsize=(6.65, 2.03),
        gridspec_kw={"width_ratios": [1.4, 1], "wspace": 0.12},
    )
    ax = axes[0]
    header(ax, "A   A triangle in two parts")
    for start, stop, color in ((1, 74, NAVY), (74, 113, TEAL)):
        x, y = zip(*[(k, j) for j in range(start, stop) for k in range(j)])
        ax.scatter(x, y, s=0.41, marker="s", c=color, edgecolors="none")
    for y, x, text, color in [
        (46, 48, "Rows 1–73\n2,701 cells", NAVY),
        (92, 94, "Rows 74–112\n3,627 cells", TEAL),
    ]:
        ax.plot([x, x + 8], [y, y], color=color, lw=0.7)
        ax.text(x + 11, y, text, fontsize=8.3, va="center", color=color)
    ax.set(xlim=(-2, 175), ylim=(115, -1), aspect="equal")
    ax = axes[1]
    header(ax, "B   The 338-cell remainder")
    x, y = zip(*[(k, j) for j in range(13) for k in range(13)])
    for x0 in (0, 17):
        ax.scatter(np.array(x) + x0, y, s=9, color=WINE, edgecolors="none")
        ax.text(
            x0 + 6, 15, "13 × 13", ha="center", va="center", fontsize=8.7, color=WINE
        )
    ax.text(14.5, 6, "+", ha="center", va="center", fontsize=11, color=NAVY)
    ax.set(xlim=(-1, 30), ylim=(20, -4), aspect="equal")
    for ax in axes:
        ax.set_axis_off()
    save(fig, "arithmetic")


if __name__ == "__main__":
    arithmetic()
    lattice()
    peak()
    currents()
    archive()
