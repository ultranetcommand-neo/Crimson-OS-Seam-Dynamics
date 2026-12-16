#!/usr/bin/env python3
"""Independent audit of an open scalar 13-strand harmonic lattice.

Run with Python 3.11+, NumPy and SciPy: python independent.py [output_directory]
The only output file is independent.csv. No archive, repository, or web access
is used. The solver uses axial-major node ordering, an edge incidence matrix
and complex sparse LU. Frequencies are dimensionless, phasors use exp(-i wt).

One CSV row represents one drive (or a named average) at one selected
frequency. Pair i means strands i and (i+1) mod 13. Pair loss ratios divide
mean loss on that pair by mean loss on the other 11 strands. Positive
seam_export is net power OUT of the two strands, from currents through their
outer contacts. Positive J_seam is the current FROM strand 12 TO strand 0.
These are distinct measurements. Columns starting point_ compare separate
unit point loads and are populated only on the point_comparison row. All
fractions are dimensionless fractions, not percentages. Empty cells are
inapplicable. grid300 and grid1197 rows record extrema on nested full grids.
local rows refine around the best fine-grid point within one grid spacing.
Only fixed rows compare different parameters at identical frequencies.
"""

from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path

# Avoid oversubscribing small sparse systems on machines with threaded BLAS.
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.sparse import coo_matrix, diags, eye
from scipy.sparse.linalg import eigsh, splu

P = 13
G = 0.25
FIXED = {
    "ring_top": 2.2382420504464187,
    "ring_low": 1.0084797909006846,
    "weak_notch": 2.1885304098577167,
    "reverse_flow": 0.2298577816,
}
TOL = 2e-10


def require(test, reason):
    """The audit checks must run even under python -O."""
    if not test:
        raise ArithmeticError(reason)


class OpenNetwork:
    def __init__(self, rows: int, strength: float, shift: int = 3):
        self.rows, self.strength, self.shift = rows, strength, shift
        # Site indices increase around a tier before moving to the next tier.
        nodes = np.arange(P * rows).reshape(rows, P)
        left = nodes[:, :-1].ravel()
        right = nodes[:, 1:].ravel()
        # Open ends discard shifted contacts falling outside the cylinder.
        self.i = np.concatenate([left, nodes[: rows - shift, -1], nodes[:-1].ravel()])
        self.j = np.concatenate([right, nodes[shift:, 0], nodes[1:].ravel()])
        self.k = np.repeat(
            [G, G * strength, 1.0], [left.size, rows - shift, (rows - 1) * P]
        )
        ne = self.k.size
        edge = np.arange(ne)
        self.B = coo_matrix(
            (
                np.tile([1.0, -1.0], ne),
                (np.repeat(edge, 2), np.column_stack((self.i, self.j)).ravel()),
            ),
            shape=(ne, nodes.size),
        ).tocsr()
        self.K = (self.B.T @ diags(self.k) @ self.B).tocsc()
        self.I = eye(nodes.size, format="csc")
        require(
            (self.K - self.K.T).nnz == 0 and np.max(abs(self.K.sum(1))) < TOL,
            "Stiffness symmetry or translation check failed",
        )
        require(self.K.diagonal().sum() == 2 * self.k.sum(), "Spring count mismatch")
        # Deterministic, nonsymmetric start for the top normal frequency.
        v0 = np.random.default_rng(9417).normal(size=nodes.size)
        ev, vec = eigsh(self.K, k=1, which="LA", v0=v0, tol=1e-13)
        require(np.linalg.norm(self.K @ vec - ev * vec) < TOL, "Mode residual")
        self.top = np.sqrt(ev[0])
        self.arc = [
            np.flatnonzero((self.i % P == p) & (self.j % P == (p + 1) % P))
            for p in range(P)
        ]
        self.z = rows // 2
        self.nodes = nodes
        # Basic trials: same-tier coherent, point on 12, point on 6,
        # same-tier reverse, axial mirror reverse, and actual bonded reverse.
        self.basic = np.zeros((nodes.size, 6))
        self.basic[nodes[self.z], 0] = 1 / np.sqrt(P)
        self.basic[
            [
                nodes[self.z, 12],
                nodes[self.z, 6],
                nodes[self.z, 0],
                nodes[-1 - self.z, 0],
                nodes[self.z + shift, 0],
            ],
            np.arange(1, 6),
        ] = 1.0
        # 13 positions of a single drive discontinuity, then 13 individual loads.
        # The last position is same-tier excitation. Advance p <= d for d < 12.
        extra = np.zeros((nodes.size, 2 * P))
        for d in range(P):
            levels = self.z + shift * ((np.arange(P) <= d) & (d != 12))
            extra[nodes[levels, np.arange(P)], d] = 1 / np.sqrt(P)
            extra[nodes[self.z, d], P + d] = 1.0
        self.all = np.column_stack((self.basic, extra))
        require(
            np.max(abs(np.sum(self.all**2, axis=0) - 1)) < TOL, "Drive normalization"
        )

    def solve(self, w, drag, detailed=False):
        """Return per-strand losses, work, currents and independent checks."""
        force = self.all if detailed else self.basic
        impedance = self.K - (w * w + 1j * w * drag) * self.I
        u = splu(impedance).solve(force.astype(complex))
        loss = 0.5 * drag * w * w * abs(u) ** 2
        work = 0.5 * w * force * u.imag
        flow = 0.5 * w * self.k[:, None] * (u[self.i].conj() * u[self.j]).imag
        residual = np.max(abs(impedance @ u - force))
        # One balance equation per node, including axial and lateral edges.
        balance = np.max(abs(work - loss - self.B.T @ flow))
        total_error = np.max(abs(work.sum(0) - loss.sum(0)) / loss.sum(0))
        a = self.nodes[self.z, 12]
        point = max(
            abs(u[self.nodes[z, 0], 1] - u[a, col])
            for z, col in [(self.z, 3), (self.z + self.shift, 5)]
        )
        # Reflection reverses both strand and axial order, including open ends.
        mirror = np.max(abs(u[:, 1] - u[::-1, 4]))
        checks = dict(
            solve_error=residual,
            node_balance_error=balance,
            relative_total_error=total_error,
            point_error=point,
            mirror_error=mirror,
        )
        require(
            max(checks.values()) < TOL, f"Balance or symmetry error at {w}: {checks}"
        )
        current = np.array([flow[a].sum(0) for a in self.arc])
        loss = loss.reshape(self.rows, P, -1).sum(0)
        work = work.reshape(self.rows, P, -1).sum(0)
        export = current[0] - current[11]  # 0 -> 1 plus 12 -> 11
        require(
            np.max(abs(export - (work - loss)[[12, 0]].sum(0))) < TOL,
            "Pair boundary current does not balance",
        )
        require(
            abs(loss[0, 1] / loss[12, 1] - loss[12, 4] / loss[0, 4]) < TOL,
            "Reflected strand ratios disagree",
        )
        return loss, work, current, checks


def pair_ratios(loss):
    q = loss + np.roll(loss, -1)
    return (P - 2) * q / (2 * (loss.sum() - q))


def comparison(loss, work, current):
    a, b = loss[0, 1] / loss[12, 1], loss[7, 2] / loss[6, 2]
    rev = loss[12, 3] / loss[0, 3]
    pin, pbulk = work[:, 1].sum(), work[:, 2].sum()
    return dict(
        point_R=a / b,
        point_forward=a,
        point_bulk=b,
        point_same_reverse=rev,
        point_mirror_reverse=loss[12, 4] / loss[0, 4],
        point_reverse_gap=abs(a - rev),
        point_bulk_input=pbulk,
        point_J_bulk=current[6, 2],
        point_seam_fraction=current[12, 1] / pin,
        point_bulk_fraction=current[6, 2] / pbulk,
        point_other_fraction=-current[11, 1] / pin,
    )


def measure(net, w, drag, stage, target, detailed=False, selected=None):
    loss, work, current, checks = net.solve(w, drag, detailed)
    point = comparison(loss, work, current)
    trials = [("same_tier", 12, 0), ("point_comparison", None, 1)]
    if detailed:
        trials += [(f"step_{d}", d, 6 + d) for d in range(12)]
        trials += [
            ("all_steps", None, slice(6, 6 + P)),
            ("incoherent", None, slice(6 + P, 6 + 2 * P)),
        ]
        require(
            np.max(abs(loss[:, 0] - loss[:, 6 + 12])) < TOL, "Duplicate drive mismatch"
        )
    results = []
    for label, d, col in trials:
        if selected and selected != label:
            continue
        # Separate trials are averaged as powers before any division.
        q, h, j = (x[:, col].reshape(P, -1).mean(1) for x in (loss, work, current))
        ratios = pair_ratios(q)
        peak = int(np.argmax(ratios))
        seam_loss, seam_work = q[12] + q[0], h[12] + h[0]
        row = dict(
            stage=stage,
            target=target,
            rows=net.rows,
            gamma=drag,
            shift=net.shift,
            relative_stiffness=net.strength,
            omega=w,
            omega_max=net.top,
            drive=label,
            step=d,
            highest_pair=peak,
            follows_step=int(peak == d) if d is not None else None,
            ratio_12=ratios[12],
            ratio_6=ratios[6],
            ratio_step=ratios[d] if d is not None else None,
            total_input=h.sum(),
            seam_work=seam_work,
            seam_loss=seam_loss,
            seam_export=j[0] - j[11],
            J_seam=j[12],
            **checks,
        )
        if label == "point_comparison":
            row.update(point)
        results.append(row)
    return results


def refine(net):
    """Compare original sampling with 4x finer sampling and a bounded local search."""
    drag = 0.03
    grid = np.linspace(0.02, 1.05 * net.top, 1197)
    metrics = [
        ("ring_max", "same_tier", "ratio_12", -1),
        ("ring_min", "same_tier", "ratio_12", 1),
        ("absolute_loss_max", "same_tier", "seam_loss", -1),
        ("response_min", "point_comparison", "point_R", 1),
        ("reverse_gap_max", "point_comparison", "point_reverse_gap", -1),
    ]
    # Retain sampled extrema, not the 1,197 full field matrices.
    scan = [measure(net, w, drag, "", "") for w in grid]
    out = []
    for target, label, key, sign in metrics:
        values = np.array(
            [sign * pair[int(label == "point_comparison")][key] for pair in scan]
        )
        for stride in [4, 1]:
            j = int(np.argmin(values[::stride])) * stride
            out.extend(
                measure(
                    net,
                    grid[j],
                    drag,
                    f"grid{grid[::stride].size}",
                    target,
                    selected=label,
                )
            )
        if 0 < j < len(grid) - 1:

            def objective(w):
                return sign * measure(net, w, drag, "", "", selected=label)[0][key]

            optimum = minimize_scalar(
                objective,
                bounds=(grid[j - 1], grid[j + 1]),
                method="bounded",
                options={"xatol": 1e-11},
            )
            require(
                optimum.success and optimum.fun <= values[j] + 1e-9, "Local refinement"
            )
            out.extend(measure(net, optimum.x, drag, "local", target, selected=label))
    return out


def audit():
    out = []
    for rows in [60, 30, 48, 72, 120]:
        for strength in [1.0, 0.25]:
            net = OpenNetwork(rows, strength)
            for drag in [0.015, 0.03, 0.06]:
                for target, w in FIXED.items():
                    # Full rotations at the two reference ring frequencies.
                    out.extend(
                        measure(
                            net,
                            w,
                            drag,
                            "fixed",
                            target,
                            detailed=target in ("ring_top", "ring_low"),
                        )
                    )
            if rows == 60:
                out.extend(refine(net))
    for strength, shift in [(0.25, 0), (0.0, 3), (1.0, 0)]:
        net = OpenNetwork(60, strength, shift)
        out.extend(measure(net, FIXED["weak_notch"], 0.03, "fixed", "weak_notch"))
    baseline = [
        r
        for r in out
        if r["stage"] == "fixed"
        and r["target"] == "ring_top"
        and r["rows"] == 60
        and r["gamma"] == 0.03
        and r["relative_stiffness"] == 1
    ]
    moved = [r for r in baseline if r["step"] is not None]
    require(
        len(moved) == 13 and all(r["follows_step"] for r in moved),
        "Baseline rotation result changed",
    )
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path, default=Path.cwd())
    args = parser.parse_args()
    rows = audit()
    args.directory.mkdir(parents=True, exist_ok=True)
    dest = args.directory / "independent.csv"
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with dest.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} rows to {dest}")
    for key in ["node_balance_error", "point_error", "mirror_error"]:
        print(f"Maximum {key} across reported rows = {max(r[key] for r in rows):.3g}")


if __name__ == "__main__":
    main()
