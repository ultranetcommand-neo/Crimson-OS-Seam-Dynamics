"""Measure signed contact power and compare point, strand, and mirrored swaps."""

from lattice import Case, write
from lattice import real_matrix
from move_drive import W_TOP, W_LOW
import numpy as np


def evaluate(s, ratio):
    c = Case(lateral=0.25, shift=s, seam_factor=ratio, drag=0.03)
    p, z = c.P, c.Z
    K = real_matrix(c, "open_trim")
    lam, U = np.linalg.eigh(K)
    mid = z // 2
    f = np.zeros((p * z, 4))
    f[[(p - 1) * z + mid, 6 * z + mid, mid, z - 1 - mid], range(4)] = 1.0
    weights = U.T @ f
    grid = np.linspace(0.02, 1.05 * np.sqrt(lam.max()), 300)
    special = [2.1885304098577167, 0.2298577816, W_TOP, W_LOW]
    rows = []
    for idx, w in enumerate([*grid, *special]):
        x = U @ (weights / (lam[:, None] - w * w - 1j * w * c.drag))
        inpower = w / 2 * (f * x.imag).sum(0)
        v = x.reshape(p, z, 4)
        loss = c.drag * w * w / 2 * (abs(v) ** 2).sum(axis=1)
        J = np.empty_like(loss)
        J[:-1] = 0.5 * w * c.lateral * (v[:-1].conj() * v[1:]).imag.sum(axis=1)
        J[-1] = (
            0.5
            * w
            * c.lateral
            * ratio
            * (v[-1, : z - s].conj() * v[0, s:]).imag.sum(axis=0)
        )
        direct = (w / 2 * f * x.imag).reshape(p, z, 4).sum(1)
        err = np.max(abs(direct + np.roll(J, 1, axis=0) - J - loss))
        assert err < 1e-10
        t = loss[0, 0] / loss[-1, 0]
        reverse = loss[-1, 2] / loss[0, 2]
        mirrored = loss[-1, 3] / loss[0, 3]
        point_err = abs(v[0, mid, 0] - v[-1, mid, 2])
        assert max(abs(t - mirrored), point_err) < 1e-10
        tb = loss[7, 1] / loss[6, 1]
        rows.append(
            dict(
                shift=s,
                ratio=ratio,
                idx=(idx if idx < 300 else "extra"),
                omega=w,
                strand_seam=t,
                strand_bulk=tb,
                R=t / tb,
                power_seam_in=inpower[0],
                power_bulk_in=inpower[1],
                J_seam=J[-1, 0],
                J_bulk=J[6, 1],
                J_other_neighbor=-J[-2, 0],
                pct_seam=100 * J[-1, 0] / inpower[0],
                pct_bulk=100 * J[6, 1] / inpower[1],
                pct_other=-100 * J[-2, 0] / inpower[0],
                point_err=point_err,
                reverse=reverse,
                abs_gap=abs(t - reverse),
                mirrored=mirrored,
                max_balance_error=err,
            )
        )
    return rows


def main():
    out = []
    for s, r in [(3, 1), (3, 0.25), (0, 0.25), (0, 1), (3, 0)]:
        rows = evaluate(s, r)
        out.extend(rows)
    print("Point response and local power checks passed")
    write("power.csv", out)


if __name__ == "__main__":
    main()
