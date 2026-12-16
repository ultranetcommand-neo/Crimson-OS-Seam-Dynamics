"""Seam and far strip under one common drive. Full real-space normal modes."""

from lattice import Case, contacts, write, HERE
from lattice import real_matrix, ios
import numpy as np


def one(c, label, boundary, extra=()):

    K = real_matrix(c, boundary)
    lam, U = np.linalg.eigh(K)
    lam[0] = 0.0
    w = np.arange(1, 351) / 100.0
    if len(extra):
        w = np.r_[w, extra]
    gamma = c.drag
    H = 1 / (lam[None, :] - w[:, None] ** 2 - 1j * gamma * w[:, None])
    L = lam[:, None] + lam[None, :]
    den = 2 * gamma**2 * L + (lam[:, None] - lam[None, :]) ** 2
    F = np.divide(2 * gamma**2 * L, den, out=np.ones_like(L), where=den > 0)
    allresults = []
    for j in contacts(c.P)["bulk"]:
        s1, t1 = ios(c, c.P - 1)
        s2, t2 = ios(c, j)
        src = np.r_[s1, s2]
        assert len(np.unique(np.r_[src, t1, t2])) == 8 * c.Z
        B = U[src].T @ U[src] / len(src)
        # H_n(w) are modal transfer functions. The same 4 flanks drive both readouts.
        work = w / 2 * (H.imag @ B.diagonal())
        total = gamma * w * w / 2 * ((abs(H) ** 2) @ B.diagonal())
        assert abs(total / work - 1).max() < 1e-10

        def target(t):
            R = B * (U[t].T @ U[t])
            Q = gamma * w * w / 2 * np.sum((H @ R) * H.conj(), axis=1).real
            return np.sum(F * R), Q

        a, pa = target(t1)
        b, pb = target(t2)
        assert (pa >= 0).all() and (pb >= 0).all() and ((pa + pb) < total).all()
        allresults.append(np.stack([work, pa, pb, 0 * w + a, 0 * w + b]))
    work, pa, pb, aps, bps = np.mean(allresults, axis=0)
    gap = (pa - pb) / work * 100.0
    if (
        boundary == "periodic"
        and c.seam_factor == 1
        and (c.alt == 0 or c.shift % 2 == 0)
    ):
        assert np.max(abs(gap)) < 1e-9
    rows = [
        dict(
            case=label,
            boundary=boundary,
            omega=x,
            work=y,
            Qseam=a,
            Qbulk=b,
            share_seam_pct=100 * a / y,
            share_bulk_pct=100 * b / y,
            delta_pp=d,
        )
        for x, y, a, b, d in zip(w, work, pa, pb, gap)
    ]
    stats = dict(
        case=label,
        boundary=boundary,
        omega_min_gap=w[gap.argmin()],
        min_gap_pp=gap.min(),
        omega_max_gap=w[gap.argmax()],
        max_gap_pp=gap.max(),
        at_123_pp=gap[122],
        at_150_pp=gap[149],
        impulse_seam_pct=100 * aps[0],
        impulse_bulk_pct=100 * bps[0],
        impulse_gap_pp=100 * (aps[0] - bps[0]),
    )
    return rows, stats


def main():
    from move_drive import W_LOW, W_TOP

    rows, stats = [], []
    for p in (12, 13, 14):
        for label, options in [
            ("intact", {}),
            ("weak", {"seam_factor": 0.25}),
            ("no_shift_weak", {"seam_factor": 0.25, "shift": 0}),
            ("alternation_only", {"alt": 0.1}),
        ]:
            c = Case(P=p, **options)
            for b in ("open_trim", "periodic"):
                trace, summary = one(
                    c, label + "_" + str(p), b, extra=(W_LOW, W_TOP, 2.1885304098577167)
                )
                rows.extend(trace)
                stats.append(summary)
    write("matched_absorption.csv", rows)
    write("matched_checks.csv", stats)
    print("Unforced detectors and global balance passed")


if __name__ == "__main__":
    main()
