"""Open and periodic 13x60 ring tests, one unchanged K for every drive per case.
This is independent of the provided scripts. gamma I damping, exp(-i omega t).
"""

from lattice import Case, write, HERE
from lattice import real_matrix
import numpy as np
import csv

W_LOW = 1.0084797909006846
W_TOP = 2.2382420504464187


def makecols(c):
    P, Z, s = c.P, c.Z, c.shift
    # d=P-1 is the source report. d=6 moves the source discontinuity to (6,7).
    # Advance the source on 0..d by s to satisfy the shifted closure.
    f = np.zeros((P * Z, 2 * P))
    for d in range(P):
        for p in range(P):
            base = p * Z + Z // 2
            f[base + (s if p <= d and d != P - 1 else 0), d] = 1 / np.sqrt(P)
            f[base, P + p] = 1.0
    return f


def model(c, boundary, dimer=False):
    p, z = c.P, c.Z
    K = real_matrix(c, boundary)
    M = np.tile([1, 1.02], p * z // 2) if dimer else np.ones(p * z)
    D = K / np.sqrt(M[:, None] * M[None, :])
    wmax = np.sqrt(np.linalg.eigvalsh(D)[-1])
    return K, M, wmax


def measures(f, u, w, p, z, gamma):
    value = np.asarray(u).reshape(p, z, -1)
    force = f.reshape(p, z, -1)
    loss = 0.5 * w * w * gamma * (abs(value) ** 2).sum(axis=1)
    input_ = 0.5 * w * (force.conj() * value).imag.sum(axis=1)
    rel = abs(loss.sum(0) - input_.sum(0)) / input_.sum(0)
    assert rel.max() < 1e-10
    return loss, input_


def row(p, loss, work, label, omega, drive, pair):
    i = pair
    j = (i + 1) % p
    q = loss[[i, j]].sum()
    b = loss.sum() - q
    inpair = work[[i, j]].sum()
    return dict(
        case=label,
        omega=omega,
        drive=drive,
        pair=i,
        ratio=q / 2 / (b / (p - 2)),
        pair_share_pct=100 * q / loss.sum(),
        total_power=loss.sum(),
        pair_dissipation=q,
        pair_external_work=inpair,
        net_import=q - inpair,
        net_import_pct_of_pair_loss=100 * (q - inpair) / q,
        **{"Q" + str(k): v for k, v in enumerate(loss)}
    )


def solve(c, boundary, label, dimer=False, full=True):
    from scipy.sparse import csc_matrix, diags
    from scipy.sparse.linalg import spsolve

    K, M, wmax = model(c, boundary, dimer)
    p, z, s, gamma = c.P, c.Z, c.shift, c.drag
    f = makecols(c)
    grid = np.linspace(0.02, 1.05 * wmax, 300)
    w_report = np.array([W_LOW, W_TOP])
    grid = [
        v
        for v in grid
        if full and not np.any(np.isclose(v, w_report, rtol=0, atol=1e-12))
    ]
    grid = np.sort(np.r_[grid, w_report])
    if not dimer:
        L, U = np.linalg.eigh(K)
        fu = U.T @ f
    rows = []
    losses = []
    for w in grid:
        if dimer:
            u = spsolve(
                csc_matrix(K) - diags(w * w * M + 1j * gamma * w, format="csc"), f
            )
        else:
            u = U @ (fu / (L[:, None] - w * w - 1j * gamma * w))
        loss, work = measures(f, u, w, p, z, gamma)
        # Direct check of signed net flow INTO the two seam strands.
        # Internal seam current cancels. Outer bonds are 1 -> 0 and P-2 -> P-1.
        v = u.reshape(p, z, -1)
        flow = (
            0.5
            * w
            * c.lateral
            * np.imag(v[1].conj() * v[0] + v[p - 2].conj() * v[p - 1]).sum(0)
        )
        assert np.max(abs(flow - (loss[[0, -1]] - work[[0, -1]]).sum(0))) < 1e-10
        losses.append(loss)
        # Each of the first P normalized columns is a separate coherent trial.
        # Columns P..2P-1 are independent point sources for the incoherent control.
        for drive, dest in [
            ("same_tier", p - 1),
            ("step_at_6", 6),
            ("all_steps", None),
            ("incoherent", None),
        ]:

            def subset(x):
                if dest is not None:
                    return x[:, dest]
                return (x[:, :p] if drive == "all_steps" else x[:, p:]).mean(axis=1)

            for pair in (
                [p - 1, 6] if drive in ("same_tier", "step_at_6") else [p - 1]
            ):
                r = row(p, subset(loss), subset(work), label, w, drive, pair)
                r.update(
                    omega_max=wmax,
                    drive_grid=int(
                        not np.any(np.isclose(w, w_report, rtol=0, atol=1e-12))
                    ),
                )
                rows.append(r)
        if w == W_TOP:
            if label == "open_trim_full":
                for d in range(p):
                    largest = np.argmax(loss[:, d] + np.roll(loss[:, d], -1))
                    assert largest == d
            for d in range(p):
                for pair in (p - 1, d):
                    if d == p - 1:
                        continue
                    rows.append(
                        dict(
                            row(
                                p,
                                loss[:, d],
                                work[:, d],
                                label,
                                w,
                                "step_" + str(d),
                                pair,
                            ),
                            omega_max=wmax,
                            drive_grid=0,
                        )
                    )
    if boundary == "periodic" and c.alt == 0 and c.seam_factor == 1:
        values = np.array(losses)
        for d in range(p - 1):
            assert (
                np.max(
                    abs(np.roll(values[:, :, p - 1], d + 1, axis=1) - values[:, :, d])
                )
                < 1e-10
            )
        assert (
            max(
                abs(r["ratio"] - 1)
                for r in rows
                if r["drive"] in ("all_steps", "incoherent")
            )
            < 1e-10
        )
    return rows


def main():
    from dataclasses import replace

    out = []
    for boundary in ("open_trim", "periodic"):
        c = Case(P=13, Z=60, shift=3, lateral=0.25, drag=0.03)
        for label, opt, dimer, full in [
            ("full", {}, False, True),
            ("soft", dict(seam_factor=0.25), False, True),
            ("dimer", dict(alt=0.1), True, False),
            ("even", dict(shift=2), False, False),
            ("one", dict(shift=1), False, False),
            ("zero", dict(shift=0), False, False),
        ]:
            rows = solve(
                replace(c, **opt), boundary, boundary + "_" + label, dimer, full
            )
            out.extend(rows)
    write("drive_sweep.csv", out)
    small = [
        r
        for r in out
        if not r["drive_grid"]
        and r["drive"] in ("same_tier", "step_at_6", "all_steps", "incoherent")
    ]
    print("Ring response and direct current checks passed")
    write("drive_highlights.csv", small)


if __name__ == "__main__":
    main()
