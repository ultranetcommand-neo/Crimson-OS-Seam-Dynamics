"""Check a local stiffness identity and a global twist in scalar cylinders.

Run `python invariants.py DEST` to write DEST/parity.csv. The local gap is
the entry at a bonded closure pair minus that at an ordinary lateral pair.
Take P >= 5, even Z, unit masses, axial springs 1 + (-1)^z a, lateral g.
Away from ends, K = (2 + 2g) I - W for weighted adjacency W. In K^3 all
terms agree except two walks in -W^3 that step axially, cross and return.
Their positive weights sum to g[(1+a)^2 + (1-a)^2] for aligned rows and
2g(1-a^2) for opposite parities. Thus the gap is 4ga^2 for odd shift s
and zero for even s. This stiffness moment has no thermal units.

With periodic ends a one-strand translation advances z by s on wrapping.
For uniform springs this preserves every edge, yet P translations advance
the axial phase by q*s. A plane wave needs P*theta = q*s modulo 2*pi.
The q=0 sector ignores s, while the q=2*pi/Z branch can distinguish even
shifts too. This separates global winding from local bond contrast.
"""

import argparse
import csv
from itertools import product
from pathlib import Path

import numpy as np


def stiffness(p, z, s, a, g, periodic):
    """Assemble unit-mass K directly from each spring once."""
    K = np.zeros((p * z, p * z))
    ids = np.arange(p * z).reshape(p, z)

    def connect(i, j, w):
        K[i, i] += w
        K[j, j] += w
        K[i, j] -= w
        K[j, i] -= w

    r = np.arange(z if periodic else z - 1)
    connect(ids[:, r], ids[:, (r + 1) % z], 1 + (-1) ** r * a)
    connect(ids[:-1], ids[1:], g)
    r = np.arange(z)
    if not periodic:
        r = r[(r + s >= 0) & (r + s < z)]
    connect(ids[-1, r], ids[0, (r + s) % z], g)
    return K, ids


def moments(K, i, j):
    """Evaluate just the requested entries of K, K^2 and K^3."""
    left, right = K[i], K[j]
    # Each interior row has four neighbors and a diagonal entry. Keep only
    # those indices in the two sums K^3[i,j] = sum K[i,x] K[x,y] K[y,j].
    x = np.nonzero(left)[1].reshape(len(i), 5)
    y = np.nonzero(right)[1].reshape(len(j), 5)
    mid = K[x[:, :, None], y[:, None, :]]
    cube = np.einsum("rx,rxy,ry->r", K[i[:, None], x], mid, K[j[:, None], y])
    return np.array([K[i, j], (left * right).sum(1), cube])


def check(boundary, p, z, s, a, g):
    periodic = boundary == "periodic"
    K, ids = stiffness(p, z, s, a, g, periodic)
    r = np.arange(z)
    if not periodic:  # Both endpoints are at least two tiers from an end.
        r = r[(2 <= r) & (r < z - 2) & (2 <= r + s) & (r + s < z - 2)]
    seam = moments(K, ids[-1, r], ids[0, (r + s) % z])
    bulk = moments(K, ids[p // 2 - 1, r], ids[p // 2, r])
    gap = seam - bulk
    expected = 4 * g * a**2 * (s % 2)
    error = np.max(abs(gap[2] - expected))
    lower = np.max(abs(gap[:2]))
    checks = [error, lower]
    screw = eigenvalue = residual = ""
    if periodic:
        perm = np.roll(ids, -1, axis=0)
        perm[-1] = np.roll(ids[0], -s)
        # Compare all spring weights before and after the screw permutation.
        i, j = np.nonzero(K)
        screw = np.max(abs(K[perm.flat[i], perm.flat[j]] - K[i, j]))
        checks.append(abs(screw - 2 * abs(a) * (s % 2)))
        if a == 0:
            residual = 0.0
            for q in (0.0, 2 * np.pi / z):
                theta = q * s / p
                v = np.exp(1j * (theta * (ids // z) + q * (ids % z))).ravel()
                eigenvalue = 4 * (np.sin(q / 2) ** 2 + g * np.sin(theta / 2) ** 2)
                Kv = np.einsum("ij,j->i", K, v)
                residual = max(residual, np.max(abs(Kv - eigenvalue * v)))
            checks.append(residual)
    if not np.all(np.asarray(checks) < 1e-11):
        raise AssertionError((boundary, p, z, s, a, g, checks))
    return dict(
        boundary=boundary,
        P=p,
        Z=z,
        s=s,
        a=a,
        g=g,
        pairs=len(r),
        K3_expected=expected,
        K3_min=gap[2].min(),
        K3_max=gap[2].max(),
        K3_max_error=error,
        K1_K2_max_gap=lower,
        screw_max_gap=screw,
        uniform_q1_lambda=eigenvalue,
        uniform_wave_max_error=residual,
    )


def main():
    parser = argparse.ArgumentParser(description="Check the local K^3 parity law.")
    parser.add_argument("dest", type=Path)
    dest = parser.parse_args().dest
    sizes = [(p, 24) for p in (5, 8, 11, 12, 13, 14, 17)] + [(12, 60), (13, 60)]
    cases = product(
        ("open", "periodic"),
        sizes,
        range(-4, 5),
        (-0.2, 0.0, 0.1, 0.2),
        (0.125, 0.25, 1.0),
    )
    rows = [check(b, p, z, s, a, g) for b, (p, z), s, a, g in cases]
    dest.mkdir(parents=True, exist_ok=True)
    with (dest / "parity.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(
        f"PASS: {len(rows)} lattices, {sum(r['pairs'] for r in rows)} comparisons, "
        f"max K^3 error {max(r['K3_max_error'] for r in rows):.3g}"
    )


if __name__ == "__main__":
    main()
