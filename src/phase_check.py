"""Run with Python 3 and NumPy. Checks the conditional Chebyshev mapping independently."""

from pathlib import Path
from fractions import Fraction as F
from math import pi, cos
from itertools import product
import csv, os

for v in ["OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"]:
    os.environ[v] = "1"
import numpy as np


def T(p, x):
    u, v = 1, x
    for _ in range(1, p):
        u, v = v, 2 * x * v - u
    return v


def gram(p, z, s, g):
    # Direct periodic stiffness matrix. Do not insert 1/3 or any verse totals.
    K = np.zeros((p * z, p * z))
    for i, j in product(range(p), range(z)):
        a = i * z + j
        for b, h in [
            (i * z + (j + 1) % z, 1.0),
            (((i + 1) % p) * z + (j + (s if i == p - 1 else 0)) % z, g),
        ]:
            K[a, a] += h
            K[b, b] += h
            K[a, b] -= h
            K[b, a] -= h
    return K


def check(p, z, s=3, g=0.25):
    vals = []
    err = []
    modes = []
    for n, m in product(range(z), range(p)):
        q = 2 * pi * n / z
        k = (2 * pi * m + s * q) / p
        x = cos(k)
        err.append(abs(T(p, x) - cos(s * q)))
        vals.append(2 * (1 - cos(q)) + 2 * g * (1 - x))
        modes.append((abs(x - 1 / 3), n, m, x))
    dist, n, m, x = min(modes)
    residual = max(abs(np.linalg.eigvalsh(gram(p, z, s, g)) - np.sort(vals)))
    assert residual < 1e-10 and max(err) < 1e-10
    # A finite periodic phase obeys exp(i k p z) = 1. A rational 2 cos(k)
    # would have to be an integer. Direct rational recurrence gives a second check.
    a = 2 * T(p * z, F(1, 3))
    assert a != 2 and dist > 1e-9
    return dict(
        P=p,
        Z=z,
        shift=s,
        total_modes=p * z,
        chebyshev_at_one_third=str(T(p, F(1, 3))),
        one_closest_cos=x,
        distance=dist,
        n=n,
        m=m,
        max_eigenvalue_error=residual,
        max_closure_error=max(err),
        exact_match=False,
    )


if __name__ == "__main__":
    rows = [check(p, z) for p, z in product([12, 13, 14], [30, 60, 120])]
    print("Total modes:", sum(r["total_modes"] for r in rows))
    print("Max residual:", max(r["max_eigenvalue_error"] for r in rows))
    print("Max closure error:", max(r["max_closure_error"] for r in rows))
    for r in rows:
        print(r["P"], r["Z"], r["one_closest_cos"], r["distance"])
    dest = Path(__file__).resolve().parents[1] / "results"
    dest.mkdir(exist_ok=True)
    with (dest / "phase_check.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
