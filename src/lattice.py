"""Dimensionless harmonic seam test. Execute with Python 3.10+ and NumPy 2.x."""

from pathlib import Path
import os

for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"
from dataclasses import dataclass, replace
import csv
import numpy as np

HERE = Path(__file__).resolve().parents[1] / "results"
HERE.mkdir(exist_ok=True)


@dataclass(frozen=True)
class Case:
    P: int = 13
    Z: int = 60
    shift: int = 3
    alt: float = 0.0
    lateral: float = 0.25
    seam_factor: float = 1.0
    drag: float = 0.03


def write(name, rows):
    with (HERE / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def contacts(p):
    # seam index = last strand. Opposite reference is averaged over tied contacts.
    return {"seam": [p - 1], "bulk": sorted({p // 2 - 1, (p - 1) // 2})}


def real_matrix(c, boundary="periodic"):
    if boundary not in ("open_trim", "periodic"):
        raise ValueError("Unexpected boundary")
    if not (
        c.P >= 5
        and c.Z >= 6
        and 0 <= c.shift < c.Z
        and abs(c.alt) < 1
        and c.lateral > 0
        and c.seam_factor >= 0
        and c.drag > 0
    ):
        raise ValueError("Invalid lattice parameters")
    if c.alt and boundary == "periodic" and c.Z % 2:
        raise ValueError("Periodic alternation requires even Z")
    p, z = c.P, c.Z
    K = np.zeros((p * z, p * z))

    def edge(i, j, g):
        K[i, i] += g
        K[j, j] += g
        K[i, j] -= g
        K[j, i] -= g

    for a in range(p):
        for t in range(z):
            if t < z - 1 or boundary == "periodic":
                edge(a * z + t, a * z + (t + 1) % z, 1 + c.alt * (-1) ** t)
            if a < p - 1:
                edge(a * z + t, (a + 1) * z + t, c.lateral)
            elif t + c.shift < z or boundary != "open_trim":
                edge(a * z + t, (t + c.shift) % z, c.lateral * c.seam_factor)
    assert np.max(np.abs(K.sum(1))) < 1e-12
    return K


def moment(c, K):
    """Third stiffness moment at a bonded pair. Check one pair away from open ends."""
    z, p = c.Z, c.P

    def m3(a):
        i = a * z + z // 2
        j = ((a + 1) % p) * z + z // 2 + (c.shift if a == p - 1 else 0)
        return K[i] @ (K @ K[j])

    return m3(p - 1) - m3(p // 2 - 1)


def ios(c, i):
    P, Z = c.P, c.Z

    def inds(a, b):
        return np.r_[a * Z : (a + 1) * Z, b * Z : (b + 1) * Z]

    return inds((i - 1) % P, (i + 2) % P), inds(i, (i + 1) % P)
