"""Clamped opening across the full last and first strands of an open cylinder."""

from itertools import product
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import spsolve
from scipy.sparse.csgraph import connected_components
from lattice import Case, real_matrix, write


def check(c):
    p, z, s, r, g = c.P, c.Z, c.shift, c.seam_factor, c.lateral
    K = csr_matrix(real_matrix(c, "open_trim"))
    nodes = np.arange(p * z).reshape(p, z)
    free = nodes[1:-1].ravel()
    x = np.zeros(p * z)
    x[nodes[-1]] = 1.0
    x[free] = spsolve(K[free][:, free], -(K @ x)[free])
    force = K @ x
    measured = force[nodes[-1]].sum()
    expected = g * (r * (z - s) + z / (p - 1))
    error = max(
        abs(measured - expected), abs(x @ force - expected), np.max(abs(force[free]))
    )
    count = connected_components(K, directed=False, return_labels=False)
    assert count == 1 and error < 1e-10
    return dict(
        P=p,
        Z=z,
        s=s,
        a=c.alt,
        g=g,
        r=r,
        components=count,
        stiffness=measured,
        predicted=expected,
        relative_to_intact=measured / (g * ((z - s) + z / (p - 1))),
        error=error,
    )


if __name__ == "__main__":
    rows = [
        check(Case(P=p, Z=z, shift=s, alt=a, seam_factor=r))
        for p, z, s, a, r in product(
            [12, 13, 14], [30, 60], [0, 3], [0, 0.2], [0, 0.25, 1]
        )
    ]
    write("cohesion.csv", rows)
    print(
        len(rows),
        "clamped stiffness checks. Maximum error",
        max(x["error"] for x in rows),
    )
