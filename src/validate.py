from xue_contacts import frames, tables, inspect, here
import zipfile, sys, numpy as np
from scipy.spatial import cKDTree


def numerical(x, lj, soft):
    # Re-index the pairs in a different order and check two clamped directions
    # by finite differences at fixed membership of the cutoff sphere.
    centers = x.reshape(14, 40, 40, 3).mean(axis=2)
    result = {}
    for p in range(14):
        a = x[p * 1600 : (p + 1) * 1600][120:1440]
        q = (p + 1) % 14
        b = x[q * 1600 : (q + 1) * 1600]
        links = cKDTree(a).sparse_distance_matrix(
            cKDTree(b), 25, output_type="coo_matrix"
        )
        i, j = links.row, links.col
        delta = b[j] - a[i]
        e, s = lj[i % 40 + 1, j % 40 + 1].T
        A, rc = soft[i % 40 + 1, j % 40 + 1].T
        active = links.data < rc

        def energy(d):
            r = np.linalg.norm(d, axis=1)
            h = (s / r) ** 6
            return np.sum(4 * e * (h * h - h)) + np.sum(
                A[active] * (1 + np.cos(np.pi * r[active] / rc[active]))
            )

        chord = centers[q, 3:36] - centers[p, 3:36]
        chord[:, 2] = 0
        chord /= np.linalg.norm(chord, axis=1, keepdims=True)
        for label, v in [
            ("along_axis", np.array([0.0, 0.0, 1.0])),
            ("transverse_chord", chord[i // 40]),
        ]:
            h = 0.0005
            v1 = (
                (energy(delta + v * h) - 2 * energy(delta) + energy(delta - v * h))
                / (h * h)
                / 33
            )
            key = label + ("_seam" if p == 13 else "_ordinary")
            result[key] = result.get(key, 0) + v1 / (1 if p == 13 else 13)
    return result


if __name__ == "__main__":
    with zipfile.ZipFile(sys.argv[1]) as z:
        for state in ["gdp", "gtp"]:
            _, lj, soft = tables(z, state)
            _, _, x = next(frames(z, state))
            observed = inspect(x, lj, soft)
            numeric = numerical(x, lj, soft)
            err = max(abs(observed[k] - numeric[k]) for k in numeric)
            print(state, "first-frame max absolute finite difference error", err)
            assert err < 1e-5
