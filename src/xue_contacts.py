"""Analyze public coefficient tables and archived positions only. No engine is run.
Usage: python xue_contacts.py PATH/long_mt_simulation.zip
Data: Weizhi Xue (2025), Microtubule CGMD v1, CC BY 4.0. DOI 10.5281/zenodo.16995325.
"""

from pathlib import Path
import sys, zipfile, hashlib, csv
import numpy as np
from scipy.spatial import cKDTree

here = Path(__file__).resolve().parents[1] / "results"
here.mkdir(exist_ok=True)


def write(name, rows):
    with (here / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def tables(archive, state):
    raw = archive.read("long_mt_simulation/data/ff_" + state + "_pairs.data").decode()
    lj = np.zeros((41, 41, 2))
    soft = np.zeros_like(lj)
    pairs = []
    for line in raw.splitlines():
        if line.startswith("#"):
            group = line[1:].strip()
        elif line.startswith("pair_coeff"):
            _, i, j, style, e, s = line.split()
            i, j, e, s = int(i), int(j), float(e), float(s)
            assert style in ("soft", "lj/cut")
            arr = lj if style == "lj/cut" else soft
            arr[i, j] = arr[j, i] = e, s
            if style == "lj/cut":
                r = 2 ** (1 / 6) * s
                pairs.append(
                    dict(
                        state=state,
                        group=group,
                        site_i=i,
                        site_j=j,
                        epsilon_kcal_mol=e,
                        sigma_A=s,
                        r_min_A=r,
                        curvature_at_min_kcal_mol_A2=72 * e / r**2,
                        minimum_inside_cutoff=r < 25,
                    )
                )
    assert np.all((lj[1:, 1:, 0] > 0) ^ (soft[1:, 1:, 0] > 0))
    return pairs, lj, soft


def frames(z, state):
    init = (
        z.read("long_mt_simulation/data/" + state + "_mt40.data")
        .decode()
        .split("Atoms # full")[1]
        .split("Bonds")[0]
    )
    atoms = np.loadtxt(init.splitlines())
    assert np.array_equal(atoms[:, 0], np.arange(1, 22401))
    assert np.array_equal(atoms[:, 1], np.repeat(np.arange(1, 561), 40))
    assert np.array_equal(atoms[:, 2], np.tile(np.arange(1, 41), 560))
    with z.open("long_mt_simulation/traj/md_" + state + "_mt40_skip100.lammpstrj") as f:
        n = 0
        while f.readline():
            step = int(f.readline())
            f.readline()
            assert int(f.readline()) == 22400
            f.readline()
            bounds = np.loadtxt([f.readline() for _ in range(3)])
            assert b"id type x y z" in f.readline()
            d = np.loadtxt([f.readline() for _ in range(22400)])
            d = d[d[:, 0].argsort()]
            assert (d[:, 0] == atoms[:, 0]).all() and (d[:, 1] == atoms[:, 2]).all()
            r = d[:, 2:5]
            assert np.all(np.ptp(r, axis=0) < np.diff(bounds, axis=1).ravel() / 2)
            yield n, step, r
            n += 1
        print(state, "frames available", n)


def inspect(r, lj, soft):
    # Count each adjacent strand interface once. Fixed origin layers 4..36 (one-based).
    pos = r.reshape(14, 40, 40, 3).mean(2)
    i, j = cKDTree(r).query_pairs(25, output_type="ndarray").T
    swap = (j // 1600 - i // 1600) == 13
    i, j = np.where(swap, j, i), np.where(swap, i, j)
    layer = i // 40 % 40
    keep = ((j // 1600 - i // 1600) % 14 == 1) & (layer >= 3) & (layer < 36)
    i, j = i[keep], j[keep]
    pair = i // 1600
    layer = layer[keep]
    delta = r[j] - r[i]
    dist = np.linalg.norm(delta, axis=1)
    direction = pos[j // 1600, layer] - pos[pair, layer]
    direction[:, 2] = 0.0
    direction /= np.linalg.norm(direction, axis=1, keepdims=True)
    eps, sigma = lj[i % 40 + 1, j % 40 + 1].T
    amp, rc = soft[i % 40 + 1, j % 40 + 1].T
    h = (sigma / dist) ** 6
    deriv = 24 * eps / dist**2 * (h - 2 * h * h)
    second = 24 * eps / dist**2 * (26 * h * h - 7 * h)
    tau = np.pi / np.where(rc > 0, rc, 1.0)
    deriv += np.where(dist < rc, -amp * tau * np.sin(tau * dist) / dist, 0.0)
    second += np.where(dist < rc, -amp * tau * tau * np.cos(tau * dist), 0.0)

    def group(values):
        per_interface = np.bincount(pair, weights=values, minlength=14) / 33
        return per_interface[13], np.mean(per_interface[:13])

    out = {}
    active = (eps > 0) | (dist < rc)
    seam_links = (pair == 13) & active
    assert set((j[seam_links] // 40 % 40 - layer[seam_links]).tolist()).issubset({1, 2})
    out["active_seam"], out["active_ordinary"] = group(active)
    registry = direction.copy()
    m = pair == 13
    origin = layer[m]
    tip = 0.5 * (pos[0, origin + 1] + pos[0, origin + 2]) - pos[13, origin]
    tip[:, 2] = 0
    registry[m] = tip / np.linalg.norm(tip, axis=1, keepdims=True)
    for label, vec in [
        ("along_axis", np.array([0.0, 0.0, 1.0])),
        ("transverse_chord", direction),
        ("offset_chord", registry),
    ]:
        proj = ((delta * vec).sum(1) / dist) ** 2
        seam, bulk = group(second * proj + deriv * (1 - proj))
        out[label + "_seam"] = seam
        out[label + "_ordinary"] = bulk
    out["seam_LJ_per_layer"], out["bulk_LJ_per_layer"] = group(eps > 0)
    return out


def main():
    path = Path(sys.argv[1])
    with path.open("rb") as f:
        assert (
            hashlib.file_digest(f, "sha256").hexdigest()
            == "1bced539b7cc5720c757c0caaabf605af73e921142523aae24a9e5e3c7418683"
        )
    p = []
    results = []
    with zipfile.ZipFile(path) as z:
        for state in ["gdp", "gtp"]:
            pairs, lj, soft = tables(z, state)
            p.extend(pairs)
            for index, t, r in frames(z, state):
                results.append(
                    dict(state=state, frame=index, step=t, **inspect(r, lj, soft))
                )
    write("xue_LJ_pairs.csv", p)
    write("xue_snapshot_curvatures.csv", results)
    for state in ["gdp", "gtp"]:
        for d in ("along_axis", "transverse_chord"):
            a, b = np.array(
                [
                    [x[d + "_seam"], x[d + "_ordinary"]]
                    for x in results
                    if x["state"] == state
                ]
            ).T
            print(
                state,
                d,
                "n",
                len(a),
                "seam, ordinary, ratio of means",
                a.mean(),
                b.mean(),
                a.mean() / b.mean(),
                "range of ratios",
                min(a / b),
                max(a / b),
            )


if __name__ == "__main__":
    main()
