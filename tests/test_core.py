"""Fast offline checks. Run python -m unittest discover -s tests from the root."""

import csv
import sys
import unittest
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import lattice
import cohesion
import common_drive
import independent
import invariants
import move_drive
import numpy as np
import phase_check


def records(name):
    with (ROOT / "results" / (name + ".csv")).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


class DirectChecks(unittest.TestCase):
    def test_boundaries_and_translation_mode(self):
        c = lattice.Case(P=7, Z=10, shift=3)
        for boundary, n_seam in [("open_trim", 7), ("periodic", 10)]:
            K = lattice.real_matrix(c, boundary)
            np.testing.assert_array_equal(K, K.T)
            np.testing.assert_allclose(K.sum(axis=1), 0, atol=1e-13)
            self.assertEqual(np.count_nonzero(K[-10:, :10]), n_seam)
            self.assertEqual(K[-10, 3], -c.lateral)
            self.assertEqual(K[-1, 2], -c.lateral if n_seam == 10 else 0)
            eig = np.linalg.eigvalsh(K)
            self.assertAlmostEqual(eig[0], 0, places=12)
            self.assertGreater(eig[1], 1e-5)

    def test_invalid_geometry(self):
        with self.assertRaises(ValueError):
            lattice.real_matrix(lattice.Case(Z=9, alt=0.1), "periodic")
        with self.assertRaises(ValueError):
            lattice.real_matrix(lattice.Case(shift=60), "open_trim")
        with self.assertRaises(ValueError):
            lattice.real_matrix(lattice.Case(), "unknown")

    def test_dense_cube_against_local_walks(self):
        for boundary, s in product(("open_trim", "periodic"), (2, 3)):
            c = lattice.Case(P=7, Z=12, shift=s, alt=0.1)
            K = lattice.real_matrix(c, boundary)
            other, ids = invariants.stiffness(
                7, 12, s, 0.1, 0.25, boundary == "periodic"
            )
            np.testing.assert_allclose(other, K, atol=1e-14)
            i, j = ids[-1, 6:7], ids[0, 6 + s : 7 + s]
            cube = K @ K @ K
            expected = 0.01 if s == 3 else 0.0
            self.assertAlmostEqual(lattice.moment(c, K), expected, places=12)
            ordinary = cube[ids[2, 6], ids[3, 6]]
            self.assertAlmostEqual(cube[i, j].item() - ordinary, expected, places=12)
            self.assertAlmostEqual(invariants.moments(K, i, j)[2, 0], cube[i, j].item())

    def test_open_parity_requires_matched_contacts(self):
        # At z=2, strand 0 has lost a closing bond, unlike the matched interior pair.
        k, ids = invariants.stiffness(13, 60, 3, 0.1, 0.25, False)
        i, j = ids[-1, 2], ids[0, 5]

        def entry(u, v):
            return np.array([k[u, v], k[u] @ k[v], k[u] @ (k @ k[v])])

        closure = entry(i, j)
        matched = entry(ids[5, 2], ids[6, 2])
        edge = entry(ids[0, 2], ids[1, 2])
        np.testing.assert_allclose(closure - matched, [0, 0, 0.01], atol=1e-13)
        self.assertAlmostEqual((closure - edge)[1], -0.0625, places=12)

    def test_cut_seam_retains_an_indirect_path(self):
        c = lattice.Case(P=7, Z=12, shift=3, seam_factor=0.0, alt=0.2)
        result = cohesion.check(c)
        self.assertEqual(result["components"], 1)
        self.assertAlmostEqual(result["stiffness"], c.lateral * c.Z / (c.P - 1))

    def test_independent_node_order_and_sparse_response(self):
        c = lattice.Case(Z=12, seam_factor=0.25)
        model = independent.OpenNetwork(c.Z, c.seam_factor)
        order = model.nodes.T.ravel()  # Tier-major to strand-major.
        K = lattice.real_matrix(c, "open_trim")
        np.testing.assert_array_equal(model.K.toarray()[np.ix_(order, order)], K)
        force = move_drive.makecols(c)
        np.testing.assert_allclose(model.all[order, 6:], force)
        w = 1.37
        u = np.linalg.solve(K - (w**2 + 1j * w * c.drag) * np.eye(len(K)), force)
        loss, work = move_drive.measures(force, u, w, c.P, c.Z, c.drag)
        q, h, current, checks = model.solve(w, c.drag, detailed=True)
        np.testing.assert_allclose(q[:, 6:], loss, atol=1e-12, rtol=1e-10)
        np.testing.assert_allclose(h[:, 6:], work, atol=1e-12, rtol=1e-10)
        np.testing.assert_allclose(
            h + np.roll(current, 1, axis=0) - current, q, atol=1e-12
        )
        self.assertLess(max(checks.values()), 1e-11)

    def test_periodic_identical_contacts_under_common_drive(self):
        c = lattice.Case(P=9, Z=8)
        rows, stats = common_drive.one(c, "symmetric", "periodic")
        self.assertLess(max(abs(r["delta_pp"]) for r in rows), 1e-10)
        self.assertAlmostEqual(stats["impulse_gap_pp"], 0, places=10)

    def test_cylinder_phase_closure(self):
        self.assertEqual(phase_check.T(13, Fraction(1, 3)), Fraction(-1525679, 1594323))
        result = phase_check.check(7, 12)
        self.assertLess(result["max_eigenvalue_error"], 1e-11)
        self.assertLess(result["max_closure_error"], 1e-11)
        self.assertFalse(result["exact_match"])


class SavedResults(unittest.TestCase):
    def test_clamped_stiffness(self):
        rows = records("cohesion")
        self.assertEqual(len(rows), 72)
        for r in rows:
            p, z, s = (int(r[k]) for k in ("P", "Z", "s"))
            g, strength = float(r["g"]), float(r["r"])
            expected = g * (strength * (z - s) + z / (p - 1))
            self.assertEqual(int(r["components"]), 1)
            self.assertAlmostEqual(float(r["stiffness"]), expected, places=10)
            self.assertLess(float(r["error"]), 1e-10)

    def test_all_195_positions_per_stiffness(self):
        expected = set(product((30, 48, 60, 72, 120), (0.015, 0.03, 0.06), range(13)))
        trials = records("independent")
        for strength in (1.0, 0.25):
            rows = [
                r
                for r in trials
                if r["stage"] == "fixed"
                and r["target"] == "ring_top"
                and float(r["relative_stiffness"]) == strength
                and r["step"] != ""
            ]
            self.assertEqual(len(rows), 195)
            self.assertEqual(
                {(int(r["rows"]), float(r["gamma"]), int(r["step"])) for r in rows},
                expected,
            )
            for r in rows:
                self.assertAlmostEqual(float(r["omega"]), move_drive.W_TOP, places=12)
                self.assertEqual(r["highest_pair"], r["step"])
                self.assertEqual(r["follows_step"], "1")

    def test_independent_balances_and_reciprocity(self):
        rows = records("independent")
        for key in (
            "node_balance_error",
            "relative_total_error",
            "solve_error",
            "point_error",
            "mirror_error",
        ):
            self.assertLess(max(abs(float(r[key])) for r in rows), 2e-10, key)
        for r in rows:
            self.assertAlmostEqual(
                float(r["seam_work"]) - float(r["seam_loss"]),
                float(r["seam_export"]),
                places=10,
            )

    def test_peak_follows_source_and_is_net_export(self):
        rows = [
            r
            for r in records("drive_highlights")
            if r["case"] == "open_trim_full"
            and abs(float(r["omega"]) - move_drive.W_TOP) < 1e-12
        ]
        targets = {(r["drive"], int(r["pair"])): r for r in rows}
        original = targets["same_tier", 12]
        self.assertAlmostEqual(float(original["ratio"]), 4.69859539, places=7)
        self.assertAlmostEqual(float(original["net_import"]), -0.0185348, places=6)
        self.assertAlmostEqual(
            float(targets["step_at_6", 6]["ratio"]), 4.698625, places=6
        )
        self.assertAlmostEqual(
            float(targets["step_at_6", 12]["ratio"]), 0.502276, places=6
        )
        for drive in ("all_steps", "incoherent"):
            self.assertAlmostEqual(float(targets[drive, 12]["ratio"]), 1, delta=5e-6)

    def test_drive_sweep_reconstructs_losses_and_peaks(self):
        rows = records("drive_sweep")
        baseline = []
        for r in rows:
            p = int(r["pair"])
            losses = [float(r[f"Q{i}"]) for i in range(13)]
            pair = losses[p] + losses[(p + 1) % 13]
            self.assertAlmostEqual(sum(losses), float(r["total_power"]), places=10)
            self.assertAlmostEqual(pair, float(r["pair_dissipation"]), places=10)
            self.assertAlmostEqual(
                pair - float(r["pair_external_work"]), float(r["net_import"]), places=10
            )
            if r["case"] == "open_trim_full" and r["drive"] == "same_tier" and p == 12:
                baseline.append(r)
        self.assertEqual(len(baseline), 300)
        relative = max(baseline, key=lambda r: float(r["ratio"]))
        absolute = max(baseline, key=lambda r: float(r["pair_dissipation"]))
        self.assertAlmostEqual(float(relative["omega"]), move_drive.W_TOP, places=10)
        self.assertAlmostEqual(float(absolute["omega"]), 1.75567711, places=7)

    def test_point_swap_and_strand_ratio_are_different(self):
        rows = records("power")
        self.assertLess(max(float(r["point_err"]) for r in rows), 1e-10)
        self.assertLess(max(float(r["max_balance_error"]) for r in rows), 1e-10)
        same = [r for r in rows if int(r["shift"]) == 3 and float(r["ratio"]) == 1]
        self.assertAlmostEqual(
            max(float(r["abs_gap"]) for r in same), 0.21145744, places=7
        )
        for r in rows:
            self.assertAlmostEqual(
                float(r["strand_seam"]), float(r["mirrored"]), places=10
            )

    def test_weak_contact_current_and_missing_bond_control(self):
        fixed = {
            (float(r["ratio"]), float(r["omega"])): r
            for r in records("power")
            if r["idx"] == "extra" and r["shift"] == "3"
        }
        w = independent.FIXED["weak_notch"]
        self.assertAlmostEqual(float(fixed[1, w]["pct_seam"]), 35.89968, places=5)
        self.assertAlmostEqual(float(fixed[0.25, w]["pct_seam"]), 0.85028, places=5)
        self.assertLess(
            float(fixed[0.25, independent.FIXED["reverse_flow"]]["J_seam"]), 0
        )
        self.assertEqual(float(fixed[0, w]["J_seam"]), 0)
        self.assertGreater(float(fixed[0, w]["R"]), 0.01)

    def test_unforced_detector_summary(self):
        gaps = defaultdict(list)
        for r in records("matched_absorption"):
            work, seam, bulk = (float(r[k]) for k in ("work", "Qseam", "Qbulk"))
            self.assertTrue(min(seam, bulk) >= 0 and seam + bulk < work)
            gaps[r["case"], r["boundary"]].append(100 * (seam - bulk) / work)
        summaries = records("matched_checks")
        self.assertEqual(len(gaps), len(summaries))
        for r in summaries:
            series = gaps[r["case"], r["boundary"]]
            self.assertEqual(len(series), 353)
            self.assertAlmostEqual(min(series), float(r["min_gap_pp"]), places=9)
            self.assertAlmostEqual(max(series), float(r["max_gap_pp"]), places=9)
            if r["boundary"] == "periodic" and r["case"].startswith("intact_"):
                self.assertLess(max(map(abs, series)), 1e-9)
                self.assertAlmostEqual(float(r["impulse_gap_pp"]), 0, places=9)

    def test_full_parity_grid(self):
        rows = records("parity")
        self.assertEqual(len(rows), 1944)
        self.assertEqual(sum(int(r["pairs"]) for r in rows), 56160)
        for r in rows:
            gap = 4 * float(r["g"]) * float(r["a"]) ** 2 * (int(r["s"]) % 2)
            for key in ("K3_min", "K3_max", "K3_expected"):
                self.assertAlmostEqual(float(r[key]), gap, places=11)
            self.assertLess(float(r["K1_K2_max_gap"]), 1e-11)

    def test_periodic_phase_grid(self):
        rows = records("phase_check")
        self.assertEqual(sum(int(r["total_modes"]) for r in rows), 8190)
        for r in rows:
            self.assertLess(float(r["max_closure_error"]), 1e-10)
            self.assertLess(float(r["max_eigenvalue_error"]), 1e-10)
            self.assertGreater(float(r["distance"]), 1e-9)
            self.assertEqual(r["exact_match"], "False")

    def test_xue_pair_minima(self):
        rows = records("xue_LJ_pairs")
        self.assertEqual(Counter(r["state"] for r in rows), {"gdp": 58, "gtp": 59})
        for r in rows:
            radius = 2 ** (1 / 6) * float(r["sigma_A"])
            curvature = 72 * float(r["epsilon_kcal_mol"]) / radius**2
            self.assertAlmostEqual(float(r["r_min_A"]), radius, places=10)
            self.assertAlmostEqual(float(r["curvature_at_min_kcal_mol_A2"]), curvature)
            self.assertEqual(r["minimum_inside_cutoff"], str(radius < 25))

    def test_xue_ratios_of_means(self):
        snapshots = records("xue_snapshot_curvatures")
        for state, n, axial, transverse in [
            ("gdp", 288, 0.44053660, 0.49824787),
            ("gtp", 290, 0.44438691, 0.34238772),
        ]:
            frames = [r for r in snapshots if r["state"] == state]
            self.assertEqual([int(r["frame"]) for r in frames], list(range(n)))
            for direction, target in [
                ("along_axis", axial),
                ("transverse_chord", transverse),
            ]:
                seam = sum(float(r[direction + "_seam"]) for r in frames)
                ordinary = sum(float(r[direction + "_ordinary"]) for r in frames)
                self.assertAlmostEqual(seam / ordinary, target, places=7)


if __name__ == "__main__":
    unittest.main()
