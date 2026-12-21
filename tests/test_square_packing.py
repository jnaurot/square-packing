import json
import math
import subprocess
import sys
import unittest

from square_packing import pack, repair, verify
from square_packing.constructions import analytic_candidates, best_analytic, grid


class GeometryTests(unittest.TestCase):
    def test_grid_is_valid(self):
        for n in (1, 5, 16, 37):
            p = grid(n)
            res = verify(p.s, p.squares)
            self.assertTrue(res.ok, (n, res))
            self.assertEqual(len(p.squares), n)

    def test_overlap_is_detected_and_repaired(self):
        sq = [[0.5, 0.5, 0.0], [1.2, 0.5, 0.0]]
        self.assertFalse(verify(2.0, sq).ok)
        s2, sq2, lam = repair(2.0, sq)
        self.assertGreater(lam, 1.0)
        self.assertTrue(verify(s2, sq2).ok)

    def test_rotated_overlap(self):
        # 45-degree square at the centre overlaps an axis-aligned one
        sq = [[1.0, 1.0, 0.0], [1.5, 1.0, math.pi / 4]]
        self.assertGreater(verify(3.0, sq).max_penetration, 0.0)


class ConstructionTests(unittest.TestCase):
    def test_gobel_strip(self):
        p = best_analytic(27)
        self.assertEqual(p.method, "gobel_strip")
        self.assertAlmostEqual(p.s, 5.0 + math.sqrt(2) / 2.0, places=12)
        self.assertTrue(verify(p.s, p.squares).ok)

    def test_gobel_square(self):
        p = best_analytic(40)
        self.assertEqual(p.method, "gobel_square")
        self.assertAlmostEqual(p.s, 4.0 + 2.0 * math.sqrt(2), places=12)
        self.assertTrue(verify(p.s, p.squares).ok)

    def test_l_extension(self):
        p = best_analytic(82)
        self.assertAlmostEqual(p.s, 6.0 + 2.5 * math.sqrt(2), places=12)
        self.assertTrue(verify(p.s, p.squares).ok)
        self.assertEqual(len(p.squares), 82)

    def test_all_analytic_candidates_verify(self):
        for n in (5, 10, 26, 27, 38, 40, 65, 82, 101):
            for p in analytic_candidates(n):
                self.assertTrue(verify(p.s, p.squares).ok, (n, p.method))


class SolverTests(unittest.TestCase):
    def test_small_exact_area(self):
        for k in (1, 2, 3, 4, 5):
            sol = pack(k * k)
            self.assertAlmostEqual(sol.side, float(k), places=12)
            self.assertTrue(sol.verified)
            self.assertTrue(sol.optimal)

    def test_five_and_ten(self):
        s5 = pack(5)
        self.assertAlmostEqual(s5.side, 2.0 + math.sqrt(2) / 2.0, places=6)
        self.assertTrue(s5.verified)
        s10 = pack(10)
        self.assertAlmostEqual(s10.side, 3.0 + math.sqrt(2) / 2.0, places=6)
        self.assertTrue(s10.verified)

    def test_published_seed_polish(self):
        for n in (11, 17, 325):
            sol = pack(n, time_limit=1.0)
            self.assertTrue(sol.verified, n)
            self.assertEqual(len(sol.squares), n)
            self.assertIsNotNone(sol.published_side)
            self.assertGreaterEqual(sol.side, sol.published_side - 1e-9)
            self.assertLess(sol.side, sol.published_side + 1e-3)

    def test_pure_python_fallback(self):
        sol = pack(17, time_limit=0.0, use_native=False)
        self.assertTrue(sol.verified)
        self.assertNotIn("L-BFGS", sol.method)

    def test_from_scratch_above_data_range(self):
        sol = pack(1025, use_data=False, time_limit=0.0)
        self.assertTrue(sol.verified)
        self.assertEqual(len(sol.squares), 1025)
        self.assertLessEqual(sol.side, 33.0 + 1e-9)

    def test_cli_json(self):
        out = subprocess.check_output(
            [sys.executable, "-m", "square_packing", "5", "--json"],
            text=True,
        )
        d = json.loads(out)
        self.assertEqual(d["n"], 5)
        self.assertEqual(d["angle_unit"], "degrees")
        self.assertEqual(len(d["squares"]), 5)
        self.assertTrue(d["verified"])
        self.assertAlmostEqual(d["side"], 2.0 + math.sqrt(2) / 2.0, places=6)


class ImprovementTests(unittest.TestCase):
    def test_n962_beats_bundled_published_side(self):
        sol = pack(962, time_limit=0.2)
        self.assertTrue(sol.verified)
        self.assertEqual(len(sol.squares), 962)
        self.assertTrue(sol.to_dict()["beats_bundled_published_side"])
        self.assertLess(sol.side, sol.published_side - 1e-9)
        self.assertAlmostEqual(sol.side, 31.50366760409211, places=12)
        self.assertAlmostEqual(sol.published_side, 31.503667616019744, places=12)

    def test_newer_exact_witness_entries(self):
        for n, side in ((127, 11.798204264378542), (271, 16.94550278044528),
                        (308, 17.993248956823997)):
            sol = pack(n, time_limit=0.2)
            self.assertTrue(sol.verified, n)
            self.assertEqual(len(sol.squares), n)
            self.assertAlmostEqual(sol.side, side, places=12)
            self.assertLess(sol.side, sol.published_side - 1e-9)


if __name__ == "__main__":
    unittest.main()
