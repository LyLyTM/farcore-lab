import math
import unittest
from fractions import Fraction
from itertools import combinations

from farcore.core import (
    boundary_points, candidate_sets, circle_points, circle_ratio,
    convex_hull, cover_sets, dist2, farthest2, greedy_cover, grid_points,
    min_arc_cover, min_cover_bnb, min_cover_bruteforce, min_m_circle,
    query_grid, random_points, rational_circle, witness_lower_bound,
    witness_packing, witness_window_halfwidth, worst_ratio2,
    worst_ratio_grid,
)

F = Fraction


class TestExactBasics(unittest.TestCase):
    def test_dist2_exact(self):
        self.assertEqual(dist2((F(0), F(0)), (F(3, 5), F(4, 5))), F(1))

    def test_corners_need_all_four(self):
        corners = [(F(0), F(0)), (F(0), F(1)), (F(1), F(0)), (F(1), F(1))]
        Q = query_grid(21)
        # 3 goc: truy van tai goc doi dien goc thieu cho ti so^2 = 1/2
        for k in (2, 3):
            best = max(worst_ratio2(corners, list(c), Q)
                       for c in combinations(corners, k))
            self.assertEqual(best, F(1, 2))
        self.assertEqual(worst_ratio2(corners, corners, Q), F(1))
        # 1 goc: truy van tai chinh goc do cho ti so 0
        self.assertEqual(worst_ratio2(corners, corners[:1], Q), F(0))

    def test_grid_with_corners_exact_four(self):
        P = grid_points(11)
        corners = [(F(0), F(0)), (F(0), F(1)), (F(1), F(0)), (F(1), F(1))]
        self.assertEqual(worst_ratio2(P, corners, query_grid(21)), F(1))

    def test_segment_endpoints_exact(self):
        P = [(F(i, 10), F(1)) for i in range(11)]
        C = [(F(0), F(1)), (F(1), F(1))]
        self.assertEqual(worst_ratio2(P, C, query_grid(21)), F(1))

    def test_hull_farthest(self):
        for seed in range(5):
            P = random_points(120, seed)
            H = convex_hull(P)
            for q in query_grid(11):
                self.assertEqual(farthest2(P, q), farthest2(H, q))

    def test_interior_never_unique_farthest(self):
        P = random_points(80, 3)
        H = set(convex_hull(P))
        interior = [p for p in P if p not in H]
        for q in query_grid(15):
            far = farthest2(P, q)
            for p in interior:
                self.assertLess(dist2(p, q), far)


class TestRationalCircle(unittest.TestCase):
    def test_counts_and_unit(self):
        self.assertEqual(len(rational_circle(25)), 36)
        self.assertEqual(len(rational_circle(65)), 92)
        for p in rational_circle(65):
            self.assertEqual(p[0] ** 2 + p[1] ** 2, F(1))

    def test_antipode_present(self):
        P = rational_circle(65)
        S = set(P)
        for p in P:
            self.assertIn((-p[0], -p[1]), S)
            # diem xa nhat tu p la diem doi cuc, khoang cach^2 = 4
            self.assertEqual(farthest2(P, p), F(4))

    def test_cover_sets_are_arcs(self):
        P = rational_circle(65)
        for eps in (F(1, 10), F(1, 50), F(1, 200)):
            for s in cover_sets(P, P, eps):
                starts = [i for i in s if (i - 1) % len(P) not in s]
                self.assertEqual(len(starts), 1)

    def test_arc_dp_matches_bruteforce_small(self):
        P = rational_circle(13)
        self.assertEqual(len(P), 20)
        for eps in (F(1, 5), F(1, 10), F(1, 20)):
            covers = cover_sets(P, P, eps)
            self.assertEqual(len(min_arc_cover(covers, len(P))),
                             len(min_cover_bruteforce(covers, len(P))))

    def test_arc_dp_matches_bnb(self):
        P = rational_circle(25)
        for eps in (F(1, 5), F(1, 10), F(1, 20), F(1, 50)):
            covers = cover_sets(P, P, eps)
            self.assertEqual(len(min_arc_cover(covers, len(P))),
                             len(min_cover_bnb(covers, len(P))))

    def test_min_coreset_values(self):
        P = rational_circle(65)
        expected = {F(1, 5): 3, F(1, 10): 4, F(1, 20): 5, F(1, 50): 8,
                    F(1, 100): 11, F(1, 200): 16, F(1, 500): 24,
                    F(1, 1000): 32}
        for eps, m in expected.items():
            covers = cover_sets(P, P, eps)
            chosen = min_arc_cover(covers, len(P))
            self.assertEqual(len(chosen), m, f"eps={eps}")
            C = [P[i] for i in chosen]
            self.assertGreaterEqual(worst_ratio2(P, C, P), (1 - eps) ** 2)

    def test_greedy_can_lose(self):
        P = rational_circle(65)
        covers = cover_sets(P, P, F(1, 100))
        self.assertEqual(len(min_arc_cover(covers, len(P))), 11)
        self.assertEqual(len(greedy_cover(covers, len(P))), 16)

    def test_witness_packing_lower_bound(self):
        P = rational_circle(65)
        for eps, lb in [(F(1, 20), 4), (F(1, 50), 7), (F(1, 100), 9),
                        (F(1, 200), 16), (F(1, 500), 24)]:
            wit = witness_packing(candidate_sets(P, P, eps))
            self.assertEqual(len(wit), lb, f"eps={eps}")
            opt = len(min_arc_cover(cover_sets(P, P, eps), len(P)))
            self.assertLessEqual(lb, opt)


class TestContinuousCircle(unittest.TestCase):
    def test_ratio_formula_grid(self):
        # P day dac tren duong tron noi tiep, C cach deu m diem:
        # ti so xau nhat tren luoi truy van ~ cos(pi/(2m))
        P = circle_points(240)
        for m in (3, 4, 6, 12):
            C = circle_points(m)
            w, _ = worst_ratio_grid(P, C, nq=101)
            self.assertAlmostEqual(w, circle_ratio(m), delta=2e-3)

    def test_min_m_scaling(self):
        self.assertEqual(min_m_circle(0.01), 12)
        self.assertEqual(min_m_circle(0.001), 36)
        self.assertEqual(min_m_circle(0.0001), 112)
        for eps in (0.05, 0.01, 0.001, 0.0001):
            m = min_m_circle(eps)
            self.assertAlmostEqual(m * math.sqrt(eps),
                                   math.pi / math.sqrt(8), delta=0.15)

    def test_witness_constant_matches_upper(self):
        # can duoi chung nhan va can tren cach deu cung hang so
        # pi/sqrt(8) khi eps -> 0
        for eps in (0.01, 0.001, 0.0001):
            self.assertAlmostEqual(witness_lower_bound(eps) * math.sqrt(eps),
                                   math.pi / math.sqrt(8), delta=0.01)
            self.assertLess(witness_lower_bound(eps), min_m_circle(eps) + 1)

    def test_window_halfwidth(self):
        eps = 0.01
        hw = witness_window_halfwidth(eps)
        # diem lech goc hw khoi doi cuc cho dung ti so 1-eps
        self.assertAlmostEqual(math.cos(hw / 2), 1 - eps, places=12)

    def test_query_domain_gap(self):
        # q chi trong C (m chan): ti so 1; q tren toan duong tron:
        # cos(pi/(2m)) -- han che truy van lam bai toan de gia tao
        m = 12
        C = circle_points(m, cx=0.0, cy=0.0, r=1.0)
        P = circle_points(720, cx=0.0, cy=0.0, r=1.0)
        wr_c = min(max(math.hypot(q[0] - c[0], q[1] - c[1]) for c in C) / 2
                   for q in C)
        self.assertAlmostEqual(wr_c, 1.0, places=12)
        self.assertLess(circle_ratio(m), 0.992)


class TestBoundaryAndRandom(unittest.TestCase):
    def test_boundary_no_corners_best_four(self):
        # 4 diem gan goc nhat (xoay) la coreset 4 diem tot nhat;
        # ti so -> 1 khi off -> 0 nhung khong bao gio bang 1
        for off, lo in [(F(1, 4), 0.92), (F(1, 10), 0.96), (F(1, 100), 0.995)]:
            P = boundary_points(off)
            Q = query_grid(21)
            dmat = [[dist2(p, q) for p in P] for q in Q]
            far = [max(row) for row in dmat]
            best = max(min(max(row[i] for i in c) / far[j]
                           for j, row in enumerate(dmat))
                       for c in combinations(range(len(P)), 4))
            self.assertGreater(math.sqrt(float(best)), lo)
            self.assertLess(best, F(1))

    def test_random_hull_small(self):
        for seed in range(5):
            P = random_points(200, seed)
            self.assertLessEqual(len(convex_hull(P)), 20)

    def test_bnb_matches_bruteforce_random(self):
        P = random_points(30, 11)
        Q = query_grid(9)
        for eps in (F(1, 10), F(1, 20)):
            covers = cover_sets(P, Q, eps)
            self.assertEqual(len(min_cover_bnb(covers, len(Q))),
                             len(min_cover_bruteforce(covers, len(Q))))


if __name__ == "__main__":
    unittest.main()
