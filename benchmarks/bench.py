"""8 bang benchmark farcore-lab. Chay: python3 -m benchmarks.bench"""

import math
import time
from fractions import Fraction as F
from itertools import combinations

from farcore.core import (
    boundary_points, candidate_sets, circle_points, circle_ratio,
    convex_hull, cover_sets, dist2, greedy_cover, grid_points,
    min_arc_cover, min_cover_bnb, min_m_circle, query_grid, random_points,
    rational_circle, witness_lower_bound, witness_packing, worst_ratio2,
    worst_ratio_grid,
)


def table1_continuous_scaling():
    print("== 1. Duong tron lien tuc: m(eps) cach deu vs can duoi chung nhan ==")
    print(f"{'eps':>8} {'m':>5} {'m*sqrt(eps)':>12} {'LB chung nhan':>14} "
          f"{'pi/sqrt(8eps)':>14} {'eps^-2 cu':>12}")
    for eps in (0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001, 0.0005, 0.0001):
        m = min_m_circle(eps)
        print(f"{eps:>8} {m:>5} {m * math.sqrt(eps):>12.3f} "
              f"{witness_lower_bound(eps):>14.2f} "
              f"{math.pi / math.sqrt(8 * eps):>14.2f} {eps ** -2:>12.0f}")
    # do doc log-log
    xs = [math.log(e) for e in (0.01, 0.001, 0.0001)]
    ys = [math.log(min_m_circle(e)) for e in (0.01, 0.001, 0.0001)]
    slope = (ys[-1] - ys[0]) / (xs[-1] - xs[0])
    print(f"do doc log m / log eps (eps 1e-2..1e-4): {slope:.3f} (ly thuyet -0.5)")


def table2_rational_circle_exact():
    print("\n== 2. Duong tron huu ti c<=65 (N=92), truy van = P, chinh xac ==")
    P = rational_circle(65)
    print(f"{'eps':>8} {'min':>4} {'greedy':>7} {'packing LB':>11} "
          f"{'cover size':>11} {'worst ratio':>12} {'m*sqrt(eps)':>12}")
    for eps in (F(1, 5), F(1, 10), F(1, 20), F(1, 50), F(1, 100),
                F(1, 200), F(1, 500), F(1, 1000)):
        covers = cover_sets(P, P, eps)
        chosen = min_arc_cover(covers, len(P))
        gr = greedy_cover(covers, len(P))
        lb = len(witness_packing(candidate_sets(P, P, eps)))
        C = [P[i] for i in chosen]
        wr = math.sqrt(float(worst_ratio2(P, C, P)))
        print(f"{float(eps):>8} {len(chosen):>4} {len(gr):>7} {lb:>11} "
              f"{min(len(c) for c in covers):>5}-{max(len(c) for c in covers):<5} "
              f"{wr:>12.6f} {len(chosen) * math.sqrt(float(eps)):>12.3f}")


def table3_finite_p_artifact():
    print("\n== 3. Hieu ung P huu han: c<=25 (N=36) vs c<=65 (N=92) ==")
    for cmax in (25, 65):
        P = rational_circle(cmax)
        row = []
        for eps in (F(1, 20), F(1, 50), F(1, 100), F(1, 200), F(1, 500)):
            covers = cover_sets(P, P, eps)
            m = len(min_arc_cover(covers, len(P)))
            row.append(f"eps={float(eps)}: min={m} cover={min(len(c) for c in covers)}"
                       f"-{max(len(c) for c in covers)}")
        print(f"c<={cmax} N={len(P)} | " + " | ".join(row))


def table4_shapes_exact():
    print("\n== 4. Hinh dang quyet dinh: goc / doan / luoi / bien khong goc ==")
    corners = [(F(0), F(0)), (F(0), F(1)), (F(1), F(0)), (F(1), F(1))]
    Q = query_grid(21)
    for k in (1, 2, 3, 4):
        best = max(worst_ratio2(corners, list(c), Q)
                   for c in combinations(corners, k))
        print(f"P=4 goc, |C|={k}: ti so xau nhat tot nhat = "
              f"{math.sqrt(float(best)):.6f} (binh phuong {best})")
    seg = [(F(i, 10), F(1)) for i in range(11)]
    print(f"P=doan tren, C=2 dau mut: ti so = "
          f"{math.sqrt(float(worst_ratio2(seg, [seg[0], seg[-1]], Q))):.6f}")
    grid = grid_points(11)
    print(f"P=luoi 11x11, C=4 goc: ti so = "
          f"{math.sqrt(float(worst_ratio2(grid, corners, Q))):.6f}")
    for off in (F(1, 4), F(1, 10), F(1, 20), F(1, 100)):
        P = boundary_points(off)
        dmat = [[dist2(p, q) for p in P] for q in Q]
        far = [max(row) for row in dmat]
        best = max(min(max(row[i] for i in c) / far[j]
                       for j, row in enumerate(dmat))
                   for c in combinations(range(len(P)), 4))
        print(f"P=bien 12 diem khong goc off={float(off)}: |C|=4 tot nhat "
              f"ti so = {math.sqrt(float(best)):.6f}")


def table5_random_hull():
    print("\n== 5. Diem ngau nhien trong vuong: bao loi + coreset chinh xac ==")
    print("(truy van luoi 21x21; ung vien chi dinh bao loi)")
    Q = query_grid(21)
    for seed in range(5):
        P = random_points(200, seed)
        H = convex_hull(P)
        cells = []
        for eps in (F(1, 20), F(1, 50), F(1, 100), F(1, 200)):
            covers = cover_sets(H, Q, eps)
            mc = min_cover_bnb(covers, len(Q))
            gr = greedy_cover(covers, len(Q))
            cells.append(f"eps={float(eps)}: min={len(mc)} greedy={len(gr)}")
        print(f"seed={seed} |P|=200 |hull|={len(H)} | " + " | ".join(cells))


def table6_query_domain():
    print("\n== 6. Mien truy van lam dep gia tao the nao (m cach deu) ==")
    print(f"{'m':>4} {'q trong C':>10} {'q trong P60':>12} "
          f"{'q duong tron':>13} {'q luoi vuong':>13}")
    P60 = circle_points(60, cx=0.0, cy=0.0, r=1.0)
    Pdense = circle_points(360)
    for m in (4, 6, 8, 12, 20):
        C = circle_points(m, cx=0.0, cy=0.0, r=1.0)
        wr_c = min(max(math.hypot(q[0] - c[0], q[1] - c[1]) for c in C) / 2
                   for q in C)
        wr_p = min(max(math.hypot(q[0] - c[0], q[1] - c[1]) for c in C) / 2
                   for q in P60)
        w_grid, _ = worst_ratio_grid(Pdense, circle_points(m), nq=121)
        print(f"{m:>4} {wr_c:>10.6f} {wr_p:>12.6f} {circle_ratio(m):>13.6f} "
              f"{w_grid:>13.6f}")


def table7_arcs():
    print("\n== 7. Cung tron: phan cung cang nho cang de (truy van luoi vuong) ==")
    def arc(a1, n=181):
        return [(0.5 + 0.5 * math.cos(a1 * i / (n - 1)),
                 0.5 + 0.5 * math.sin(a1 * i / (n - 1))) for i in range(n)]
    shapes = [("tron day", circle_points(360), None),
              ("3/4 tron", arc(3 * math.pi / 2), 3 * math.pi / 2),
              ("nua tron", arc(math.pi), math.pi),
              ("1/4 tron", arc(math.pi / 2), math.pi / 2)]
    for name, P, _ in shapes:
        row = []
        for k in (2, 3, 4, 6, 8, 12):
            if name == "tron day":
                C = circle_points(k)
            else:
                C = [P[round(i * (len(P) - 1) / (k - 1))] for i in range(k)]
            w, _ = worst_ratio_grid(P, C, nq=121)
            row.append(f"k={k}:{w:.4f}")
        print(f"{name:>10} | " + " ".join(row))


def table8_removal():
    print("\n== 8. Xoa 1 diem khoi coreset cach deu: eps phinh ~4 lan ==")
    print(f"{'m':>4} {'ti so':>10} {'eps':>10} {'xoa 1: ti so':>13} "
          f"{'xoa 1: eps':>11} {'he so phinh':>12}")
    for m in (6, 8, 12, 16, 24, 36, 50):
        r = circle_ratio(m)
        r1 = math.cos(math.pi / m)  # khe goc lon nhat gap doi
        print(f"{m:>4} {r:>10.6f} {1 - r:>10.6f} {r1:>13.6f} "
              f"{1 - r1:>11.6f} {(1 - r1) / (1 - r):>12.2f}")


if __name__ == "__main__":
    t0 = time.time()
    table1_continuous_scaling()
    table2_rational_circle_exact()
    table3_finite_p_artifact()
    table4_shapes_exact()
    table5_random_hull()
    table6_query_domain()
    table7_arcs()
    table8_removal()
    print(f"\ntong thoi gian: {time.time() - t0:.1f} giay")
