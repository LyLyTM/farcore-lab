"""Coreset cho truy van diem xa nhat trong hinh vuong (tai dung tuong minh).

Bai bao goc (chi doc abstract): "Optimal Coreset for Approximate
Farthest-Neighbor Queries in a Simple Polygon", Benjamin Banilower,
Nodari Sitchinava, arXiv:2612.36081, nop 22/12/2026. Abstract khang
dinh: voi da giac don P va tap diem huu han P trong do, ton tai tap con
C kich thuoc O(eps^-1/2) sao cho moi truy van q trong da giac co diem
xa nhat trong C dat it nhat (1-eps) lan khoang cach trac dia toi diem
xa nhat trong P; can duoi Omega(eps^-1/2) khop ngay ca khi da giac la
hinh vuong.

Lab nay khong tai lap chung minh. No xet truong hop hinh vuong, noi
khoang cach trac dia bang Euclid, va do chinh xac o quy mo kiem chung
duoc tron ven:

- Diem huu ti (Fraction), khoang cach binh phuong chinh xac; dieu kien
  (1-eps) tro thanh max_C d^2 >= (1-eps)^2 max_P d^2 tren tap truy van
  huu han.
- Diem tren duong tron huu ti (bo ba Pythagore): moi diem ung vien bao
  phu mot cung truy van doi cuc lien tuc, nen coreset toi thieu tren
  tap truy van bang chinh P duoc giai chinh xac bang DP cung tron;
  can duoi bang dong goi chung nhan (witness packing): cac truy van ma
  tap ung vien roi nhau tung doi mot thi can cac diem coreset khac nhau.
- Duong tron lien tuc: m diem cach deu co ti so xau nhat tren moi truy
  van trong hinh vuong dung cos(pi/(2m)) (chung minh trong README);
  tu do m(eps) ~ pi/sqrt(8 eps), va cua so chung nhan cho can duoi cung
  hang so.
- Bao loi: diem xa nhat luon la dinh bao loi; goc hinh vuong, doan
  thang, bien khong goc, diem ngau nhien, greedy set cover doi chieu
  toi uu chinh xac.

Thu vien chuan thuan.
"""

import math
import random
from fractions import Fraction
from itertools import combinations

Point = tuple  # (Fraction, Fraction) hoac (float, float)


# ---------------------------------------------------------------- co ban

def dist2(p, q):
    """Khoang cach binh phuong; chinh xac neu toa do la Fraction."""
    return (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2


def farthest2(P, q):
    return max(dist2(p, q) for p in P)


def worst_ratio2(P, C, Q):
    """min_q max_C d^2 / max_P d^2 tren tap truy van huu han Q (chinh xac)."""
    return min(farthest2(C, q) / farthest2(P, q) for q in Q)


def cover_sets(P, Q, eps):
    """covers[i] = tap chi so truy van ma P[i] phuc vu du (1-eps)."""
    thr = (1 - eps) ** 2
    far = [farthest2(P, q) for q in Q]
    return [frozenset(i for i, q in enumerate(Q) if dist2(c, q) >= thr * far[i])
            for c in P]


def candidate_sets(P, Q, eps):
    """cand[j] = tap chi so diem P co the phuc vu truy van Q[j] du (1-eps)."""
    thr = (1 - eps) ** 2
    far = [farthest2(P, q) for q in Q]
    return [frozenset(i for i, c in enumerate(P) if dist2(c, q) >= thr * far[j])
            for j, q in enumerate(Q)]


def greedy_cover(covers, nq):
    covered = frozenset()
    chosen = []
    while len(covered) < nq:
        i = max(range(len(covers)), key=lambda i: len(covers[i] - covered))
        if not (covers[i] - covered):
            raise ValueError("khong bao phu duoc")
        chosen.append(i)
        covered = covered | covers[i]
    return chosen


def witness_packing(cands):
    """Can duoi: truy van co tap ung vien roi nhau doi mot.

    Moi truy van nhu vay can mot diem coreset rieng, nen kich thuoc
    dong goi <= kich thuoc coreset toi thieu. Tham lam theo tap ung
    vien nho nhat truoc.
    """
    used = set()
    wit = []
    for j in sorted(range(len(cands)), key=lambda j: len(cands[j])):
        if cands[j].isdisjoint(used):
            wit.append(j)
            used |= cands[j]
    return wit


def min_cover_bruteforce(covers, nq):
    """Oracle vet can tap con (chi cho n nho) doi chieu DP/B&B."""
    for k in range(len(covers) + 1):
        for comb in combinations(range(len(covers)), k):
            covered = frozenset().union(*(covers[i] for i in comb)) if comb else frozenset()
            if len(covered) == nq:
                return list(comb)
    raise ValueError("khong bao phu duoc")


def min_cover_bnb(covers, nq):
    """Set cover chinh xac branch-and-bound, can duoi dong goi chung nhan.

    Phan nhanh tren truy van chua bao phu co it ung vien nhat; can duoi
    cong them kich thuoc dong goi chung nhan cua phan con lai.
    """
    cands = [frozenset(i for i, c in enumerate(covers) if j in c) for j in range(nq)]
    best = [greedy_cover(covers, nq)]

    def packing_lb(uncovered):
        used = set()
        cnt = 0
        for j in sorted(uncovered, key=lambda j: len(cands[j])):
            if cands[j].isdisjoint(used):
                cnt += 1
                used |= cands[j]
        return cnt

    def rec(chosen, covered):
        if len(chosen) >= len(best[0]):
            return
        uncovered = [j for j in range(nq) if j not in covered]
        if not uncovered:
            best[0] = list(chosen)
            return
        if len(chosen) + packing_lb(uncovered) >= len(best[0]):
            return
        j = min(uncovered, key=lambda j: len(cands[j]))
        for i in sorted(cands[j], key=lambda i: -len(covers[i] - covered)):
            rec(chosen + [i], covered | covers[i])

    rec([], frozenset())
    return best[0]


# ------------------------------------------------------- duong tron huu ti

def rational_circle(cmax):
    """Moi diem huu ti (a/c, b/c), a^2+b^2=c^2, c<=cmax, tren duong tron
    don vi tam goc toa do, sap theo goc tang dan."""
    pts = set()
    for c in range(1, cmax + 1):
        for a in range(-c, c + 1):
            b2 = c * c - a * a
            b = math.isqrt(b2)
            if b * b == b2:
                for bb in ([b] if b == 0 else [b, -b]):
                    pts.add((Fraction(a, c), Fraction(bb, c)))
    return sorted(pts, key=lambda p: math.atan2(float(p[1]), float(p[0])))


def min_arc_cover(covers, n):
    """Bao phu n diem tren vong tron bang cac cung lien tuc (chinh xac).

    Moi covers[i] phai la mot cung lien tuc theo chi so vong (kiem tra
    o noi goi/test). DP tren ban sao doi: thu moi diem bat dau s, dp
    tren doan [s, s+n]. Tra ve danh sach chi so ung vien toi thieu.
    """
    intervals = []  # (start mod n, do dai, chi so ung vien)
    for ci, s in enumerate(covers):
        if len(s) == n:
            return [ci]
        if not s:
            continue
        starts = [i for i in s if (i - 1) % n not in s]
        if len(starts) != 1:
            raise ValueError("cover set khong phai cung lien tuc")
        st = starts[0]
        length = 0
        while (st + length + 1) % n in s and length < n - 1:
            length += 1
        if length + 1 != len(s):
            raise ValueError("cover set khong phai cung lien tuc")
        intervals.append((st, length, ci))
    allint = []
    for st, length, ci in intervals:
        for shift in (-n, 0, n, 2 * n):
            allint.append((st + shift, st + shift + length, ci))
    best = None
    for s in range(n):
        INF = 10 ** 9
        dp = [INF] * (n + 1)
        par = [None] * (n + 1)
        dp[0] = 0
        for pos in range(n):
            if dp[pos] == INF:
                continue
            for a, b, ci in allint:
                if a <= s + pos <= b:
                    np_ = min(n, b - s + 1)
                    if dp[pos] + 1 < dp[np_]:
                        dp[np_] = dp[pos] + 1
                        par[np_] = (pos, ci)
        if dp[n] < INF and (best is None or dp[n] < best[0]):
            chosen = []
            pos = n
            while pos > 0:
                ppos, ci = par[pos]
                chosen.append(ci)
                pos = ppos
            best = (dp[n], chosen[::-1])
    if best is None:
        raise ValueError("khong bao phu duoc")
    return best[1]


# ------------------------------------------------- duong tron lien tuc

def circle_ratio(m):
    """Ti so xau nhat cua m diem cach deu tren duong tron noi tiep,
    truy van bat ky trong hinh vuong, P = toan bo duong tron.

    Bang cos(pi/(2m)): truy van ban kinh r, lech goc doi cuc delta,
    ti so^2 = (r^2+R^2+2rR cos delta)/(r+R)^2 co dao ham ti le
    (r-R)(1-cos delta) nen cuc tieu tai r=R; delta xau nhat pi/m.
    """
    return math.cos(math.pi / (2 * m))


def min_m_circle(eps):
    m = 1
    while circle_ratio(m) < 1 - eps:
        m += 1
    return m


def witness_window_halfwidth(eps):
    """Truy van tren duong tron: diem coreset phuc vu du phai nam trong
    cua so goc nua-rong 2 arccos(1-eps) quanh diem doi cuc."""
    return 2 * math.acos(1 - eps)


def witness_lower_bound(eps):
    """So chung nhan toi da co cua so roi nhau: m < pi/(2 arccos(1-eps))
    thi m cua so cach deu roi nhau, nen can it nhat m diem coreset."""
    return math.pi / (2 * math.acos(1 - eps))


def worst_ratio_grid(P, C, nq=161):
    """Ti so xau nhat tren luoi truy van nq x nq trong [0,1]^2 (float)."""
    worst = 9.0
    arg = None
    for ix in range(nq):
        x = ix / (nq - 1)
        for iy in range(nq):
            y = iy / (nq - 1)
            fp = max(math.hypot(x - a, y - b) for a, b in P)
            fc = max(math.hypot(x - a, y - b) for a, b in C)
            if fc / fp < worst:
                worst = fc / fp
                arg = (x, y)
    return worst, arg


def circle_points(m, cx=0.5, cy=0.5, r=0.5, phase=0.0):
    return [(cx + r * math.cos(phase + 2 * math.pi * i / m),
             cy + r * math.sin(phase + 2 * math.pi * i / m)) for i in range(m)]


# ---------------------------------------------------------------- bao loi

def convex_hull(P):
    """Monotone chain; bo diem thang hang tren canh (chi dinh that)."""
    P = sorted(set(P))
    if len(P) <= 1:
        return P

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lo = []
    for p in P:
        while len(lo) >= 2 and cross(lo[-2], lo[-1], p) <= 0:
            lo.pop()
        lo.append(p)
    up = []
    for p in reversed(P):
        while len(up) >= 2 and cross(up[-2], up[-1], p) <= 0:
            up.pop()
        up.append(p)
    return lo[:-1] + up[:-1]


def grid_points(m):
    """Luoi m x m trong [0,1]^2, toa do Fraction (gom 4 goc)."""
    return [(Fraction(i, m - 1), Fraction(j, m - 1))
            for i in range(m) for j in range(m)]


def query_grid(m):
    return grid_points(m)


def random_points(n, seed):
    rng = random.Random(seed)
    return [(Fraction(rng.randrange(1001), 1000),
             Fraction(rng.randrange(1001), 1000)) for _ in range(n)]


def boundary_points(off):
    """12 diem tren bien hinh vuong, khong co goc: cach goc `off`."""
    o = Fraction(off)
    ts = [o, Fraction(1, 2), 1 - o]
    pts = []
    for t in ts:
        pts += [(t, Fraction(0)), (t, Fraction(1)),
                (Fraction(0), t), (Fraction(1), t)]
    return list(dict.fromkeys(pts))
