#!/usr/bin/env python3
"""Exact checks for the total-positivity section and the strip corrections.

1. Sylvester's identity behind the Fredricks-Nelsen condition (symbolic,
   checked on random integer matrices with exact arithmetic).
2. The 3x3 grid density: positive 2x2 minors, det H = -4,
   tau = 172/1681, rho = 10590/68921, 3 tau - 2 rho = -24/41^3.
3. Bordered 3x3 minors of the order-statistic distribution function
   H(x,y) = P(U_(i) <= x, U_(j) <= y) are nonnegative on a rational grid
   (an exact spot check of the order-3 total positivity used in Section 3).
4. The rectangle ratio g_{m,n}/f^{(n^m)} = 4^{-M}(1 + m(m^2-1)/(4n) + ...):
   n(4^M g/f - 1) at n = 25, 50, 100, 200 for m = 3, 4, 5.
5. The second-order term of g_{m,n}: n(g/leading - 1) -> (m^2-1)^2/(12m)
   (needs mpmath, shipped with SymPy; decimals shown to 7 digits).
6. The conjectured recurrences of Kauers and Koutschan for A181198 (order 2)
   and A181199 (order 3), and their conjectured closed form for A181198,
   evaluated on exact counts. This is evidence only, not a proof.

Apart from item 5, everything is exact integer or rational arithmetic; displayed decimals are
roundings of exact rationals and are therefore platform independent.
"""
import random
import re
import sys
from fractions import Fraction
from itertools import combinations
from math import comb, factorial, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from strip_counts import shifted_strip_count


def check(condition, message="check failed"):
    """Exit with status 1 if a verification fails (works under python -O)."""
    if not condition:
        raise SystemExit("FAILED: " + message)


def det(rows):
    """Exact determinant by fraction-valued Gaussian elimination."""
    a = [[Fraction(x) for x in row] for row in rows]
    size, sign, value = len(a), 1, Fraction(1)
    for c in range(size):
        pivot = next((r for r in range(c, size) if a[r][c] != 0), None)
        if pivot is None:
            return Fraction(0)
        if pivot != c:
            a[c], a[pivot] = a[pivot], a[c]
            sign = -sign
        value *= a[c][c]
        for r in range(c + 1, size):
            f = a[r][c] / a[c][c]
            for k in range(c, size):
                a[r][k] -= f * a[c][k]
    return sign * value


def sylvester():
    rng = random.Random(20261125)
    for _ in range(200):
        a = [[rng.randint(-9, 9) for _ in range(3)] for _ in range(3)]
        a[2][2] = 1
        b = [[a[i][j] - a[i][2] * a[2][j] for j in range(2)] for i in range(2)]
        check(det(b) == det(a), "Sylvester identity with unit pivot")
    print("Sylvester identity det[a_ij - a_i3 a_3j]_{i,j<=2} = det A (a_33 = 1): 200 exact cases.")


def grid_example():
    H = [[2, 2, 2], [2, 4, 6], [2, 8, 13]]
    total = sum(map(sum, H))
    P = [[Fraction(h, total) for h in row] for row in H]
    minors = [H[i][k] * H[j][l] - H[i][l] * H[j][k]
              for i, j in combinations(range(3), 2) for k, l in combinations(range(3), 2)]
    check(min(minors) > 0, "all ordered 2x2 minors positive")
    check(det(H) == -4, "det H = -4")
    px = [sum(P[a]) for a in range(3)]
    py = [sum(P[a][b] for a in range(3)) for b in range(3)]

    def cdf_x(a, u):
        return sum(px[:a]) + px[a] * u

    def cdf_y(b, v):
        return sum(py[:b]) + py[b] * v

    def joint(a, b, u, v):
        s = Fraction(0)
        for c in range(3):
            for d in range(3):
                fx = 1 if c < a else (u if c == a else 0)
                fy = 1 if d < b else (v if d == b else 0)
                s += P[c][d] * fx * fy
        return s

    half = Fraction(1, 2)
    # Within a cell X and Y are independent uniforms, and all integrands are
    # bilinear in the local coordinates, so cell means are midpoint values.
    rho = -3 + 12 * sum(P[a][b] * cdf_x(a, half) * cdf_y(b, half)
                        for a in range(3) for b in range(3))
    tau = -1 + 4 * sum(P[a][b] * joint(a, b, half, half)
                       for a in range(3) for b in range(3))
    check(tau == Fraction(172, 1681), "tau of grid example")
    check(rho == Fraction(10590, 68921), "rho of grid example")
    check(3 * tau - 2 * rho == Fraction(-24, 41 ** 3), "3tau-2rho = -24/41^3")
    print(f"Grid example: 2x2 minors {sorted(set(minors))} > 0, det H = {det(H)}, "
          f"tau = {tau}, rho = {rho}, 3tau-2rho = {3 * tau - 2 * rho}, rho/tau = {float(rho / tau):.4f}")


def order_statistic_cdf(n, i, j, x, y):
    """P(U_(i) <= x, U_(j) <= y) for uniform order statistics, i < j."""
    if y <= x:
        return sum(comb(n, l) * y ** l * (1 - y) ** (n - l) for l in range(j, n + 1))
    total = Fraction(0)
    for k in range(i, n + 1):
        for l in range(max(j, k), n + 1):
            total += (factorial(n) // (factorial(k) * factorial(l - k) * factorial(n - l))
                      * x ** k * (y - x) ** (l - k) * (1 - y) ** (n - l))
    return total


def bordered_minors():
    grid = [Fraction(k, 8) for k in range(1, 8)]
    cases = [(2, 1, 2), (3, 1, 3), (4, 2, 3), (5, 1, 5), (5, 2, 4), (6, 3, 4)]
    count, smallest = 0, None
    for n, i, j in cases:
        H = lambda x, y: order_statistic_cdf(n, i, j, x, y)
        for x1, x2 in combinations(grid, 2):
            for y1, y2 in combinations(grid, 2):
                d = det([[H(x1, y1), H(x1, y2), H(x1, 1)],
                         [H(x2, y1), H(x2, y2), H(x2, 1)],
                         [H(1, y1), H(1, y2), 1]])
                check(d >= 0, f"bordered minor nonnegative at n={n}, i={i}, j={j}")
                count += 1
                smallest = d if smallest is None else min(smallest, d)
    print(f"Bordered 3x3 minors of the order-statistic cdf: {count} exact evaluations "
          f"over {len(cases)} rank pairs, all >= 0 (smallest {float(smallest):.3e}).")


def rectangle_ratio():
    for m in (3, 4, 5):
        M = m * (m - 1) // 2
        limit = Fraction(m * (m * m - 1), 4)
        values = []
        for n in (25, 50, 100, 200):
            g = shifted_strip_count(m, n)
            f = factorial(m * n) * prod(factorial(r) for r in range(m)) // prod(
                factorial(n + r) for r in range(m))
            values.append(n * (Fraction(4 ** M * g, f) - 1))
        gaps = [abs(v - limit) for v in values]
        check(all(a > b for a, b in zip(gaps, gaps[1:])), "rectangle correction converges")
        check(all(Fraction(3, 2) < gaps[k] / gaps[k + 1] < 3 for k in range(len(gaps) - 1)),
              "rectangle correction error halves with n")
        print(f"m={m}: n(4^M g/f - 1) at n=25,50,100,200: "
              + ", ".join(f"{float(v):.6f}" for v in values) + f"; predicted limit {limit}")


def strip_second_order():
    """n(g_{m,n}/leading - 1) against (m^2-1)^2/(12m); mpmath at 60 digits."""
    import mpmath as mp
    mp.mp.dps = 60
    for m in (3, 4, 5):
        M = m * (m - 1) // 2
        j1 = mp.mpf(prod(factorial(r) for r in range(m))) / 2 ** M
        const = mp.sqrt(m) * j1 ** 2 / ((2 * mp.pi) ** (mp.mpf(m - 1) / 2) * prod(factorial(r) for r in range(m)))
        limit = Fraction((m * m - 1) ** 2, 12 * m)
        values = []
        for n in (50, 100, 200):
            g = shifted_strip_count(m, n)
            lead = const * mp.mpf(m) ** (m * n) * mp.mpf(n) ** (-mp.mpf(m * m - 1) / 2)
            values.append(n * (g / lead - 1))
        rich = [2 * values[k + 1] - values[k] for k in range(2)]
        check(abs(rich[-1] - mp.mpf(limit.numerator) / limit.denominator) < mp.mpf(1) / 20 * limit,
              "second-order strip correction")
        print(f"m={m}: n(g/leading - 1) at n=50,100,200: "
              + ", ".join(mp.nstr(v, 7) for v in values)
              + f"; Richardson {mp.nstr(rich[-1], 6)}; predicted (m^2-1)^2/(12m) = {limit}")


def parse_recurrence(path):
    text = path.read_text().strip().rstrip(".")
    lhs = text.split("=")[0].replace("^", "**")
    lhs = re.sub(r"a\(n \+ (\d)\)", r"a[n+\1]", lhs).replace("a(n)", "a[n]")
    return lambda a, n: eval(lhs, {"__builtins__": {}}, {"a": a, "n": n})


def kauers_koutschan():
    a4 = {1: 1, **{n: shifted_strip_count(4, n) for n in range(2, 41)}}
    a5 = {1: 1, **{n: shifted_strip_count(5, n) for n in range(2, 31)}}
    rec4 = parse_recurrence(HERE / "data" / "A181198_conjectured_recurrence.txt")
    rec5 = parse_recurrence(HERE / "data" / "A181199_conjectured_recurrence.txt")
    check(all(rec4(a4, n) == 0 for n in range(1, 39)), "A181198 recurrence")
    check(all(rec5(a5, n) == 0 for n in range(1, 28)), "A181199 recurrence")

    def poch(x, k):
        return prod((x + t for t in range(k)), start=Fraction(1))

    def conj18(n):
        s = sum(Fraction((-4) ** k * (7 * k * k - 1),
                         (k - 1) * k * (k + 1) ** 2 * (2 * k - 1) ** 2 * (2 * k + 1) ** 3)
                * comb(3 * k, 2 * k)
                * prod((Fraction(2 * k + 1, 2) - t for t in range(k)), start=Fraction(1)) / factorial(k)
                for k in range(2, n))
        return ((-64) ** n * (n - 1) * poch(Fraction(-1, 2), 2 * n) * poch(Fraction(1, 2), n)
                / (4 * factorial(3 * n)) * (-1 + 3 * s))

    check(all(conj18(n) == a4[n] for n in range(2, 41)), "A181198 conjectured closed form")
    print("Kauers-Koutschan conjectured A181198 recurrence holds for a(1..40) and their closed form "
          "for 2 <= n <= 40; conjectured A181199 recurrence holds for a(1..30). Evidence only.")


if __name__ == "__main__":
    sylvester()
    grid_example()
    bordered_minors()
    rectangle_ratio()
    strip_second_order()
    kauers_koutschan()
