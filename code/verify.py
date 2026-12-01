#!/usr/bin/env python3
"""Exact finite checks for rank concordance of two order statistics.

Run with Python 3.9+ and no external packages. The independent integral
method uses Dirichlet moments. The word methods use uniformly random
interleavings of m increasing rows of length n. All ranks are one-based.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, factorial


def check(condition, message="check failed"):
    """Exit with status 1 if a verification fails (works under python -O)."""
    if not condition:
        raise SystemExit("FAILED: " + message)


def rising(a, k):
    value = 1
    for step in range(k):
        value *= a + step
    return value


def word_count(n, m):
    return factorial(m * n) // factorial(n) ** m


def sign(a, b):
    return 1 if a > b else -1


def kendall_integral(n, i, j):
    """4 E F_ij(X_i,X_j) - 1 by a three-bin Dirichlet-multinomial sum."""
    if i == j:
        return Fraction(1)
    numerator = 0
    for a in range(i, n + 1):
        for b in range(max(0, j - a), n - a + 1):
            c = n - a - b
            count = comb(n, a) * comb(n - a, b)
            numerator += (count * rising(i, a) * rising(j - i, b)
                          * rising(n + 1 - j, c))
    return 4 * Fraction(numerator, rising(n + 1, n)) - 1


def beta_cdf_coeff(n, k, p):
    """Coefficient of x**p in the Bin(n,x) upper tail at k."""
    return (-1) ** (p - k) * comb(n, p) * comb(p - 1, k - 1)


def spearman_integral(n, i, j):
    """12 E[F_i(X_i) F_j(X_j)] - 3, using independent X_i/X_j and X_j."""
    expectation = Fraction(0)
    for p in range(i, n + 1):
        for q in range(j, n + 1):
            moment = (Fraction(rising(i, p), rising(j, p))
                      * Fraction(rising(j, p + q), rising(n + 1, p + q)))
            expectation += beta_cdf_coeff(n, i, p) * beta_cdf_coeff(n, j, q) * moment
    return 12 * expectation - 3


def dynamic_probability(n, m, i, j, mode):
    """Count admissible paths or signed paths, starting at (0,...,0).

    A state gives the length already read from each row. Two intervals
    [X_(k), X_(k+1)] overlap exactly when both row counts equal k during
    some gap between consecutive letters of the pooled word.
    """
    if mode not in {"event", "parity"}:
        raise ValueError(mode)

    @lru_cache(maxsize=None)
    def count(state):
        if sum(state) == n * m:
            return 1
        total = 0
        for label, read in enumerate(state):
            if read == n:
                continue
            rank = read + 1
            if mode == "event" and i <= rank < j and rank in state:
                continue
            factor = 1
            if mode == "parity":
                for cut in (i, j):
                    if rank == cut:
                        # Inversions closed when the current label reaches cut.
                        larger_labels_already_there = sum(x >= cut for x in state[label + 1:])
                        factor *= (-1) ** larger_labels_already_there
            new = list(state)
            new[label] = rank
            total += factor * count(tuple(new))
        return total

    return Fraction(count((0,) * m), word_count(n, m))


def row_positions(n, m):
    """Enumerate every interleaving independently, by choosing occupied slots."""
    def visit(available, rows):
        if len(rows) == m - 1:
            yield rows + (available,)
            return
        for chosen in combinations(available, n):
            used = set(chosen)
            unused = tuple(x for x in available if x not in used)
            yield from visit(unused, rows + (chosen,))

    yield from visit(tuple(range(n * m)), ())


def direct_check(n, m):
    """Compare literal event, permutation signs and rank statistics."""
    cuts = [(i, j) for i in range(n) for j in range(i, n)]
    pairs = list(combinations(range(m), 2))
    sums = Counter()
    words = 0
    for rows in row_positions(n, m):
        words += 1
        orders = [(-1) ** sum(rows[a][i] > rows[b][i] for a, b in pairs)
                  for i in range(n)]
        steps = [all(rows[a][k + 1] < rows[b][k] or rows[b][k + 1] < rows[a][k]
                     for a, b in pairs) for k in range(n - 1)]
        for i, j in cuts:
            sums["event", i, j] += all(steps[i:j])
            sums["parity", i, j] += orders[i] * orders[j]
            if m == 3:
                sums["rho", i, j] += (3 * sign(rows[0][i], rows[1][i])
                                      * sign(rows[0][j], rows[2][j]))
    check(words == word_count(n, m), 'words == word_count(n, m)')
    for i, j in cuts:
        dp = dynamic_probability(n, m, i + 1, j + 1, "event")
        check(dp == Fraction(sums["event", i, j], words), 'dp == Fraction(sums["event", i, j], words)')
        check(dp == Fraction(sums["parity", i, j], words), 'dp == Fraction(sums["parity", i, j], words)')
        if m == 3:
            check(spearman_integral(n, i + 1, j + 1) == Fraction(sums["rho", i, j], words), 'spearman_integral(n, i + 1, j + 1) == Fraction(sums["rho", i')


def compare(n, m, i, j):
    event = dynamic_probability(n, m, i, j, "event")
    check(event == dynamic_probability(n, m, i, j, "parity"), 'event == dynamic_probability(n, m, i, j, "parity")')
    check(event > 0, 'event > 0')
    if m == 2:
        check(event == kendall_integral(n, i, j), 'event == kendall_integral(n, i, j)')
    if m == 3:
        check(event == 3 * kendall_integral(n, i, j) - 2 * spearman_integral(n, i, j), 'event == 3 * kendall_integral(n, i, j) - 2 * spearman_integr')
    return event


def main():
    cases = []
    for m, upper in ((2, 7), (3, 4), (4, 2), (5, 2)):
        for n in range(2, upper + 1):
            direct_check(n, m)
            cases.append((n, m))
    print("Literal pooled-word checks (n,m):", cases)
    for m, upper in ((2, 12), (3, 9), (4, 6), (5, 4)):
        for n in range(2, upper + 1):
            for i in range(1, n + 1):
                for j in range(i, n + 1):
                    compare(n, m, i, j)
    print("All rank pairs verified by both path recursions for m=2,3,4,5 up to n=12,9,6,4.")
    print("Extremes: n, tau, rho, B3")
    for n in range(2, 13):
        tau = kendall_integral(n, 1, n)
        rho = spearman_integral(n, 1, n)
        three = compare(n, 3, 1, n)
        check(tau == Fraction(1, 2 * n - 1), 'tau == Fraction(1, 2 * n - 1)')
        print(n, tau, rho, three)
    print("All distinct n=6 pairs: i, j, tau, rho, B3")
    for i, j in combinations(range(1, 7), 2):
        print(i, j, kendall_integral(6, i, j), spearman_integral(6, i, j),
              compare(6, 3, i, j))


if __name__ == "__main__":
    main()
