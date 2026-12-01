#!/usr/bin/env python3
"""Integrate the two fixed-offset boundary cones using exact rational arithmetic.

Each cone is partitioned into chambers by a topological sort of its markers.
In a chamber, integrating the Vandermonde in successive gaps gives moments
of exponential weights with positive integer rates. Uses the standard library.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import factorial, prod


def check(condition, message="check failed"):
    """Exit with status 1 if a verification fails (works under python -O)."""
    if not condition:
        raise SystemExit("FAILED: " + message)


@lru_cache(None)
def chamber_integral(marker_count, endpoint_positions):
    """Integrate on a single chamber with the specified sorted endpoints."""
    rates = [sum(p >= j for p in endpoint_positions) for j in range(marker_count)]
    check(all(rate > 0 for rate in rates), 'all(rate > 0 for rate in rates)')
    # The distance between ordered endpoints p and q is the sum of gaps
    # indexed by p+1,...,q. Pick one gap from each Vandermonde factor.
    factors = [range(p + 1, q + 1) for p, q in combinations(endpoint_positions, 2)]
    answer = Fraction()
    for monomial in product(*factors):
        powers = [monomial.count(j) for j in range(marker_count)]
        answer += prod(Fraction(factorial(k), rate ** (k + 1))
                       for rate, k in zip(rates, powers))
    return answer


def boundary_constant(offsets, side):
    """Return A_L or A_R, constructing the boundary poset at minimum width."""
    shifts = [offset - row for row, offset in enumerate(offsets)]
    shifts = [shift - min(shifts) for shift in shifts]
    diameter = max(shifts)
    width = diameter + 3
    endpoint = diameter + 1 if side == 'left' else width
    cells = {(row, layer) for row, shift in enumerate(shifts)
             for layer in range(shift + 1, width + shift + 1)
             if (layer <= endpoint if side == 'left' else layer >= endpoint)}
    predecessors = {cell: set() for cell in cells}
    for row, layer in cells:
        cell = row, layer
        successors = {(row, layer + 1), (row + 1, layer - 1)}
        if layer == endpoint:
            successors.add((row + 1, layer))
        for successor in successors & cells:
            lower, higher = (cell, successor) if side == 'left' else (successor, cell)
            predecessors[higher].add(lower)

    def add_chambers(order, remaining):
        if not remaining:
            positions = tuple(j for j, (_, layer) in enumerate(order) if layer == endpoint)
            return chamber_integral(len(order), positions)
        return sum((add_chambers(order + [cell], remaining - {cell})
                    for cell in remaining if predecessors[cell].isdisjoint(remaining)), Fraction())

    return add_chambers([], cells)


if __name__ == '__main__':
    for offsets in ((0, 0), (0, 1), (0, 2), (0, 3), (0, 5), (0, 0, 0),
                    (0, 1, 2), (0, 2, 4), (0, 1, 3), (0, 1, 1, 3)):
        m = len(offsets)
        left = boundary_constant(offsets, 'left')
        right = boundary_constant(offsets, 'right')
        factorials = prod(factorial(i) for i in range(m))
        if m == 2:
            check(left * right == Fraction(1, 4 ** offsets[1]), 'left * right == Fraction(1, 4 ** offsets[1])')
        if len(set(offsets)) == 1:
            check(left * right == factorials ** 2, 'left * right == factorials ** 2')
        if offsets == tuple(range(m)):
            check(left == right == Fraction(factorials, 2 ** (m * (m - 1) // 2)), 'left == right == Fraction(factorials, 2 ** (m * (m - 1) // 2')
        if offsets == (0, 1, 3):
            check((left, right) == (Fraction(7, 72), Fraction(1, 12)), '(left, right) == (Fraction(7, 72), Fraction(1, 12))')
        print(f'{offsets}: A_L={left}, A_R={right}, leading coefficient={left*right/factorials}')
