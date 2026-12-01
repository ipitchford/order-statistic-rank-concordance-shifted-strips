"""Exact fixed-height shifted-strip counts from the matching formula.

The computation uses a common integer denominator for the terms of
each finite sum. The same routine works for odd and even heights.
"""
from argparse import ArgumentParser
from itertools import product
from math import comb, factorial, lcm, prod


def matchings(vertices):
    if not vertices:
        yield 1, ()
        return
    i, *remaining = vertices
    for index, j in enumerate(remaining):
        for sign, pairs in matchings(remaining[:index] + remaining[index + 1:]):
            yield (-1) ** index * sign, ((i, j),) + pairs


def shifted_strip_count(rows, width):
    if rows < 2 or width < 2:
        raise ValueError("The shifted-strip formula requires at least two rows and two cells per row.")
    degree = rows // 2
    size = width - 1
    centre = comb(2 * size, size)
    coeffs = [centre]
    binomial = centre
    for r in range(1, width):
        binomial = binomial * (width - r) // (width + r - 1)
        coeffs.append(2 * (-1) ** r * binomial)
    # All matchings share one denominator for each cut, independent of r.
    scales = [lcm(*range(width * k, width * k + degree * size + 1))
              for k in range(1, rows)]
    moments = [[scale * width * k // (width * k + r)
                for r in range(degree * size + 1)]
               for k, scale in enumerate(scales, 1)]

    total = 0
    vertices = list(range(rows + rows % 2))
    for sign, pairs in matchings(vertices):
        pairs = [(i, j) for i, j in pairs if j < rows]
        cuts = [[h for h, (i, j) in enumerate(pairs) if i <= k < j]
                for k in range(rows - 1)]
        for powers in product(range(width), repeat=degree):
            term = prod(coeffs[r] for r in powers)
            for moment, crossing in zip(moments, cuts):
                term *= moment[sum(powers[h] for h in crossing)]
            total += sign * term

    numerator = total * factorial(rows * width)
    denominator = (factorial(rows) * factorial(width) ** rows *
                   centre ** degree * prod(scales))
    count, error = divmod(numerator, denominator)
    if error:
        raise ArithmeticError("The counting formula gave a noninteger.")
    return count


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("rows", type=int)
    parser.add_argument("width", type=int)
    args = parser.parse_args()
    print(shifted_strip_count(args.rows, args.width))
