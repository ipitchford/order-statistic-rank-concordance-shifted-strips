#!/usr/bin/env python3
"""Verify the rational-diagonal counting identity for arbitrary fixed offsets.

The first count uses every pair of cells in the same column. The second uses a
signed sum of linear extensions of the fixed boundary with inserted chains.
Python standard library only.
"""
from functools import lru_cache
from itertools import combinations, permutations
from math import factorial


def check(condition, message="check failed"):
    """Exit with status 1 if a verification fails (works under python -O)."""
    if not condition:
        raise SystemExit("FAILED: " + message)


def count_orders(cells, precedence):
    labels = {cell: i for i, cell in enumerate(cells)}
    masks = [0]*len(cells)
    for left, right in precedence:
        masks[labels[right]] |= 1 << labels[left]
    full = (1 << len(cells)) - 1

    @lru_cache(None)
    def count(done):
        if done == full:
            return 1
        return sum(count(done | 1 << i) for i, mask in enumerate(masks)
                   if not done & (1 << i) and mask & done == mask)

    return count(0)


def direct(offset, n):
    m = len(offset)
    cells = [(a,c) for a in range(m) for c in range(offset[a]+1, offset[a]+n+1)]
    edges = [(x,y) for x,y in combinations(cells,2)
             if (x[0] == y[0] and x[1] < y[1]) or (x[1] == y[1] and x[0] < y[0])]
    return count_orders(cells, edges)


def signed_chains(offset, n):
    m = len(offset)
    d = [o-a for a,o in enumerate(offset)]
    d = [x-min(d) for x in d]
    D = max(d)
    left, right = D+1, n
    check(right >= left+2, 'right >= left+2')
    marks = [(a,t) for a in range(m) for t in range(d[a]+1, n+d[a]+1)
             if t <= left or t >= right]
    boundary_edges = [(x,y) for x in marks for y in marks
                      if y == (x[0],x[1]+1) or y == (x[0]+1,x[1]-1)]
    boundary_edges += [((a,t),(a+1,t)) for t in (left,right) for a in range(m-1)]
    count = 0
    for sigma in permutations(range(m)):
        sign = (-1)**sum(sigma[i]>sigma[j] for i,j in combinations(range(m),2))
        cells = list(marks)
        edges = list(boundary_edges)
        for a in range(m):
            inside = [(a,t) for t in range(left+1, right)]
            cells.extend(inside)
            chain = [(a,left)] + inside + [(sigma[a],right)]
            edges.extend(zip(chain,chain[1:]))
        count += sign*count_orders(cells,edges)
    return count


if __name__ == "__main__":
    for offsets in ((0,0), (0,1), (0,3), (0,0,0), (0,1,2), (0,2,4),
                    (0,1,1,3), (0,0,0,0), (0,1,2,3), (0,2,4,6)):
        d = [o-a for a,o in enumerate(offsets)]
        D = max(d)-min(d)
        outcomes = []
        for n in range(D+3,D+6):
            answer = direct(offsets,n)
            check(answer == signed_chains(offsets,n), 'answer == signed_chains(offsets,n)')
            if len(set(offsets)) == 1:
                rectangular = factorial(len(d)*n)
                denominator = 1
                for r in range(len(d)):
                    rectangular *= factorial(r)
                    denominator *= factorial(n+r)
                check(answer == rectangular // denominator, 'answer == rectangular // denominator')
            outcomes.append(answer)
        print(f"offsets={offsets}, n={D+3}..{D+5}: {outcomes}")
