"""Exact check of the p = 1/10 witness: t(5,0) < t(3,3) although |(5,0)|_1 < |(3,3)|_1.

Upper bound: t(5,0) <= sum over self-avoiding walks from 0 to (5,0) of p^length.
Lengths are odd and >= 5.  Lengths 5,7,9,11 are bounded by the number of all
nearest-neighbour walks, C(k,(k+5)/2)^2 (counted here also by dynamic programming);
lengths >= 13 by the number 4*3^(k-1) of non-backtracking walks from 0.
Lower bound: Bonferroni over the C(6,3) = 20 monotone paths from 0 to (3,3);
the union of two distinct ones has at least 8 edges (checked by enumeration).
Run: python3 -I witness.py
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb


def walks(k, target):
    cur = {(0, 0): 1}
    for _ in range(k):
        nxt = {}
        for (x, y), c in cur.items():
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                v = (x + dx, y + dy)
                nxt[v] = nxt.get(v, 0) + c
        cur = nxt
    return cur.get(target, 0)


def monotone_paths(a, b):
    out = []
    for ups in combinations(range(a + b), b):
        x = y = 0
        edges = set()
        for i in range(a + b):
            if i in ups:
                edges.add(((x, y), (x, y + 1)))
                y += 1
            else:
                edges.add(((x, y), (x + 1, y)))
                x += 1
        out.append(frozenset(edges))
    return out


def main():
    p = F(1, 10)
    counts = {k: walks(k, (5, 0)) for k in (5, 7, 9, 11)}
    assert all(counts[k] == comb(k, (k + 5) // 2) ** 2 for k in counts)
    assert [counts[k] for k in (5, 7, 9, 11)] == [1, 49, 1296, 27225]
    tail = F(4, 3) * (3 * p) ** 13 / (1 - 9 * p * p)   # sum_{k>=13 odd} 4*3^(k-1) p^k
    upper = sum(c * p ** k for k, c in counts.items()) + tail
    paths = monotone_paths(3, 3)
    assert len(paths) == 20
    m = min(len(a | b) for a, b in combinations(paths, 2))
    assert m == 8
    lower = 20 * p ** 6 - comb(20, 2) * p ** 8
    print('walk counts', [counts[k] for k in (5, 7, 9, 11)])
    print('upper bound for t(5,0) at p=1/10:', float(upper), upper)
    print('lower bound for t(3,3) at p=1/10:', float(lower), lower)
    print('minimum size of a union of two distinct monotone paths:', m)
    assert upper < F(17, 10 ** 6) < F(181, 10 ** 7) == lower
    print('t(5,0) < 1.7e-5 < 1.81e-5 <= t(3,3): verified exactly')


if __name__ == '__main__':
    main()
