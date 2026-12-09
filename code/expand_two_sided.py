"""Two-sided expansions near p = 1 (q = 1-p -> 0), used in Remark 5.2 and Open problem 3.

For a box and marked interior sites, qseries.sweep counts, for every j <= K, the
edge sets with exactly j closed edges, sorted by the final partition of the sites
and the perimeter flags of their blocks.  A polynomial sum_F score(F) p^|F| q^(E-|F|)
then equals sum_j M_j q^j (1-q)^(E-j), which is exact modulo q^(K+1).

By Lemma 2.1, with u,v interior sites of boxes,
  lower:  t(x) - t(y) >= P^f_B(x) - P^w_B'(y),
  upper:  t(x) - t(y) <= P^w_B(x) - P^f_B'(y),
and for the four-site observable V_4 of Section 5,
  E min_zeta V(zeta) <= E V_4 = 2(t(2e)-t(3e)) <= E max_zeta V(zeta).
The script prints the q-expansions of these bounds through q^K.
Run: python3 -I code/expand_two_sided.py [--quick]   (--quick uses smaller K)
     python3 -I code/expand_two_sided.py --test      (brute force and saved tables)
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import argparse
import time
from fractions import Fraction as F
from qseries import sweep, totals, expand, nedges, four_score, set_partitions

DATA = _Path(__file__).resolve().parents[1] / 'data'


def pair_score(i, j, wired):
    def f(final):
        a = b = None
        for idx, (mk, pf) in enumerate(final):
            if mk >> i & 1:
                a = idx
            if mk >> j & 1:
                b = idx
        return 1 if a == b or (wired and final[a][1] and final[b][1]) else 0
    return f


def series(w, h, sites, scores, K):
    t = time.time()
    res = sweep(w, h, sites, K)
    E = nedges(w, h)
    out = [expand(totals(res, s, K), E, K) for s in scores]
    print(f'# box {w}x{h} sites {sites} K={K} edges={E}: {time.time()-t:.0f}s', flush=True)
    return out


def fmt(c):
    terms = [f'{"+" if x > 0 else "-"} {abs(x)}q^{j}' for j, x in enumerate(c) if x]
    s = ' '.join(terms) if terms else '0'
    return s[2:] if s.startswith('+ ') else s


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def half(a):
    return [F(x, 2) if x % 2 else x // 2 for x in a]


def report(name, lo, up, K):
    agree = next((j for j in range(K + 1) if lo[j] != up[j]), None)
    print(f'{name} lower: {fmt(lo)} + O(q^{K+1})')
    print(f'{name} upper: {fmt(up)} + O(q^{K+1})')
    if agree is None:
        print(f'{name} = {fmt(lo)} + O(q^{K+1})')
    else:
        print(f'{name} = {fmt(lo[:agree])} + O(q^{agree})   (bounds differ first at q^{agree})')
    print(flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--quick', action='store_true')
    ap.add_argument('--test', action='store_true')
    args = ap.parse_args()
    if args.test:
        return test()
    K1, K2, K3 = (11, 11, 11) if args.quick else (12, 13, 13)
    # n = 1: t(e) - t(2e); boxes of Table 1
    fw = series(12, 21, [(5, 10), (6, 10)], [pair_score(0, 1, False), pair_score(0, 1, True)], K1)
    gw = series(11, 17, [(4, 8), (6, 8)], [pair_score(0, 1, False), pair_score(0, 1, True)], K1)
    report('t(e)-t(2e)', sub(fw[0], gw[1]), sub(fw[1], gw[0]), K1)
    # n = 2: t(2e) - t(3e) = (1/2) E V_4, sites (6,8),(6,10),(6,11),(6,13) in 13x23
    mm = series(13, 23, [(6, 8), (6, 10), (6, 11), (6, 13)], [four_score('min'), four_score('max')], K2)
    report('t(2e)-t(3e)', half(mm[0]), half(mm[1]), K2)
    # same observable in the 7x23 box B_5 of Section 5 (lower bound of the proof)
    m7 = series(7, 23, [(3, 8), (3, 10), (3, 11), (3, 13)], [four_score('min'), four_score('max')], K2)
    report('t(2e)-t(3e) [7x23]', half(m7[0]), half(m7[1]), K2)
    # n = 3: t(3e) - t(4e) in a 15x15 box, sites (5,7),(8,7),(9,7)
    s3 = series(15, 15, [(5, 7), (8, 7), (9, 7)],
                [pair_score(0, 1, False), pair_score(0, 1, True), pair_score(0, 2, False), pair_score(0, 2, True)], K3)
    report('t(3e)-t(4e)', sub(s3[0], s3[3]), sub(s3[1], s3[2]), K3)


def brute(w, h, sites, score):
    edges = [((x, y), (x + 1, y)) for y in range(h) for x in range(w - 1)]
    edges += [((x, y), (x, y + 1)) for y in range(h - 1) for x in range(w)]
    M = [0] * (len(edges) + 1)
    sb = {s: i for i, s in enumerate(sites)}
    for mask in range(1 << len(edges)):
        par = {}

        def find(a):
            while par.get(a, a) != a:
                a = par[a]
            return a
        closed = 0
        for i, (a, b) in enumerate(edges):
            if mask >> i & 1:
                ra, rb = find(a), find(b)
                if ra != rb:
                    par[ra] = rb
            else:
                closed += 1
        comps = {}
        for x in range(w):
            for y in range(h):
                r = find((x, y))
                mk, pf = comps.get(r, (0, False))
                if (x, y) in sb:
                    mk |= 1 << sb[(x, y)]
                comps[r] = (mk, pf or x in (0, w - 1) or y in (0, h - 1))
        M[closed] += score(tuple(sorted(v for v in comps.values() if v[0])))
    return M


def test():
    cases = [(3, 3, [(1, 1), (2, 1)], pair_score(0, 1, False)), (3, 4, [(1, 1), (1, 2)], pair_score(0, 1, True)),
             (4, 3, [(0, 1), (3, 1)], pair_score(0, 1, False)), (3, 4, [(1, 1), (2, 2)], pair_score(0, 1, True)),
             (3, 4, [(1, 1), (1, 2), (2, 1), (0, 2)], four_score('min')),
             (3, 4, [(1, 1), (1, 2), (2, 1), (0, 2)], four_score('max')),
             (2, 6, [(0, 1), (0, 2), (1, 3), (1, 4)], four_score('max')),
             (2, 6, [(0, 1), (1, 2), (1, 3), (0, 4)], four_score('min'))]
    for w, h, sites, sc in cases:
        E = nedges(w, h)
        ok = totals(sweep(w, h, sites, E), sc, E) == brute(w, h, sites, sc)
        ok5 = totals(sweep(w, h, sites, 5), sc, 5) == brute(w, h, sites, sc)[:6]
        assert ok and ok5, (w, h, sites)
        print('brute force agrees', w, h, sites, flush=True)
    # saved tables: coefficient of p^(E-j) q^j is M_j
    for name, w, h, sites, sc, K in [('face-4x6', 4, 6, [(1, 2), (2, 2), (2, 3), (1, 3)], None, 38),
                                     ('three-9x15', 9, 15, [(2, 7), (5, 7)], pair_score(0, 1, True), 11),
                                     ('two-11x17', 11, 17, [(4, 8), (6, 8)], pair_score(0, 1, True), 11),
                                     ('near-12x21', 12, 21, [(5, 10), (6, 10)], pair_score(0, 1, False), 11),
                                     ('reflect-2-7x23', 7, 23, [(3, 8), (3, 10), (3, 11), (3, 13)], four_score('min'), 12)]:
        if sc is None:
            sc = four_score('min', planar=True)
        E = nedges(w, h)
        tab = [int(l.split()[1]) for l in (DATA / f'{name}.tsv').read_text().splitlines()]
        assert totals(sweep(w, h, sites, K), sc, K) == [tab[E - j] for j in range(K + 1)], name
        print(f'saved table {name} agrees for j <= {K} closed edges', flush=True)


if __name__ == '__main__':
    main()
