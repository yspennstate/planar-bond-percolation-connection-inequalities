"""Expansion near p = 1 (q = 1-p -> 0) of the certified lower bounds.

Prints the first coefficients c_j in  lower bound = sum_j c_j q^j  for
  t(e)-t(2e) >= P_free(12x21) - P_wired(11x17),
  t(e)-t(3e) >= P_free(12x21) - P_wired(9x15),
  t(2e)-t(3e) >= (1/2) * signed four-site polynomial (7x23).
Run: python3 -I expand_lower.py
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
from fractions import Fraction as F
from math import comb
from check import DATA, boxes, counts, elevate


def q_expansion(coeffs, terms=4):
    # sum_k a_k p^k q^(D-k) with p = 1-q; return coefficients of q^0..q^(J-1)
    D = len(coeffs) - 1
    J = 12
    out = [F(0)] * J
    for j in range(J):
        a = coeffs[D - j]
        if a == 0:
            continue
        # (1-q)^(D-j) q^j
        for i in range(J - j):
            out[j + i] += a * (-1) ** i * comb(D - j, i)
    return out


def main():
    tab = {b['name']: counts(b) for b in boxes()}
    near = tab['near-12x21']
    for name, up in (('t(e)-t(2e)', tab['two-11x17']), ('t(e)-t(3e)', tab['three-9x15'])):
        D = len(near) - 1
        d = [x - y for x, y in zip(near, elevate(up, D))]
        ex = q_expansion(d)
        print(name, 'lower bound =', ' + '.join(f'({c})q^{j}' for j, c in enumerate(ex) if c)[:200])
    four = [int(l.split()[1]) for l in (DATA / 'reflect-2-7x23.tsv').read_text().splitlines()]
    ex = q_expansion([F(x, 2) for x in four])
    print('t(2e)-t(3e)', 'lower bound =', ' + '.join(f'({c})q^{j}' for j, c in enumerate(ex) if c)[:200])


if __name__ == '__main__':
    main()
