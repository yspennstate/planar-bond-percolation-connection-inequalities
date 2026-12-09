"""Check the signs of every coefficient using saved integer counts."""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))  # allow running with python3 -I
import argparse
import csv
from fractions import Fraction
from math import comb
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/'data'


def boxes():
    with (DATA/'boxes.tsv').open() as source:
        return list(csv.DictReader(source, delimiter='\t'))


def counts(box):
    pairs = [tuple(map(int, line.split())) for line in
             (DATA/(box['name']+'.tsv')).read_text().splitlines()]
    w,h = int(box['width']),int(box['height'])
    edges = w*(h-1)+h*(w-1)
    assert [i for i,a in pairs] == list(range(edges+1))
    assert all(0 <= a <= comb(edges,i) for i,a in pairs)
    return [a for _,a in pairs]


def multiply(a,b):
    out = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j] += x*y
    return out


def elevate(a, degree):
    extra = degree-len(a)+1
    return multiply(a, [comb(extra,i) for i in range(extra+1)])


def certificate(lower,upper,name):
    degree = max(len(lower),len(upper))-1
    diff = [x-y for x,y in zip(elevate(lower,degree),elevate(upper,degree))]
    assert min(diff)>=0, (name, 'negative coefficient', [i for i,v in enumerate(diff) if v<0])
    support = [i for i,v in enumerate(diff) if v]
    assert support == list(range(1,degree-5)), (name,support)
    # A quantitative bound results by dividing out p*(1-p)^6 and using
    # sum_k binom(degree-7,k) p^k (1-p)^(degree-7-k) = 1.
    ratio,k = min((Fraction(diff[k],comb(degree-7,k-1)),k) for k in support)
    assert any(diff[k] > ratio*comb(degree-7,k-1) for k in support)
    at_half = Fraction(sum(diff),2**degree)
    print(f'{name}\t{degree}\t{support[0]}..{support[-1]}\t{k}\t'
          f'{float(ratio):.9g}\t{float(at_half):.9g}')
    return ratio


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--axis-only', action='store_true')
    parser.add_argument('--rectangular-diagonal',action='store_true',
                        help='also check the alternate diagonal bound without a planar partition restriction')
    args=parser.parse_args()
    if args.axis_only and args.rectangular_diagonal:
        parser.error("the alternate diagonal needs the full set of rectangles")
    bs = boxes()
    tab = {b['name']:counts(b) for b in bs if not args.axis_only or b['name'] in
           {'two-11x17','three-9x15','arm-8x15','near-10x17'}}
    near=tab['near-10x17' if args.axis_only else 'near-12x21']
    comparisons = [('axis-2',near,tab['two-11x17']),('axis-3',near,tab['three-9x15']),
                   ('norm-at-least-4',near,multiply(tab['arm-8x15'],tab['arm-8x15']))]
    if not args.axis_only:
        comparisons.extend((name,near,table) for name,table in tab.items() if name.startswith('offset-'))

    print('case\tdegree\tpositive k\tminimizing k\tnormalized minimum\tbound at p=1/2')
    lower_bound = min(certificate(lo,hi,name) for name,lo,hi in comparisons)
    if not args.axis_only:
        from check_face import check_box
        lower_bound=min(lower_bound,check_box(4,6))
        assert lower_bound==1
    # rounded down to 9 decimals, so that the printed number is a valid lower bound
    shown = Fraction(lower_bound.numerator*10**9//lower_bound.denominator, 10**9)
    print('common multiple of p*(1-p)^6 is at least',f'{float(shown):.9g}')
    if args.rectangular_diagonal:
        certificate(tab['near-12x21'],tab['diag-11x21'],'alternate-diagonal')


if __name__=='__main__':
    main()
