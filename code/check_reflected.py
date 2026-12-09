"""Verify the reflected four-site sign certificate and small exhaustive controls."""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))  # allow running with python3 -I
import argparse
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb
from pathlib import Path
import subprocess

from check import DATA, elevate


def sign_certificate(table, n):
    counts=[int(line.split()[1]) for line in table.read_text().splitlines()]
    E=len(counts)-1
    assert all(abs(z)<=2*comb(E,k) for k,z in enumerate(counts))
    # The four-terminal payoff is twice the desired one-sided difference.
    last=2*n+4
    assert counts[:n]==[0]*n and counts[-last:]==[0]*last
    for degree in (E,400,2*E,4*E,8*E):
        if degree<E:
            continue
        lifted=elevate(counts,degree)
        lo=min(F(lifted[k],2*comb(degree-n-last,k-n)) for k in range(n,degree-last+1))
        if lo>0:
            print('signed curve degree',E,'certification degree',degree,
                  'minimum after division by endpoint factors',f'{float(lo):.10g}')
            if lo>=1:
                assert any(lifted[k]>2*comb(degree-n-last,k-n) for k in range(n,degree-last+1))
                return lo
    raise ValueError('A larger box or further sign analysis is needed')


@lru_cache(maxsize=None)
def outside_min(blocks,exposed):
    # Enumerate optional additional edges between exposed components. This is
    # independent of the restricted-growth enumeration used by the generator.
    possible=list(combinations(set(b for b,e in zip(blocks,exposed) if e),2))
    best=2
    for mask in range(1<<len(possible)):
        unions=list(range(4))
        for k,(a,b) in enumerate(possible):
            if mask>>k&1:
                old,new=unions[b],unions[a]
                unions=[new if v==old else v for v in unions]
        a,b,c,d=[unions[i] for i in blocks]
        best=min(best,(a==b)+(d==c)-(a==c)-(d==b))
    return best


def direct(w,h,n,x):
    edges=[(j*w+i,j*w+i+1) for j in range(h) for i in range(w-1)]
    edges += [(j*w+i,(j+1)*w+i) for j in range(h-1) for i in range(w)]
    boundary={j*w+i for j in range(h) for i in range(w)
              if j in (0,h-1) or i in (0,w-1)}
    start=(h-2*n-2)//2
    marks=[(start+t)*w+x for t in (0,n,n+1,2*n+1)]
    out=[0]*(len(edges)+1)
    for mask in range(1<<len(edges)):
        adjacency=[[] for _ in range(w*h)]
        for k,(a,b) in enumerate(edges):
            if mask>>k&1:
                adjacency[a].append(b)
                adjacency[b].append(a)
        ids={}
        touches=[]
        for z in marks:
            if z in ids:
                continue
            stack=[z]
            label=len(touches)
            ids[z]=label
            hit=False
            while stack:
                cur=stack.pop()
                hit |= cur in boundary
                for y in adjacency[cur]:
                    if y not in ids:
                        ids[y]=label
                        stack.append(y)
            touches.append(hit)
        rel=tuple(ids[z] for z in marks)
        out[bin(mask).count("1")]+=outside_min(rel,tuple(touches[i] for i in rel))
    return out


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--small',type=Path,help='compiled reflected executable')
    ap.add_argument('--table',type=Path)
    args=ap.parse_args()
    if args.small:
        for w,h,n,x in [(2,4,1,1),(2,6,2,0),(3,4,1,1)]:
            raw=subprocess.check_output([str(args.small.resolve()),*map(str,[w,h,n,x]),'poly'])
            assert direct(w,h,n,x)==[int(v.split()[1]) for v in raw.splitlines()]
            print('exhaustive signed counts agree', w,h,n,x,flush=True)
    if args.table or not args.small:
        sign_certificate(args.table or DATA/'reflect-2-7x23.tsv',2)


if __name__=='__main__':
    main()
