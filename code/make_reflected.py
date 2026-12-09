"""Reconstruct signed counts for the four-terminal lower bound."""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))  # allow running with python3 -I
import argparse
from math import comb
from pathlib import Path
from make_table import reconstruct


def build(executable, w, h, n, x, passes):
    E=w*(h-1)+h*(w-1)
    bits=E+4
    packed=reconstruct(executable,list(map(str,[w,h,n,x])),passes,bits*(E+1))
    mask=(1<<bits)-1
    out=[]
    for k in range(E+1):
        count=(packed & mask)-2*comb(E,k)
        assert abs(count)<=2*comb(E,k)
        out.append(count)
        packed >>= bits
    assert packed==0
    return out


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('executable',type=Path)
    for param in ('w','h','n','x','passes'):
        ap.add_argument(param,type=int)
    args=ap.parse_args()
    for k,weight in enumerate(build(args.executable.resolve(),args.w,args.h,args.n,args.x,args.passes)):
        print(k,weight,sep='\t')
