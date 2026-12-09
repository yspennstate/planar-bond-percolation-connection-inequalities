"""Regenerate selected coefficient tables and compare each integer with the saved file."""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))  # allow running with python3 -I
import argparse
from pathlib import Path
import subprocess

from check import boxes, counts
from make_table import compute


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('frontier',type=Path)
    parser.add_argument('components',type=Path)
    parser.add_argument('names',nargs='*',help='default is every box')
    args=parser.parse_args()
    manifest=boxes()
    known={b['name'] for b in manifest}
    if unknown:=set(args.names)-known:
        parser.error(f'unknown box names: {sorted(unknown)}')
    for b in manifest:
        if args.names and b['name'] not in args.names:
            continue
        w,h,x,y,u,v=map(int,(b[s] for s in ('width','height','x1','y1','x2','y2')))
        if b['method']=='components':
            cut=int(b['cut'])
            row=y+int(x>cut)
            assert v==row-int(u>cut)
            params=[*map(str,[w,h,row,x,u,cut]),b['boundary']]
            generated=compute(args.components.resolve(),params,int(b['passes']))
        else:
            out=subprocess.check_output([str(args.frontier.resolve()),*map(str,[w,h,x,y,u,v]),
                                         b['boundary'],'poly'])
            generated=[int(line.split()[1]) for line in out.splitlines()]
        assert generated==counts(b), b['name']
        print(f"{b['name']}: every coefficient matches",flush=True)


if __name__=='__main__':
    main()
