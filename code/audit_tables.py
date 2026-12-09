"""Independent checks on reliability counts, using perimeter contraction at input."""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))  # allow running with python3 -I
import argparse
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import subprocess

from check import boxes, counts


def graph(width,height,terminals,wired):
    def vertex(x,y):
        if wired and (x in (0,width-1) or y in (0,height-1)):
            return -1
        return y*width+x
    edges=[]
    for y in range(height):
        for x in range(width):
            u=vertex(x,y)
            if x:
                edges.append((vertex(x-1,y),u))
            if y:
                edges.append((vertex(x,y-1),u))
    return edges,tuple(vertex(x,y) for x,y in terminals)


def brute(edges,terminals):
    # Direct search on every edge subset, retaining loops and parallel edges.
    result=[0]*(len(edges)+1)
    source,target=terminals
    for k in range(len(edges)+1):
        for subset in combinations(edges,k):
            adjacent=defaultdict(list)
            for u,v in subset:
                adjacent[u].append(v)
                adjacent[v].append(u)
            reached={source}
            stack=[source]
            while stack:
                for v in adjacent[stack.pop()]:
                    if v not in reached:
                        reached.add(v)
                        stack.append(v)
            result[k]+=target in reached
    return result


def canonical(labels):
    rename={}
    return tuple(rename.setdefault(label,len(rename)) for label in labels)


def evaluate(edges,terminals,odds):
    # An edge-ordered sweep. The two terminals persist from the start.
    # Other vertices retire immediately after their last incident edge.
    active=list(dict.fromkeys(terminals))
    states={tuple(range(len(active))):1}
    last={v:i for i,e in enumerate(edges) for v in e}
    for i,(u,v) in enumerate(edges):
        old_width=len(active)
        for z in (u,v):
            if z not in active:
                active.append(z)
        iu,iv=active.index(u),active.index(v)
        keep=[j for j,z in enumerate(active) if z in terminals or last[z]>i]
        following=defaultdict(int)
        for before,weight in states.items():
            next_label=max(before)+1
            state=before+tuple(range(next_label,next_label+len(active)-old_width))
            first,second=state[iu],state[iv]
            restricted=[state[j] for j in keep]
            after=canonical(restricted)
            if first==second:
                following[after]+=(1+odds)*weight
            else:
                following[after]+=weight
                joined=canonical(first if z==second else z for z in restricted)
                following[joined]+=odds*weight
        states=following
        active=[active[j] for j in keep]
    return states.get((0,)*len(active),0)


def small(frontier,component):
    for w,h in [(2,3),(3,3),(3,4)]:
        a=w//2
        for t,y,cut in [(0,1,w-1),(w-1,1,a-1 if a else 0)]:
            if (a>cut or t>cut) and y==0:
                continue
            terminals=[(a,y-int(a>cut)),(t,y-int(t>cut))]
            for bc in ('free','wired'):
                edges,pts=graph(w,h,terminals,bc=='wired')
                direct=brute(edges,pts)
                args1=[w,h,*terminals[0],*terminals[1],bc,'poly']
                args2=[w,h,y,a,t,cut,bc,'poly']
                for exe,args in ((frontier,args1),(component,args2)):
                    raw=subprocess.check_output([str(exe),*map(str,args)])
                    assert direct==[int(line.split()[1]) for line in raw.splitlines()]
                assert evaluate(edges,pts,3)==sum(v*3**k for k,v in enumerate(direct))
    print('small boxes: integer polynomials agree with exhaustive edge-subset BFS',flush=True)


def stored(only_offsets):
    for box in boxes():
        tag=box['name']
        if only_offsets and not tag.startswith('offset-'):
            continue
        w,h,x1,y1,x2,y2=map(int,[box[k] for k in ('width','height','x1','y1','x2','y2')])
        edges,pts=graph(w,h,[(x1,y1),(x2,y2)],box['boundary']=='wired')
        odds=3
        actual=evaluate(edges,pts,odds)
        assert actual==sum(v*odds**i for i,v in enumerate(counts(box))),tag
        print(f'{tag}: independent edge sweep agrees at odds {odds}',flush=True)


def fingerprints():
    data=Path(__file__).resolve().parents[1]/'data'
    with (data/'fingerprints.tsv').open() as source:
        for line in list(source)[1:]:
            name,odds,modulus,expected=line.split()
            odds,modulus,expected=map(int,(odds,modulus,expected))
            value=0
            for row in reversed((data/(name+'.tsv')).read_text().splitlines()):
                value=value*odds+int(row.split()[1])
                if modulus:
                    value%=modulus
            assert value==expected, name
            print(f'{name}: stored polynomial agrees with independent evaluation')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--small',nargs=2,type=Path,metavar=('FRONTIER','COMPONENTS'))
    parser.add_argument('--offsets',action='store_true')
    parser.add_argument('--all-saved',action='store_true',help='slow for the largest box')
    parser.add_argument('--fingerprints',action='store_true',help='check the larger tables against independently computed values')
    args=parser.parse_args()
    if args.fingerprints:
        fingerprints()
    if args.small:
        small(*(path.resolve() for path in args.small))
    if args.offsets or args.all_saved:
        stored(args.offsets and not args.all_saved)
