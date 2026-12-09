"""Direct edge sweep for the four terminals bordering a single square face."""
from collections import defaultdict
from itertools import product
from fractions import Fraction as F
from math import comb
from pathlib import Path

DATA=Path(__file__).resolve().parents[1]/'data'
PARTS=[z for z in product(range(4),repeat=4)
       if z[0]==0 and all(z[i]<=1+max(z[:i]) for i in range(1,4))
       and not(z[0]==z[2] and z[1]==z[3] and z[0]!=z[1])]


def score(blocks,perimeter,average=False):
    def admissible(z):
        return all((z[i]==z[j] if blocks[i]==blocks[j] else
                    (blocks[i] in perimeter and blocks[j] in perimeter) or z[i]!=z[j])
                   for j in range(4) for i in range(j))
    def value(z):
        if average:
            return sum(z[i]==z[(i+1)%4] for i in range(4))-2*((z[0]==z[2])+(z[1]==z[3]))
        return (z[0]==z[1])+(z[2]==z[3])-(z[0]==z[2])-(z[1]==z[3])
    return min(value(z) for z in PARTS if admissible(z))


def check_box(w,h):
    c=(w-2)//2+w*((h-2)//2)
    terminals=[c,c+1,c+w+1,c+w]
    boundaries={y*w+x for y in range(h) for x in range(w) if x in (0,w-1) or y in (0,h-1)}
    edges=[]
    for y,x in product(range(h),range(w)):
        v=w*y+x
        if x:edges.append((v-1,v))
        if y:edges.append((v-w,v))
    E=len(edges)
    bits=E+4
    last={v:i for i,e in enumerate(edges) for v in e}
    active=terminals.copy()
    # Partition blocks carry a Boolean perimeter flag.
    states={tuple((i,v in boundaries) for i,v in enumerate(active)):1}
    for i,(u,v) in enumerate(edges):
        added=[z for z in (u,v) if z not in active]
        active.extend(added)
        iu,iv=active.index(u),active.index(v)
        keep=[j for j,z in enumerate(active) if z in terminals or last[z]>i]
        next_states=defaultdict(int)
        for old,weight in states.items():
            k=max(a for a,b in old)+1
            state=old+tuple((k+j,z in boundaries) for j,z in enumerate(added))
            for opened in (False,True):
                a,b=state[iu],state[iv]
                merged=(a[0],a[1] or b[1])
                restricted=[merged if opened and state[j] in (a,b) else state[j] for j in keep]
                rename={}
                key=tuple((rename.setdefault(label,len(rename)),hit) for label,hit in restricted)
                next_states[key]+=weight<<(bits*opened)
        states=next_states
        active=[active[j] for j in keep]
    packed=2*((1<<bits)+1)**E
    for terminal_state,weight in states.items():
        packed+=weight*score([a for a,b in terminal_state],{a for a,b in terminal_state if b})
    expected=[int(line.split()[1]) for line in (DATA/f'face-{w}x{h}.tsv').read_text().splitlines()]
    actual=[((packed>>(bits*k))&((1<<bits)-1))-2*comb(E,k) for k in range(E+1)]
    assert actual==expected
    assert actual[:1]+actual[-6:]==[0]*7
    minimum=min(F(actual[k],2*comb(E-7,k-1)) for k in range(1,E-5))
    assert any(actual[k]>minimum*2*comb(E-7,k-1) for k in range(1,E-5))
    print(f'{w}x{h} face, degree {E}: independent exact table agrees, minimum = {minimum}')
    return minimum


def short_table():
    # Keep the four sides and one length-three outside detour per side.
    # Two spokes per corner are the only possible exits from this local graph.
    cache={}
    counts=[0]*17
    for mask in range(1<<16):
        joins=flags=0
        for i in range(4):
            side=(mask>>(4*i))&15
            if (side&1) or (side&14)==14:joins|=1<<i
            if side&2:flags|=1<<i
            if side&8:flags|=1<<((i+1)%4)
        if (joins,flags) not in cache:
            labels=list(range(4))
            for i in range(4):
                if joins>>i&1:
                    a,b=labels[i],labels[(i+1)%4]
                    labels=[a if t==b else t for t in labels]
            exposed={labels[i] for i in range(4) if flags>>i&1}
            cache[joins,flags]=score(labels,exposed,average=True)
        counts[bin(mask).count("1")]+=cache[joins,flags]
    assert counts==[0,4,36,108,140,72,32,108,150,76,8,0,0,0,0,0,0]
    print('16-bond four-direction average:',*counts)


if __name__=='__main__':
    short_table()
    check_box(4,4)
    assert check_box(4,6)==1
