"""Exact truncated expansion near p=1 of box polynomials.

For a box w x h with marked sites and a score function of the final
partition (components containing sites, with perimeter flags), compute
M_j = sum over edge sets with exactly j CLOSED edges of score, for j<=K,
by a vertex-by-vertex transfer matrix that discards states with more than K
closed edges.  Then sum_F score(F) p^{open} q^{closed}
 = sum_j M_j q^j (1-q)^{E-j} is known exactly modulo q^{K+1}.
"""
import sys
from math import comb
from itertools import combinations

def canon(labels, info):
    # relabel in order of first appearance; info: dict label->(mask,perim)
    m = {}
    out = []
    for l in labels:
        if l not in m:
            m[l] = len(m)
        out.append(m[l])
    inf = [None]*len(m)
    for l, k in m.items():
        inf[k] = info[l]
    return tuple(out), tuple(inf)

def sweep(w, h, sites, K):
    """sites: list of (x,y). returns dict final_components(tuple sorted of (mask,perim)) -> list counts[j]"""
    site_bit = {s: 1 << i for i, s in enumerate(sites)}
    def perim(x, y):
        return x == 0 or y == 0 or x == w-1 or y == h-1
    # state: (labels tuple len<=w, info tuple, closed tuple) ; counts list len K+1
    states = {((), (), ()): [1] + [0]*K}
    for y in range(h):
        for x in range(w):
            new = {}
            nb = site_bit.get((x, y), 0)
            npf = perim(x, y)
            for (labels, info, closed), cnt in states.items():
                L = list(labels)
                inf = {i: info[i] for i in range(len(info))}
                nl = len(info)
                inf[nl] = (nb, npf)
                # frontier: if y==0, labels has length x (cols 0..x-1 of row 0)
                # else labels has length w: cols 0..x-1 are row y, cols x..w-1 are row y-1
                down = L[x] if y > 0 else None
                left = L[x-1] if x > 0 else None
                choices = []
                edges = []
                if down is not None:
                    edges.append(down)
                if left is not None:
                    edges.append(left)
                for mask in range(1 << len(edges)):
                    nclosed = len(edges) - bin(mask).count('1')
                    # union-find on labels
                    par = {}
                    def find(a):
                        while par.get(a, a) != a:
                            a = par[a]
                        return a
                    for i, e in enumerate(edges):
                        if mask >> i & 1:
                            ra, rb = find(nl), find(e)
                            if ra != rb:
                                par[ra] = rb
                    choices.append((nclosed, par))
                for nclosed, par in choices:
                    def find(a):
                        while par.get(a, a) != a:
                            a = par[a]
                        return a
                    # merged info
                    ninf = {}
                    for l, (mk, pf) in inf.items():
                        r = find(l)
                        a, b = ninf.get(r, (0, False))
                        ninf[r] = (a | mk, b or pf)
                    NL = [find(l) for l in L]
                    nn = find(nl)
                    cl = list(closed)
                    if y > 0:
                        old = NL[x]
                        NL[x] = nn
                        if old not in NL:
                            mk, pf = ninf[old]
                            if mk:
                                cl.append((mk, pf))
                    else:
                        NL.append(nn)
                    if y == h-1 and x == w-1:
                        # close everything
                        seen = set()
                        for l in NL:
                            if l not in seen:
                                seen.add(l)
                                mk, pf = ninf[l]
                                if mk:
                                    cl.append((mk, pf))
                        NL = []
                    lab, nif = canon(NL, ninf)
                    key = (lab, nif, tuple(sorted(cl)))
                    tgt = new.get(key)
                    if tgt is None:
                        tgt = [0]*(K+1)
                        new[key] = tgt
                    for j in range(K+1-nclosed):
                        c = cnt[j]
                        if c:
                            tgt[j+nclosed] += c
            # drop zero states
            states = {k: v for k, v in new.items() if any(v)}
        # print(y, len(states), file=sys.stderr)
    res = {}
    for (lab, inf, cl), cnt in states.items():
        res[cl] = [a+b for a, b in zip(res.get(cl, [0]*(K+1)), cnt)]
    return res

# ---------- scores ----------
def comp_of(final, i):
    for idx, (mk, pf) in enumerate(final):
        if mk >> i & 1:
            return idx
    raise ValueError

def free2(final):
    return 1 if comp_of(final, 0) == comp_of(final, 1) else 0

def wired2(final):
    a, b = comp_of(final, 0), comp_of(final, 1)
    return 1 if a == b or (final[a][1] and final[b][1]) else 0

def set_partitions(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for p in set_partitions(rest):
        for i in range(len(p)):
            yield p[:i] + [[first] + p[i]] + p[i+1:]
        yield [[first]] + p

def zetas(final, nsites, crossing=None):
    per = [mk for mk, pf in final if pf]
    fixed = [mk for mk, pf in final if not pf]
    for p in set_partitions(per):
        blocks = fixed + [sum(b) for b in p]   # masks disjoint, so sum = OR
        cls = [None]*nsites
        for bi, mk in enumerate(blocks):
            for i in range(nsites):
                if mk >> i & 1:
                    cls[i] = bi
        if crossing is not None:
            (a, c), (b, d) = crossing
            if cls[a] == cls[c] and cls[b] == cls[d] and cls[a] != cls[b]:
                continue
        yield cls

def V(cls, pos_pairs, neg_pairs):
    return sum(cls[a] == cls[b] for a, b in pos_pairs) - sum(cls[a] == cls[b] for a, b in neg_pairs)

def four_score(kind, planar=False):
    # sites order a,b,c,d ; V = [a~b]+[d~c]-[a~c]-[d~b]
    pos = [(0, 1), (3, 2)]
    neg = [(0, 2), (3, 1)]
    cross = ((0, 2), (1, 3)) if planar else None
    def f(final):
        vals = [V(cls, pos, neg) for cls in zetas(final, 4, cross)]
        return min(vals) if kind == 'min' else max(vals)
    return f

def face_score(kind):
    # corners A,B,C,D cyclic ; V=[A~B]+[C~D]-[A~C]-[B~D]; exclude crossing {A,C},{B,D}
    pos = [(0, 1), (2, 3)]
    neg = [(0, 2), (1, 3)]
    def f(final):
        vals = [V(cls, pos, neg) for cls in zetas(final, 4, ((0, 2), (1, 3)))]
        return min(vals) if kind == 'min' else max(vals)
    return f

def totals(res, score, K):
    M = [0]*(K+1)
    for final, cnt in res.items():
        s = score(final)
        if s:
            for j in range(K+1):
                M[j] += s*cnt[j]
    return M

def expand(M, E, K):
    # sum_j M_j q^j (1-q)^(E-j) mod q^(K+1)
    out = [0]*(K+1)
    for j in range(K+1):
        if M[j]:
            for i in range(K+1-j):
                out[j+i] += M[j]*(-1)**i*comb(E-j, i)
    return out

def nedges(w, h):
    return w*(h-1)+h*(w-1)
