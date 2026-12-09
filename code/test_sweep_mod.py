"""Brute-force validation of sweep_mod.cpp on small rectangles (all edge subsets).

Usage: python3 -I test_sweep_mod.py path/to/sweep_mod
"""
import itertools, random, subprocess, sys

P = (1 << 61) - 1


def set_partitions(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for part in set_partitions(rest):
        for i in range(len(part)):
            yield part[:i] + [[first] + part[i]] + part[i + 1:]
        yield [[first]] + part


def score(mode, cls, flag):
    # cls[i]: box cluster of mark i; flag[i]: that cluster meets the perimeter
    if mode == 'free2':
        return int(cls[0] == cls[1])
    if mode == 'wired2':
        return int(cls[0] == cls[1] or (flag[0] and flag[1]))
    blocks = sorted(set(cls))
    perim = [b for b in blocks if flag[cls.index(b)]]
    inner = [b for b in blocks if b not in perim]
    best = None
    # lattice partitions: inner box blocks stay alone, perimeter blocks may be grouped
    for grouping in set_partitions(perim):
        gid = {}
        for g, grp in enumerate(grouping):
            for b in grp:
                gid[b] = ('p', g)
        for b in inner:
            gid[b] = ('i', b)
        z = [gid[c] for c in cls]
        if mode == 'face' and z[0] == z[2] and z[1] == z[3] and z[0] != z[1]:
            continue
        v = (z[0] == z[1]) + (z[3] == z[2]) - (z[0] == z[2]) - (z[3] == z[1])
        best = v if best is None else min(best, v)
    return best


def brute(w, h, mode, marks, t):
    verts = [(x, y) for y in range(h) for x in range(w)]
    idx = {v: i for i, v in enumerate(verts)}
    edges = []
    for (x, y) in verts:
        if x:
            edges.append((idx[(x - 1, y)], idx[(x, y)]))
        if y:
            edges.append((idx[(x, y - 1)], idx[(x, y)]))
    per = [x in (0, w - 1) or y in (0, h - 1) for (x, y) in verts]
    total = 0
    for mask in range(1 << len(edges)):
        par = list(range(len(verts)))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a
        k = 0
        for j, (a, b) in enumerate(edges):
            if mask >> j & 1:
                k += 1
                ra, rb = find(a), find(b)
                if ra != rb:
                    par[ra] = rb
        fl = {}
        for i in range(len(verts)):
            if per[i]:
                fl[find(i)] = True
        cls = [find(idx[m]) for m in marks]
        flag = [fl.get(c, False) for c in cls]
        total = (total + score(mode, cls, flag) * pow(t, k, P)) % P
    return total


def main():
    exe = sys.argv[1]
    rng = random.Random(20261208)
    cases = [
        (3, 3, 'free2', [(1, 1), (2, 1)]), (3, 4, 'free2', [(0, 0), (2, 3)]),
        (4, 3, 'wired2', [(1, 1), (2, 1)]), (3, 4, 'wired2', [(1, 1), (1, 2)]),
        (4, 3, 'wired2', [(0, 1), (2, 1)]), (2, 5, 'free2', [(0, 1), (1, 3)]),
        (3, 4, 'face', [(1, 1), (2, 1), (2, 2), (1, 2)]),
        (4, 3, 'face', [(1, 0), (2, 0), (2, 1), (1, 1)]),
        (3, 4, 'four', [(1, 0), (1, 1), (1, 2), (1, 3)]),
        (2, 6, 'four', [(0, 0), (0, 2), (0, 3), (0, 5)]),
        (3, 5, 'four', [(1, 0), (1, 1), (1, 3), (1, 4)]),
        (4, 3, 'four', [(0, 1), (1, 1), (2, 2), (3, 1)]),
    ]
    for w, h, mode, marks in cases:
        for _ in range(2):
            t = rng.randrange(2, P)
            args = [exe, str(w), str(h), mode, str(t)] + [str(c) for m in marks for c in m]
            got = int(subprocess.check_output(args, stderr=subprocess.DEVNULL))
            want = brute(w, h, mode, marks, t)
            assert got == want, (w, h, mode, marks, got, want)
        print('agree', w, h, mode, marks, flush=True)


if __name__ == '__main__':
    main()
