"""Compare every saved coefficient table with sweep_mod.cpp at random odds modulo 2^61-1.

Usage: python3 -I verify_tables_mod.py path/to/sweep_mod [names...] [--points K]
A wrong table of degree <= 471 agrees at a uniformly random point with
probability at most 471/(2^61-2) (Schwartz-Zippel).
"""
import argparse, csv, random, subprocess, time
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / 'data'
P = (1 << 61) - 1

# name -> (w, h, mode, marks); the first eleven are data/boxes.tsv
EXTRA = {
    'face-4x4': (4, 4, 'face', [(1, 1), (2, 1), (2, 2), (1, 2)]),
    'face-4x6': (4, 6, 'face', [(1, 2), (2, 2), (2, 3), (1, 3)]),
    'reflect-2-7x23': (7, 23, 'four', [(3, 8), (3, 10), (3, 11), (3, 13)]),
}


def manifest():
    out = {}
    with (DATA / 'boxes.tsv').open() as f:
        for b in csv.DictReader(f, delimiter='\t'):
            mode = 'free2' if b['boundary'] == 'free' else 'wired2'
            out[b['name']] = (int(b['width']), int(b['height']), mode,
                              [(int(b['x1']), int(b['y1'])), (int(b['x2']), int(b['y2']))])
    out.update(EXTRA)
    return out


def table_value(name, t):
    coeffs = [int(line.split()[1]) for line in (DATA / (name + '.tsv')).read_text().splitlines()]
    v = 0
    for a in reversed(coeffs):
        v = (v * t + a) % P
    return v, len(coeffs) - 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('exe')
    ap.add_argument('names', nargs='*')
    ap.add_argument('--points', type=int, default=3)
    ap.add_argument('--seed', type=int, default=8122026)
    a = ap.parse_args()
    boxes = manifest()
    rng = random.Random(a.seed)
    for name in (a.names or list(boxes)):
        w, h, mode, marks = boxes[name]
        E = w * (h - 1) + h * (w - 1)
        for _ in range(a.points):
            t = rng.randrange(2, P)
            want, deg = table_value(name, t)
            assert deg == E, (name, deg, E)
            start = time.time()
            got = int(subprocess.check_output([a.exe, str(w), str(h), mode, str(t)] +
                                              [str(c) for m in marks for c in m],
                                              stderr=subprocess.DEVNULL))
            assert got == want, (name, t, got, want)
            print(f'{name}\t{w}x{h}\t{mode}\tE={E}\tt={t}\tagree\t{time.time()-start:.1f}s', flush=True)


if __name__ == '__main__':
    main()
