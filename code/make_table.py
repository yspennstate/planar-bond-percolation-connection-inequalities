"""Generate exact reliability counts for a rectangular box, optionally in memory-limited passes."""
import argparse
from math import comb, gcd
from pathlib import Path
import subprocess
import sys


def reconstruct(executable, args, passes, total_bits):
    # The caller supplies a strict power-of-two upper bound on the packed value.
    limit = 64 * ((total_bits // passes + 256 + 63) // 64)
    offsets = [0] + [s * j for j in range(1, 33) for s in (1, -1)]
    value, modulus = 0, 1
    for i, off in enumerate(offsets[:passes], 1):
        mod = (1 << limit) - off
        raw = subprocess.check_output([executable, *args, 'mod', str(limit), str(off)])
        residue = int(raw, 16)
        common = gcd(mod, modulus)
        quotient, rem = divmod(residue - value, common)
        assert rem == 0
        factor = mod // common
        adjustment = quotient * pow(modulus // common, -1, factor) % factor
        value += modulus * adjustment
        modulus *= factor
        assert value % mod == residue
        print(f'pass {i}/{passes} complete', file=sys.stderr, flush=True)
    assert modulus > (1 << (total_bits))
    return value


def compute(executable, box, passes):
    width, height = map(int, box[:2])
    edges = (width - 1) * height + (height - 1) * width
    if passes == 1:
        out = subprocess.check_output([executable, *box, 'poly'], text=True)
        rows = [tuple(map(int, line.split())) for line in out.splitlines()]
        assert [k for k, _ in rows] == list(range(edges + 1))
        return [v for _, v in rows]

    bits = edges + 1
    value = reconstruct(executable, box, passes, bits*bits)
    mask = (1 << bits) - 1
    counts = [(value >> (bits * k)) & mask for k in range(edges + 1)]
    assert value >> (bits * bits) == 0
    return counts


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('executable', type=Path)
    ap.add_argument('box', nargs=7, metavar='BOX_ARG',
                    help='width height row left right cut boundary')
    ap.add_argument('--passes', default=1, type=int, choices=range(1, 66))
    args = ap.parse_args()
    counts = compute(args.executable.resolve(), args.box, args.passes)
    for k, value in enumerate(counts):
        assert 0 <= value <= comb(len(counts) - 1, k)
        print(f'{k}\t{value}')


if __name__ == '__main__':
    main()
