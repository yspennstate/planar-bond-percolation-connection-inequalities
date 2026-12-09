# Programs for "Strict inequalities between connection probabilities of nearby vertices in planar bond percolation"

All Python scripts run with Python 3.8 or later and only the standard library. They are meant
to be run as `python3 -I code/<script>.py` from the directory that contains `main.tex`; they find
`data/` relative to their own location.

## Certificates used in the proofs (exact integer / rational arithmetic)

| script | what it checks | paper |
|---|---|---|
| `check.py` | the eight degree-471 comparisons for Theorem 1.1 (axis 2, axis 3, `‖z‖∞ ≥ 4` via `A(p)^2`, offsets (2,1),(2,2),(3,1),(3,2),(3,3)), then calls `check_face.py` for (1,1). Output: `data/box-checks.txt` | Section 3, Remark 3.2 |
| `check.py --axis-only` | the smaller 10×17 comparisons (b = 0.46703, 0.48959, 0.33147); the last line prints the common constant rounded down to 9 decimals | Remark 3.3 |
| `check.py --rectangular-diagonal` | the free-versus-wired diagonal comparison (b = 0.0199398) | Remark 3.3 |
| `check_face.py` | recomputes the plaquette tables `face-4x6` and `face-4x4` exactly and checks the (1,1) certificate (minimum 1, resp. 13947/38896). Output: `data/face-checks.txt` | Section 4, Remark 4.2 |
| `check_reflected.py` | four-site certificate for Theorem 1.2 (normalised minimum 0.8710296796 at degree 292, 1 at degree 400). Output: `data/reflected-checks.txt`. With `--small path/to/reflected` it also compares `reflected.cpp` with exhaustive enumeration | Section 5, Remark 5.1 |
| `expand_lower.py` | q-expansions of the certified lower bounds near p = 1 | Remark 5.2 |
| `expand_two_sided.py` (uses `qseries.py`) | exact truncated q-expansions near p = 1 of the two-sided free/wired bounds: t(e)-t(2e) (12×21 and 11×17 boxes), t(2e)-t(3e) (minimum and maximum of V_4 over admissible partitions, 13×23 box; also the 7×23 box B_5), t(3e)-t(4e) (15×15 box). `qseries.py` is a vertex-by-vertex transfer matrix that counts edge sets by their number of closed edges j ≤ K and discards states with more than K closed edges. Output: `data/expand-two-sided.txt`. `--test` compares `qseries.py` with brute force on 8 small boxes and with the saved tables `face-4x6` (all coefficients), `three-9x15`, `two-11x17`, `near-12x21` (j ≤ 11) and `reflect-2-7x23` (j ≤ 12); output `data/expand-two-sided-test.txt` | Remark 5.2, Open problem 3 |
| `witness.py` | the p = 1/10 witness: t(5,0) ≤ 151986839/9100000000000 < 1.7e-5 and t(3,3) ≥ 181/10^7 | Proposition 1.4, Remark 6.1 |

## Programs that computed the tables (need GMP: `g++ -O3 -std=c++17 X.cpp -lgmpxx -lgmp`)

| program | tables |
|---|---|
| `frontier.cpp` | `offset-*-9x15` (direct connectivity sweep) |
| `components.cpp` + `make_table.py` | `near-10x17`, `near-12x21` (5 modular passes), `two-11x17`, `three-9x15`, `arm-8x15`, `diag-11x21` (component-count identity) |
| `reflected.cpp` + `make_reflected.py` | `reflect-2-7x23` (`reflected 7 23 2 3 poly`); the program also has a face mode (`n = face`). The face tables are in any case recomputed exactly by `check_face.py` |
| `reproduce.py` | regenerates the tables listed in `data/boxes.tsv` and compares every coefficient |
| `audit_tables.py`, `audit_reflected.cpp` | the original author's brute-force controls |

These were not rerun for the paper (GMP headers were not available on the machine used for the
final checks); their outputs were checked independently as below.

## Independent check of every table (no GMP needed)

| file | role |
|---|---|
| `sweep_mod.cpp` | separate transfer-matrix sweep, values modulo 2^61−1 at a given odds s; scores `free2`, `wired2`, `four`, `face`. Build: `g++ -O2 -std=c++17 sweep_mod.cpp -o sweep_mod` |
| `test_sweep_mod.py` | compares `sweep_mod` with brute force over all edge subsets on 12 small boxes: `python3 -I code/test_sweep_mod.py ./sweep_mod` |
| `verify_tables_mod.py` | evaluates each saved table at random s modulo 2^61−1 and compares with `sweep_mod`: `python3 -I code/verify_tables_mod.py ./sweep_mod [names] --points K`. Log: `data/verify-tables-mod.log` |

## Monte Carlo (evidence only, not used in proofs)

| file | role |
|---|---|
| `critical.cpp` | (Remark 7.2) samples the four-site observable in a 160×160 box for 3 ≤ n ≤ 20 with a coupling over p (4096 bins); `critical audit SEED` runs internal consistency checks |
| `summarize_critical.py` | empirical Bernstein bounds (Maurer–Pontil, Theorem 4) with a union bound at level 0.999 from `data/critical-totals.tsv`; output `data/critical-bands.tsv` |

## Files not used in the paper

| file | role |
|---|---|
| `check_contours.py` | numerical side lemmas for a high-density argument that is not part of the paper (see the open problems); kept only for completeness. Run `python3 -I code/check_contours.py`; output `data/contour-checks.txt` |
| `data/contour-checks.txt` | output of `check_contours.py` (ratios for the high-density argument, the radial witness bounds of Proposition 1.4, and the strip expansions); not used in any proof |
| `data/fingerprints.tsv` | stored values of the polynomials `diag-11x21` (exactly, at odds 2), `reflect-2-7x23` and `near-12x21` (modulo 10^9+7, at odds 872963), from the original author's controls. `python3 -I code/audit_tables.py --fingerprints` (pure Python, no GMP) evaluates the saved tables and compares; all three agree. Not used in any proof |

## Changes made for the paper

`check_face.py` and `check_reflected.py` used `int.bit_count` (Python ≥ 3.10); it was replaced by
`bin(x).count("1")`. Scripts that import sibling modules now add their own directory to
`sys.path`, so that they run under `python3 -I`.

`check.py` now prints the final constant as a decimal rounded down to 9 places instead of an
unreduced fraction; the output of the default run (`data/box-checks.txt`) is unchanged.
`qseries.py` and `expand_two_sided.py` were added for the two-sided expansions of Remark 5.2.
