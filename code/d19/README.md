# Programs for type D19

These programs support [`../../notes/d19.md`](../../notes/d19.md). With them, a projective plane of order 20 is shown to have no collineation of order 19 inverted by an involution. N = n − 1 is the order of σ; the plane has order n = N + 1.

## Build

Any C compiler with `__builtin_popcountll` works (gcc or clang):

```
gcc -O2 -o d19     d19.c
gcc -O2 -o d19b    d19b.c
gcc -O2 -o dsearch dsearch.c
gcc -O2 -o dcheck  dcheck.c
```

On Windows the programs lower their own priority to Idle and print `priority class = 0x40` first. Elsewhere that line is absent. The Python scripts need Python ≥ 3.8 (they use `pow(x, -1, N)`) and no packages. Run everything from this folder.

## n = 20 (N = 19): no solution

| command | key output | time |
|---|---|---|
| `./d19 19 0 0` | `row-0 patterns: 1880 (canonical under 18 multipliers: 112)`<br>`all row-0 choices done: 1880 choices, nodes=1880, sols=0` | 4 s |
| `D19_NOCOL=1 ./d19 19 0 0` (no column pruning) | `all row-0 choices done: 1880 choices, nodes=1880, sols=0` | 3 s |
| `./d19 19 0 1` (row 0 canonical) | `all row-0 choices done: 112 choices, nodes=112, sols=0` | < 1 s |
| `./d19b 19` | `w=0: rows 25905, self-consistent 1880` (same for every w)<br>`done: nodes=1 sols=0` | 4 s |
| `./dsearch 19 0` | `N=19 n=20 sym=0: row0=1880 nodes=60536719 sols=0` | 74 s |
| `./dsearch 19 1` | `N=19 n=20 sym=1: row0=1880 nodes=3638157 sols=0` | 4 s |
| `./dcheck 19 1` | `dcheck N=19 n=20 sym=1: col0=1880 nodes=98234800 sols=0` | 38 s |

Times are on one core at idle priority.

### Certificate

```
D19_CERT=cert19.txt ./d19 19 3 0
python cert_check.py 19
```

- The first command prints how many shifts r are empty for each of the 112 canonical row-0 patterns: between 6 and 18 of them, with `total candidates over all canonical row 0 and shifts: 648`.
- It also writes [`cert19.txt`](cert19.txt): 1880 lines `pattern | r`, where no pattern in row r is compatible with the given row 0.
- The file in this folder is identical to a fresh one.
- `cert_check.py` enumerates the patterns with its own code and checks every line. It prints:

```
patterns 1880
all 1880 patterns: some shift has no compatible row -> no table A (N=19)
```

## Controls (n = 4, 6, …, 18)

```
for N in 3 5 7 9 11 13 15; do ./d19 $N 0 0; ./d19b $N; ./dsearch $N 0; ./dcheck $N 0; done
./dsearch 17 0
./dcheck 17 1
```

| N (n) | `d19` sols | `d19b` sols | `dsearch` nodes / sols | `dcheck` nodes / sols |
|---|---|---|---|---|
| 3 (4) | 1 | 1 | 6 / 1 | 6 / 1 |
| 5 (6) | 0 | 0 | 4 / 0 | 4 / 0 |
| 7 (8) | 2 | 2 | 65 / 2 | 95 / 2 |
| 9 (10) | 0 | 0 | 36 / 0 | 46 / 0 |
| 11 (12) | 0 | 0 | 294 / 0 | 645 / 0 |
| 13 (14) | 0 | 0 | 1652 / 0 | 4947 / 0 |
| 15 (16) | 2 | 2 | 33527 / 2 | 298135 / 2 |
| 17 (18) | — | — | 1793064 / 0 | 1978639 / 0 (sym 1) |

### Solutions and their check

The solution files were made by:

```
D19_DUMP=1  ./d19 N 0 0      > sol_a_N.txt
D19B_DUMP=1 ./d19b N         > sol_b_N.txt
./dsearch N 0 -1 1           > sol_d_N.txt      (N = 3, 7, 15)
```

They are checked by:

```
python verify.py sol_a_15.txt      # also sol_a_3, sol_a_7, sol_b_3, sol_b_7, sol_b_15
python check_d.py sol_d_15.txt     # also sol_d_3, sol_d_7
python check_d.py                  # PG(2,q), q = 4..64, satisfies the conditions of dsearch
```

- `verify.py` prints, for each solution, `N=15 solution: projective plane of order 16, sigma/iota OK, iota elation`.
- `check_d.py` prints, for each solution, `N=15 conditions True plane True`, and, with no argument, `PG(2,q): N=... conditions True rebuild True ...` for q = 4, 8, 16, 32, 64.

## n = 24 (N = 23), one program only

```
./d19 23 0 1
```

It prints `row-0 patterns: 56704 (canonical under 22 multipliers: 2582)` and `all row-0 choices done: 2582 choices, nodes=2585, sols=0`, in 105 s. No second program was run for N = 23.

## Files

| file | content |
|---|---|
| `d19.c` | search over the table T (patterns per row, pairwise compatibility, clique search). Modes 0 (full), 1 (Knuth estimate), 2 (resumable), 3 (statistics, certificate). |
| `d19b.c` | separate search with lines as pairs (c₁, c₂); no patterns or classes |
| `dsearch.c` | search over the array d[t][p], row by row |
| `dcheck.c` | search over the array d[t][p], column by column, using only the plane axioms |
| `verify.py` | rebuilds the plane from `d19`/`d19b` solutions and checks it |
| `check_d.py` | checks PG(2,q) against the conditions; rebuilds planes from `dsearch` solutions |
| `cert_check.py` | checks `cert19.txt` |
| `cert19.txt` | the two-row certificate for N = 19 |
| `sol_a_*.txt`, `sol_b_*.txt`, `sol_d_*.txt` | solutions for N = 3, 7, 15 from `d19`, `d19b`, `dsearch` |

Code license: MIT, see [`../LICENSE`](../LICENSE).
