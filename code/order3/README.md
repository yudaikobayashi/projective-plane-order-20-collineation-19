# Programs for Theorem T3 (types B, A1, A7)

These programs support [`../../notes/order3.md`](../../notes/order3.md): for a collineation σ of order 19 of triangle type of a plane of order 20, no collineation of order 3 normalises ⟨σ⟩. N = n − 1 is the order of σ; α is the multiplier of the element of order 3 (α = 7 for N = 19, α = 2 for N = 7, α = 3 for N = 13).

| folder | type | program | role |
|---|---|---|---|
| [`b/`](b/) | B | `bsearch2` | row search |
| [`b_second/`](b_second/) | B | `bfree` | row search, written separately (no shared code) |
| [`a/`](a/) | A1, A7 | `asearch` | row search (derived from `bsearch2`) |
| [`a1_second/`](a1_second/) | A1 | `afm`, `rowcsp` | search through the orbit matrices |
| [`a7/`](a7/) | A7 | `rowside`, `cpsat20.py` | the fixed-row problem of the orbit matrix |

## Build

Any C compiler works (gcc or clang); on Windows the programs lower their own priority to Idle and print `priority class = 0x40` first. `bfree`, `afm`, `rowcsp` and `rowside` include `windows.h` and build as they are only on Windows.

```
gcc -O2 -o b/bsearch2        b/bsearch2.c
gcc -O2 -o b_second/bfree    b_second/bfree.c
gcc -O2 -o b_second/bfree_v2 b_second/bfree_v2.c
gcc -O2 -o a/asearch         a/asearch.c
gcc -O2 -o a1_second/afm     a1_second/afm.c
gcc -O2 -o a1_second/rowcsp  a1_second/rowcsp.c
gcc -O2 -o a7/rowside        a7/rowside.c
```

The Python scripts need Python ≥ 3.8; `a7/cpsat20.py` needs `ortools` and `psutil`, `a1_second/canon.py` needs `numpy`.

## Type B

### `bsearch2` ([`b/`](b/))

```
./bsearch2 19 7 done19_b2.txt >> run19_b2.log     # resumable: g already in done19_b2.txt are skipped
```

- [`b/run19_b2.log`](b/run19_b2.log) begins `N=19 alpha=7: orthomorphisms commuting with alpha: 5221, canonical: 939` and ends `all canonical g done: 939 g, nodes=58136163544, sols=0`.
- [`b/done19_b2.txt`](b/done19_b2.txt): one line `g nodes solutions` for each of the 939 g, all with 0 solutions.
- Controls: `./bsearch2 7 2 done7.txt` → `all canonical g done: 6 g, nodes=408, sols=10` ([`b/ctl7_b.log`](b/ctl7_b.log)); `python check_b.py 2 ctl7_b.log` rebuilds the 10 planes and prints `plane True rho collineation True` for each. `./bsearch2 13 3 done13.txt` → `all canonical g done: 40 g, nodes=214493, sols=0`. [`b/ctl19_b2_g0.log`](b/ctl19_b2_g0.log): the first g for N = 19 alone (timing).

### `bfree` ([`b_second/`](b_second/))

```
./bfree 19 2 0 0 1 done19.txt > run19.log        # mode 2: all canonical g, resumable
```

- [`b_second/run19.log`](b_second/run19.log) ends `all canonical g done: 939 g, nodes=171503704237, sols=0`. (It contains one failed start, `'bfree.exe' is not recognized`, before the real run.)
- [`b_second/done19.txt`](b_second/done19.txt): 939 lines, all with 0 solutions.
- `bfree.c` is the source of the binary that made this run. `bfree_v2.c` is a later version with options (`BF_DUMP=1` prints solutions); with no options set it gives the same per-g results (checked for N = 7 and 13).
- Controls: `./bfree 7 2 0 0 1 done7.txt` gives 10 solutions over 6 canonical g ([`b_second/done7.txt`](b_second/done7.txt)); `./bfree 13 2 0 0 1 done13.txt` gives 0 over 40 g, 393,775 nodes ([`b_second/done13.txt`](b_second/done13.txt)). `BF_DUMP=1 ./bfree_v2 7 0 -1 0 1 | python verify_plane.py` prints `planes verified: 10` (`verify_plane.py` shares no code with `bfree`).

## Types A1 and A7

### `asearch` ([`a/`](a/))

```
AS_FIX=1 ./asearch 19 7 done19_a1.txt >> run19_a1.log      # type A1: g with 1 fixed column
AS_FIX=7 ./asearch 19 7 done19_a7.txt >> run19_a7.log      # type A7: g with 7 fixed columns
```

- [`a/run19_a1.log`](a/run19_a1.log): `N=19 alpha=7: orthomorphisms g with g(-alpha g(x)) = alpha(x - g(x)): 297484, canonical: 16574`, then `fixed-column histogram (this session, all scanned g): 4:5981 7:7674 10:2256 13:210 16:7 19:1` and `all canonical g done: 445 g (of 16574 canonical, fix filter), nodes=1427010464, sols=0`. (The log has two sessions; the second skipped all g and printed the same last line.)
- [`a/done19_a1.txt`](a/done19_a1.txt): 445 lines, all with 0 solutions.
- The A7 run: [`a/run19_a7.log`](a/run19_a7.log) ends with `all canonical g done: 7674 g (of 16574 canonical, fix filter), nodes=49029856362, sols=0`; [`a/done19_a7.txt`](a/done19_a7.txt) lists the finished g. The run was resumed several times (finished 2026-12-27).
- Controls: `./asearch 7 2 done7.txt` → `all canonical g done: 6 g (of 6 canonical, fix filter), nodes=274, sols=4` ([`a/ctl7_a.log`](a/ctl7_a.log): 2 solutions with 7 fixed points, 2 with 1); `python check_a.py 2 ctl7_a.log` rebuilds the 4 planes (`plane True rho collineation True`, with the right number of fixed points). `./asearch 13 3 done13.txt` → `all canonical g done: 166 g (of 166 canonical, fix filter), nodes=371696, sols=0`.

### `afm` + `rowcsp` ([`a1_second/`](a1_second/))

Input: [`a1_second/rho_n20.json`](a1_second/rho_n20.json), the 500 orbit matrices A of type B/A1 for N = 19 with their classes of ρ (1011 pairs (A, ρ) in all). The orbit matrices come from a separate enumeration that is not included (see §5 of the note); `rho_prep.py` (with `canon.py`) made this file from that list.

```
FM_EXE=afm python run_fm.py n20 z19x7 1 2000000000 0 2     # part 0 of 2
FM_EXE=afm python run_fm.py n20 z19x7 1 2000000000 1 2     # part 1 of 2
```

- Results: [`a1_second/afm_n20_p0.jsonl`](a1_second/afm_n20_p0.jsonl), [`a1_second/afm_n20_p1.jsonl`](a1_second/afm_n20_p1.jsonl), one JSON line per (A, ρ), with logs `run_afm_n20_all_p*.log`. Together they cover all 1011 pairs (the first 20 were run earlier and are in the same files). Every line has `aborted 0` (no node limit was hit). Every line has `"all": 0` except `"i": 4, "k": 1`, which has one surviving label set (`"surv"`).
- The survivor: `python surv2lab.py n20 4 1 <file with the SURV line> lab_n20.json` gives [`a1_second/lab_n20.json`](a1_second/lab_n20.json) (key `n20_4_1_0`), and `python mkin_lab.py lab_n20.json n20_4_1_0 z19x7 n20 4 1 > in_lab_n20_410.txt` gives [`a1_second/in_lab_n20_410.txt`](a1_second/in_lab_n20_410.txt). Then `./rowcsp < in_lab_n20_410.txt` prints `rep 0 (row 0): phi solutions 12, after rho/within-cycle filter 0` and `CSP RESULT UNSAT (empty domain)` ([`a1_second/csp_n20_410.txt`](a1_second/csp_n20_410.txt)).
- `afm.c` is the source of the binary used for these runs.

### `rowside` and CP-SAT ([`a7/`](a7/))

Input: [`a7/a3_19_7.json`](a7/a3_19_7.json), the unique orbit matrix of type A7 for N = 19. `python mkin.py a3_19_7.json 0 > in20.txt` gives the cell sizes of the seven fixed rows.

```
./rowside 19 7 7 7 4 1000000 1 < in20.txt     # with translation and multiplier symmetry
./rowside 19 7 7 7 4 1 0 < in20.txt           # translation only
python cpsat20.py 19 7 a3_19_7.json 0 r 600   # CP-SAT, rows
```

| log | result |
|---|---|
| [`a7/row20.log`](a7/row20.log) | `nodes 952784955 sols 0`, `RESULT contradiction (no solution)` |
| [`a7/row20_nosym.log`](a7/row20_nosym.log) | `nodes 5716709730 sols 0` (= 6 × 952,784,955) |
| [`a7/cpsat20_r.log`](a7/cpsat20_r.log) | `status INFEASIBLE wall 20.6 sols 0` |

`vjoint.py` is the CP-SAT model (written from the equations, not from `rowside`). `rowside.py` is a slow Python version of `rowside` used for the controls; `auta.py` computes the automorphisms of A (order 3 here). Controls: for N = 7 (PG(2, 8)) `rowside` finds the 6 solutions of the fixed-row problem (3 with the multiplier symmetry), `rowside.py` the same 6, and CP-SAT a solution.
