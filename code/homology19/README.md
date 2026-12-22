# Programs for Theorem H (a homology of order 19)

These programs support §6–§7 of [`../../notes/homology19_group.md`](../../notes/homology19_group.md): if a plane of order 20 has a homology ψ of order 19, then no collineation of order 3 normalises ⟨ψ⟩ (Computation 6) and no involution commutes with ψ (Computation 7). N = n − 1 is the order of ψ; the plane has order n = N + 1.

The search is over the symmetric normal form W of the note (21 indices, entries in Z_N), with a fixed index permutation π and multiplier M for the extra collineation.

## Build

```
gcc -O2 -o zrho2 zrho2.c -lm
gcc -O2 -o independent/vsolve independent/vsolve.c
```

`zrho2` and `vsolve` lower their own priority to Idle on Windows. `vsolve.c`, `independent/vclasses.py` and `independent/symcheck.py` use the Windows API for this and run only on Windows as they are. The Python scripts need Python ≥ 3.8 and no packages. Run everything from this folder.

## The first program: `gen_rows.py`, `gen_starters.py`, `zrho2`

```
python gen_rows.py 19 A      > rows_19_a.txt      # case (A):  m = 1, seven 3-cycles
python gen_rows.py 19 B1 7   > rows_19_b1.txt     # case (B1): m = 7, three fixed indices
python gen_rows.py 19 B2 7   > rows_19_b2.txt     # case (B2): m = 7, seven 3-cycles
python gen_starters.py 19    > rows_19_t.txt      # involution case: starters of Z_19

./zrho2 19 0 1 rows_19_a.txt  > logs/run19_a.txt
./zrho2 19 3 7 rows_19_b1.txt > logs/run19_b1.txt
./zrho2 19 0 7 rows_19_b2.txt > logs/run19_b2.txt
INV=1 ./zrho2 19 1 1 rows_19_t.txt > logs/run19_t.txt
```

The class files list one class of first rows per line: `id orbit_size  i k x  i k x …` (cells to preset; `orbit_size` is the number of normalised first rows in the class). The generators print on stderr:

- `# N=19 case=A m=1: canonical rows 3328, classes 112, raw rows 1746800640`
- `# N=19 case=B1 m=7: row-2 candidates 5221, classes 479, raw (row1,row2) 2740398480`
- `# N=19 case=B2 m=7: canonical rows 415, classes 30, raw rows 217825200`
- `# N=19: starters 25905, classes 1453, raw rows 4813008076800`

The logs have one line `class id orbit … nodes … sols …` per class and end with:

| log | last line | time |
|---|---|---|
| [`logs/run19_a.txt`](logs/run19_a.txt) | `total N=19 FIX=0 M=1: nodes=1557439 sols=0 weighted_sols=0` | minutes |
| [`logs/run19_b1.txt`](logs/run19_b1.txt) | `total N=19 FIX=3 M=7: nodes=5687684 sols=0 weighted_sols=0` | minutes |
| [`logs/run19_b2.txt`](logs/run19_b2.txt) | `total N=19 FIX=0 M=7: nodes=424964 sols=0 weighted_sols=0` | minutes |
| [`logs/run19_t.txt`](logs/run19_t.txt) | `total N=19 FIX=1 M=1: nodes=7274466 sols=0 weighted_sols=0` | minutes |

These logs were produced from the source in this folder; they agree line by line with the original runs.

## The second program: `independent/`

Written from the specification only, without the source or logs of the first program.

```
python independent/vclasses.py A  19 cls_a_19.txt
python independent/vclasses.py B1 19 cls_b1_19.txt
python independent/vclasses.py B2 19 cls_b2_19.txt
python independent/vclasses.py T  19 cls_t_19.txt
./independent/vsolve A  19 classes cls_a_19.txt  independent/logs/cls_a_19.log      # likewise B1, B2, T
python independent/summ.py independent/logs/cls_*_19.log
```

Log lines are `id weight nodes sols status`. The summary:

```
cls_a_19.log  classes 112  sumweight 1746800640    nodes 1557439 sols 0
cls_b1_19.log classes 479  sumweight 2740398480    nodes 5687684 sols 0
cls_b2_19.log classes 30   sumweight 217825200     nodes 414397  sols 0
cls_t_19.log  classes 1453 sumweight 4813008076800 nodes 7274466 sols 0
```

The class counts and class sizes agree with the first program. The node counts agree with it in every class of B1 and T and in 88 of 112 classes of A (and differ in B2): the two programs branch in the same order, so the second one checks the implementation rather than a different method.

`independent/symcheck.py` applies each symmetry used to form the classes to explicit matrices and checks that the plane conditions and the class are preserved ([`independent/logs/symcheck.log`](independent/logs/symcheck.log): 0 failures for A, B1, B2, T and N = 7, 13, 19).

## Controls

| check | file | result |
|---|---|---|
| PG(2, q), q = 4, 8, 16, 32: symmetric normal form, colour classes, colour-preserving permutations | `python ctl_polarity.py` → [`controls/ctl_polarity.txt`](controls/ctl_polarity.txt) | all `True` |
| PG(2, 4), PG(2, 8): §1–§6 of the note (polarity, Lemma H2, involutions as colours, multiplicity (q + 2)/2, order-3 elements of K) | `python controls/check_pg.py 4` (and 8) → [`controls/check_pg_q4.txt`](controls/check_pg_q4.txt), [`controls/check_pg_q8.txt`](controls/check_pg_q8.txt) | as stated |
| N = 7 and 13 with `zrho2` | [`controls/zrho2_small.txt`](controls/zrho2_small.txt) | N = 7: weighted solutions 36, 36, 0, 96; N = 13: 0 |
| N = 7 without symmetry reduction (`vsolve CASE 7 raw`) | [`controls/vsolve_raw7.txt`](controls/vsolve_raw7.txt) | 36, 36, 0, 96: equal to the weighted counts |
| N = 9, 11, 13, 15, involution case, second program | [`independent/logs/`](independent/logs/) | 0, 0, 0 solutions; N = 15 (PG(2, 16)): weighted 1,290,240 |
| N = 13 without symmetry reduction, cases A and T | [`independent/logs/raw13.log`](independent/logs/raw13.log), [`rawt13.log`](independent/logs/rawt13.log) | 0 solutions |
