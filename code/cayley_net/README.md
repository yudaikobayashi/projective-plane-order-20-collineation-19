# Programs for Theorem C (the Cayley net)

These programs support [`../../notes/cayley_net.md`](../../notes/cayley_net.md): for a collineation σ of order 19 of triangle type of a plane of order 20, the 3-net off the triangle is not the Cayley net of Z₁₉ (f is not multiplication by k). N = n − 1 is the order of σ; the plane has order n = N + 1. k ranges over Z_N ∖ {0, 1}; for N = 19 the representatives are k = 18, 8, 3, 4.

## Build

Any C compiler with `__builtin_popcount` works (gcc or clang):

```
gcc -O2 -o ksearch2 ksearch2.c
gcc -O2 -o independent/vsearch3 independent/vsearch3.c
```

On Windows both programs lower their own priority to Idle; `ksearch2` prints `priority class = 0x40 pid = …` first. The Python scripts need Python ≥ 3.8 and no packages.

## Main computation: ksearch2, n = 20

```
./ksearch2 19 <k> 1 done19_k<k>.txt 3      # k = 18, 8, 3, 4
```

Arguments: N, k, sym (1 = multiplier normalisation of row 0), done file, task depth. With a done file the run is resumable: tasks already listed are skipped. [`run19k.cmd`](run19k.cmd) is the Windows script that was used; it runs the 17 values of k in turn (it was stopped early in k = 2, after the 4 representatives had finished).

| k | last line of [`logs/run19_k<k>.log`](logs/) | time |
|---|---|---|
| 18 | `all tasks done: N=19 k=18 sym=1 tasks=1052 (of 1052) nodes=2892137012 sols=0` | 3.2 h |
| 8 | `all tasks done: N=19 k=8 sym=1 tasks=1041 (of 1041) nodes=2644055004 sols=0` | 2.9 h |
| 3 | `all tasks done: N=19 k=3 sym=1 tasks=1048 (of 1048) nodes=2757796511 sols=0` | 3.0 h |
| 4 | `all tasks done: N=19 k=4 sym=1 tasks=1053 (of 1053) nodes=2727254250 sols=0` | 2.8 h |

Times are on one core at idle priority. [`logs/done19_k<k>.txt`](logs/) has one line `task nodes solutions` per task; the task numbers are 0, …, T − 1, each once.

## Controls: ksearch2

```
./ksearch2 N k 1        # N = 3, 5, 7, 9, 11, 13 (all k), N = 15 (k = 2, 8, 14), N = 17 (k = 2)
./ksearch2 7 k 0        # k = 2..6, no normalisation
python check_k.py <log with SOL lines>
```

| file | content |
|---|---|
| [`controls/ksearch2_small.txt`](controls/ksearch2_small.txt) | N = 3 … 15, sym = 1, with the solutions |
| [`controls/ksearch2_n18.txt`](controls/ksearch2_n18.txt) | `ksearch N=17 k=2 sym=1: row0=2881 nodes=31862084 sols=0` |
| [`controls/ctl7_k*.log`](controls/), [`controls/ctl15_k*.log`](controls/) | the original control runs (N = 7 with sym = 0, N = 15 with sym = 1) |
| [`controls/check_k_out.txt`](controls/check_k_out.txt) | `check_k.py` on all of these: every solution is a projective plane (`plane True`) |

Solutions: 1 for N = 3; 1 for each k for N = 7 (2 with sym = 0); 1 for each of k = 2, 8, 14 for N = 15; 0 for N = 5, 9, 11, 13, 17.

## Independent program: independent/vsearch3

`vsearch3` was written from the specification in the note, without reading `ksearch2.c`; it searches the lines instead of the points (note §5).

```
./vsearch3 N k sym D P p donefile           # tasks = nodes at depth D; process those with number ≡ p (mod P)
TASKS=list.txt ./vsearch3 N k sym D P p donefile   # only the task numbers listed in list.txt
python geo.py verify N k < log              # rebuild each SOL line into a plane and check it
python geo.py brute N k                     # naive search using only the plane axioms
```

Each run ends with a line `finished N=… k=… sym=… D=… P=… p=… tasks_total=… nodes_this_run=… sols_this_run=… pre_sols=…`.

### Controls

| file | content |
|---|---|
| [`independent/controls/vsearch3_small.txt`](independent/controls/vsearch3_small.txt) | N = 3 … 13 (sym = 1), N = 7 (sym = 0), N = 15 (k = 2, 8, 14 with sym = 1; k = 14 with sym = 0), with solutions |
| [`independent/controls/geo_verify.txt`](independent/controls/geo_verify.txt) | every solution above is a projective plane |
| [`independent/controls/geo_brute.txt`](independent/controls/geo_brute.txt) | naive search: N = 3: 1; N = 5: 0; N = 7: 2 for each k (equal to `vsearch3` with sym = 0) |
| [`independent/controls/t15_*.txt`, `o15_*.txt`, `t15s0.txt`, `o15s0.txt`](independent/controls/) | the original N = 15 runs (done files and output) |
| [`independent/controls/t17.txt`](independent/controls/t17.txt) | N = 17, k = 2, sym = 1 (done file): 94 tasks, 32,290,223 nodes, 0 solutions |

### n = 20, k = 18 (partial)

The scripts [`runS18.sh`](independent/runS18.sh), [`runS18D6.sh`](independent/runS18D6.sh), [`runS18D6b.sh`](independent/runS18D6b.sh) run the task lists [`sample18.txt`](independent/sample18.txt) (depth 3), [`sample18_D6.txt`](independent/sample18_D6.txt) and [`sample18_D6b.txt`](independent/sample18_D6b.txt) (depth 6, random, disjoint). They expect `vsearch3.exe` and write their logs next to themselves; the logs are in [`independent/logs/`](independent/logs/).

| run | tasks done | nodes | solutions |
|---|---|---|---|
| depth 3 (1029 tasks): the first three of `sample18.txt` (2, 7, 9), then stopped | 3 | 177,123,009 | 0 |
| depth 6 (343,700 tasks): `sample18_D6.txt` | 400 | 22,610,121 | 0 |
| depth 6: `sample18_D6b.txt` | 8000 | 540,067,532 | 0 |

The `runS18D6*_p*.log` files end with `tasks_total=343700 … sols_this_run=0 pre_sols=0`. The full run (`./vsearch3 19 18 1 6 4 p doneF18_p<p>.txt`, p = 0..3) is in progress and is not included here.

## Files

| file | content |
|---|---|
| `ksearch2.c` | exhaustive search over the array d[t][c] (point side) |
| `check_k.py` | rebuilds `ksearch2` solutions into planes and checks them |
| `run19k.cmd` | the Windows script used for n = 20 |
| `logs/` | `run19_k<k>.log` and `done19_k<k>.txt` for k = 18, 8, 3, 4 |
| `controls/` | controls of `ksearch2` |
| `independent/vsearch3.c` | independent search over ψ_j (line side) |
| `independent/geo.py` | geometric check and naive search |
| `independent/controls/`, `independent/logs/` | controls and the n = 20 sample runs of `vsearch3` |

Code license: MIT, see [`../LICENSE`](../LICENSE).
