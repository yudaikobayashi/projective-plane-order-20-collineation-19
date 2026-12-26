# Types B, A1 and A7 do not occur

**Theorem T3.** Let Π be a projective plane of order 20 and σ a collineation of order 19 of triangle type. Then no collineation of order 3 normalises ⟨σ⟩. In the terms of Proposition 5 of [`order19_normalizer.md`](order19_normalizer.md): **types B, A1 and A7 do not occur.**

With Theorem D of [`d19.md`](d19.md) (type D19 does not occur) this gives N_G(⟨σ⟩) = ⟨σ⟩, and so **Aut Π ≅ Z₁₉** (Theorem 8 of [`order19_normalizer.md`](order19_normalizer.md)).

**Dependence and confidence.** The reductions in §1–§3 are by hand; the results are by computer. Each type was searched exhaustively by two programs written separately:

| type | first program | second program | result |
|---|---|---|---|
| B | `bfree` (row search) | `bsearch2` (row search, written separately, no shared code) | no solution in either |
| A1 | `asearch` (row search) | `afm` + `rowcsp` (through the orbit matrices) | no solution in either |
| A7 | `rowside` (the fixed rows, through the orbit matrix) | CP-SAT model of the same equations | no solution in either; a third run by `asearch`, which does not use the orbit matrix, finds no solution |

The second program for A1 and both programs for A7 start from a list of orbit matrices (500 classes for B/A1, 1 class for A7). That list comes from a separate enumeration, which is not included here (see §5). Both programs for B, the first program for A1 and the `asearch` run for A7 do not use it. Our confidence: B 96%, A1 94%, A7 94%, Theorem T3 as a whole 92% (our own estimates after re-running the controls; not peer reviewed).

The programs, logs and commands are in [`../code/order3/`](../code/order3/).

## 1. Coordinates

We use the coordinates of [`cayley_net.md`](cayley_net.md) §1. E = ⟨σ⟩ ≅ Z₁₉ acts regularly on the 19 pencil lines p_a(u) through each vertex V_a and on the 19 points s_a(u) = p_a(u) ∩ L_a of each edge. An interior point is (u, v, w) with w = u + f(v − u); an interior line meets the edges in s₀(c₀), s₁(c₁), s₂(c₂) with c₂ = c₀ + g(c₁ − c₀). f and g are orthomorphisms of Z₁₉ (f and f − id are bijections, and likewise g).

**Row formulation.** Every interior point is in the E-orbit of exactly one P_t = (0, t, f(t)), t ∈ E, and every interior line in the orbit of exactly one l_j = (0, j, g(j)), j ∈ E (the line meeting L₀ in s₀(0) and L₁ in s₁(j)). For c ≠ 0, the line joining P_t and s₀(c) is a translate l_j + c; write d[t][c] = j. The plane is determined by f, g and the array d, and Π is a projective plane if and only if:

- row t: c ↦ c + d[t][c] is injective and misses t, and c ↦ c + g(d[t][c]) is injective and misses f(t);
- column j: the c with d[t][c] = j are distinct, as are the t − c and the f(t) − c;
- rows t ≠ t′: the differences c − c′ with d[t][c] = d[t′][c′] are distinct and avoid 0, t − t′, f(t) − f(t′) (two interior points share exactly one line, which is not a pencil line);
- columns j ≠ j′: dually.

(Proof: the line through P_t and P_{t′} + e is a translate of some l_j and meets L₀ in some s₀(c); counting these coincidences is exactly the row-pair condition. The other conditions say that a line meets each pencil once. This is §1 of the notes of `bfree`, re-derived independently for `bsearch2`.)

Replacing σ by a power multiplies f, g and d by a unit of Z₁₉. So g may be taken lexicographically least under the 18 multipliers.

## 2. Type B

ρ has order 3, fixes the three vertices and normalises ⟨σ⟩, with ρσρ⁻¹ = σ^α, α of order 3 in Z₁₉^×; replacing ρ by ρ⁻¹ we take **α = 7**. Fix(ρ) is a Fano subplane containing the triangle (Lemma 3 of [`order19_normalizer.md`](order19_normalizer.md)); it has one fixed point on each edge, one fixed interior point and one fixed interior line. Choosing the labels so that these are s_a(0), (0, 0, 0) and (0, 0, 0), we get f(0) = g(0) = 0 and

  ρ(u, v, w) = (αu, αv, αw), ρ(c₀, c₁, c₂) = (αc₀, αc₁, αc₂).

So f and g commute with multiplication by α, and **d[αt][αc] = α d[t][c]**. The unknowns are g, the fixed row d[0][·], and, for each of the six ρ-orbits of rows, f(t) and d[t][·] for one representative.

- There are 5221 orthomorphisms g commuting with α, and 939 up to multipliers.
- Both programs go through all 939 and find **no solution**:

| program | last line of the log |
|---|---|
| `bfree` | `all canonical g done: 939 g, nodes=171503704237, sols=0` |
| `bsearch2` | `all canonical g done: 939 g, nodes=58136163544, sols=0` |

The node counts differ because the programs branch differently (`bsearch2` also uses the column conditions from the start and branches on the fewest options among missing coincidences and cells).

**Controls.** N = 7 (PG(2, 8), α = 2): both programs find 10 solutions (2 for each of 5 of the 6 canonical g); all 10 were rebuilt as planes of order 8 and checked (`check_b.py`, `verify_plane.py`). N = 13 (order 14, no plane by Bruck–Ryser): both find none, with 40 canonical g. Without ρ (E cyclic only), `bfree` finds 1, 0, 10, 0 solutions for n = 4, 6, 8, 10, as expected.

## 3. Types A1 and A7

ρ has order 3, permutes the vertices cyclically and normalises ⟨σ⟩, again with α = 7.

**Normal form** (by hand). Relabelling p₁, p₂ by translations and using ρ³ = 1:

  ρ(u, v, w) = (αw, αu, αv), ρ(c₀, c₁, c₂) = (αc₂, αc₀, αc₁).

The fixed points of ρ are of the form (u, αu, α²u); conjugating ρ by an element of E moves them, so we may put one at (0, 0, 0), i.e. f(0) = 0. (g(0) cannot be normalised.) Then:

- f and g satisfy h(−αh(x)) = α(x − h(x)); the point orbit t goes to π(t) = −αf(t), the line orbit j to π′(j) = −αg(j);
- **d[t][c] = j ⇒ d[π(t)][α(c + g(j) − f(t))] = π′(j)**;
- the number of fixed points of ρ is #{t : π(t) = t} and the number of fixed lines is #{j : π′(j) = j}.

There are 297,484 such orthomorphisms g, and 16,574 up to multipliers. By Lemma 3 of [`order19_normalizer.md`](order19_normalizer.md), ρ has 1 or 7 fixed lines (as many as fixed points); **445** canonical g have one fixed j (type A1) and **7674** have seven (type A7).

### 3.1 A1

- `asearch` with only the 445 g of type A1: `all canonical g done: 445 g (of 16574 canonical, fix filter), nodes=1427010464, sols=0`.
- Second method (`afm`, `rowcsp`). The E-orbit matrix A (A[t][j] = number of c with d[t][c] = j) is a 19 × 19 matrix with an automorphism of order 3 with one fixed row and one fixed column. There are 500 such matrices up to equivalence (separate enumeration, §5), with 1011 classes of (A, ρ). For each, `afm` searches the labels (the row and column coordinates t, j as elements of E) through the linear relations x = −Aᵀy and f(y_t) = −Σ_j A[t][j] g(x_j), followed by complete row and column coverings. All 1011 runs finished without node limit (`aborted 0`). Only one label set survived, for A #4 with ρ #1; `rowcsp` lifts the labels to the rows and finds `CSP RESULT UNSAT (empty domain)`. So **no solution**.

### 3.2 A7

- The fixed-row problem. Here ρ fixes 7 point orbits and 7 line orbits of E (those meeting the fixed Fano subplane), and the orbit matrix A has 7 fixed rows, 7 fixed columns and four 3-cycles of each. For a fixed row u, the cell K_{uv} ⊆ E (the c with d[u][c] = v) has size A[u][v]; for a fixed column v it is invariant under multiplication by α, and the three cells of a 3-cycle of columns are determined by one of them, K_g. The plane condition for two fixed rows u, u′ gives, in the group ring Z[E],

  Σ_{v fixed} K_{uv} K_{u′v}^{(−1)} + Σ_g Tr_α(K_{ug} K_{u′g}^{(−1)}) = 20·[u = u′]·1 + E,

  where X Y^{(−1)} is the multiset {x − y}, Tr_α(Z) = Z + αZ + α²Z, and the pencil cell of size 1 is included. This is a necessary condition.
- `rowside` (depth-first over the cells, pruning by overlapping differences, with translation and multiplier symmetry): `RESULT contradiction (no solution)`, 952,784,955 nodes. With the multiplier symmetry switched off: 5,716,709,730 nodes = 6 × 952,784,955, as expected.
- CP-SAT (`cpsat20.py`, a separate model of the same equations): `status INFEASIBLE`.
- `asearch` with the 7674 g of type A7 (this does not use the orbit matrices): `all canonical g done: 7674 g (of 16574 canonical, fix filter), nodes=49029856362, sols=0` (finished 2026-12-27; the run was interrupted and resumed several times, so the log has several headers).

**Controls.** N = 7 (PG(2, 8)): `asearch` finds 4 solutions, 2 of type A7 and 2 of type A1, all rebuilt and checked as planes with ρ a collineation (`check_a.py`); `rowside` finds the 6 solutions of the fixed-row problem (3 with the multiplier symmetry), all images of the real plane; CP-SAT finds a solution. N = 13: `asearch` finds none (166 canonical g). For `afm` and `rowcsp`: the labels of the real type-A1 group of PG(2, 8) survive `afm` and lift to a plane under `rowcsp`; for n = 8 the two orbit matrices give the same verdicts as an independent lift.

## 4. What is computed, and what is not checked

- Computed: the four searches of §2–§3 (and their controls). The reductions of §1–§3 are by hand and short.
- The positive controls are for N = 7 only. For type B there is none with N ≥ 16 (in PG(2, q) the field automorphism of order 3 has fixed points in E); for A1, PG(2, 32) (N = 31) has such a group but was not used as a control. An error that only matters for large N is excluded only by the agreement of separately written programs.
- The second method for A1 and both methods for A7 use the list of orbit matrices of §5, which we do not include. Both programs for B and `asearch` (A1 and A7) do not use it.

## 5. The orbit matrices

The E-orbit matrices with a ρ-symmetry (one fixed row and column for B/A1; seven for A7) were enumerated by a separate program (row frames, then blocks): 500 classes for B/A1 (the same 500 from two enumerations with different choices of row 0, and the list is closed under transposition, which the enumeration does not use) and 1 class for A7 (a second enumeration program gives the same class). The inputs used here are [`../code/order3/a1_second/rho_n20.json`](../code/order3/a1_second/rho_n20.json) and [`../code/order3/a7/a3_19_7.json`](../code/order3/a7/a3_19_7.json).
