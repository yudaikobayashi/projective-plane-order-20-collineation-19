# The 3-net of a collineation of order 19 is not the Cayley net of Z₁₉

**Theorem C.** Let Π be a projective plane of order 20 with a collineation σ of order 19 of triangle type (its fixed points are exactly the vertices of a triangle). Then the 3-net formed by the points off the triangle and the lines through one vertex (other than the edges) is **not** isomorphic to the Cayley net of Z₁₉. Equivalently, in the coordinates of §1, the function f is not additive.

No assumption is made on the normaliser of ⟨σ⟩ or on the rest of Aut Π.

- §1: setting, coordinates, and the statement in terms of f.
- §2: "Cayley net ⇔ f is multiplication by k" (proof of both directions), Lemma F, and the reduction of the 17 values of k to 4.
- §3: the finite problem.
- §4: the computer result: a contradiction in every case, for k = 18, 8, 3, 4.
- §5: the independent second program, its controls, and the part of n = 20 it has covered so far.
- §6: confidence and what is not checked.

Notation follows [`order19_normalizer.md`](order19_normalizer.md) and [`d19.md`](d19.md). The programs and logs are in [`../code/cayley_net/`](../code/cayley_net/).

**Dependence and confidence.** §1–3 are by hand. §4 is one exhaustive computer search (`ksearch2`). A second, independently written program (`vsearch3`) passes all controls and found a contradiction in every part of the n = 20 search it has run so far (a random sample of 2.4% of the tree for k = 18, plus three heavy subtrees). Its full run is in progress. Confidence 96% (our own estimate after an independent re-check; not peer reviewed).

## 1. Setting and coordinates

Let Π have order n and let E = ⟨σ⟩ ≅ Z_N, N = n − 1, act with fixed points exactly V₀, V₁, V₂ (not collinear). For n = 20, N = 19 is prime, so every collineation σ of order 19 that fixes exactly a triangle is of this kind (Lemma 2 of [`order19_normalizer.md`](order19_normalizer.md)); its fixed lines are exactly the three edges L₀, L₁, L₂ (L_a is the edge not through V_a).

As in [`d19.md`](d19.md) §1:

- E is regular on the N non-vertex points of each edge and on the N **pencil lines** (non-edge lines) through each vertex, and semiregular on the N² **interior points** (on no edge) and the N² **interior lines** (through no vertex).
- Label the pencil lines through V_a as p_a(u), u ∈ E, with σ·p_a(u) = p_a(u + 1), and put s_a(u) = p_a(u) ∩ L_a.
- An interior point lies on exactly one p₀(u), p₁(v), p₂(w); we write it (u, v, w). The map (u, v, w) ↦ (u, v) is a bijection onto E × E.
- By E-equivariance, **w − u = F(v − u)** for a function F: E → E. F and F − 1 are bijections (p₀(u) meets each p₂(w) once; p₁(v) meets each p₂(w) once).
- Dually, an interior line meets L_a in s_a(c_a), and c₂ − c₀ = G(c₁ − c₀) for a function G.

Shifting the labels of one pencil changes F by a constant; f denotes F normalised by f(0) = 0.

The **3-net** of σ has as points the N² interior points and as lines the 3N pencil lines (restricted to interior points), in three parallel classes. The **Cayley net** of a group (Q, +) has points Q × Q and lines {x = c}, {y = c}, {x + y = c}.

## 2. Reduction to f(x) = kx, and the four classes of k

### 2.1 Cayley net ⇔ f is multiplication by k

**Lemma 1.** Let N = 19. The 3-net of σ is isomorphic to the Cayley net of Z_N if and only if F(x) = kx + b for some k ∈ Z_N ∖ {0, 1} and b ∈ Z_N (that is, f(x) = kx).

*Proof.* (⇐) If w = (1 − k)u + kv + b, the map (u, v, w) ↦ ((1 − k)u, kv) sends the lines p₀(u), p₁(v), p₂(w) to x = (1 − k)u, y = kv, x + y = w − b. Since k, 1 − k ≠ 0 this is an isomorphism onto the Cayley net.

(⇒) An isomorphism of 3-nets may permute the three parallel classes. For an abelian group the table x + y = z is isotopic to each of its parastrophes (for example z − y = x becomes x' + y' = z' with y' = −y), so we may assume the isomorphism keeps the classes: there are bijections α₀, α₁, α₂ of E with

  p₀(u), p₁(v), p₂(w) concurrent ⇔ α₂(w) = α₀(u) + α₁(v).

So σ induces an autotopism (α, β, γ) of the Cayley table of Z_N: α(x) + β(y) = γ(x + y). Putting y = 0 and x = 0 gives γ(x) = α(x) + β(0) and γ(y) = α(0) + β(y), hence θ(z) := γ(z) − γ(0) is additive. So every autotopism has the form x ↦ θx + a, θx + b, θx + a + b with θ ∈ Aut Z_N, and (α, β, γ) ↦ θ is a homomorphism. The image of σ has order dividing 19, and gcd(19, |Aut Z₁₉|) = gcd(19, 18) = 1, so θ = 1. Hence each α_a turns u ↦ u + 1 into a translation: α₀(u) = a₀u + b₀, α₁(v) = a₁v + b₁, α₂(w) = a₂w + b₂ with a₂ = a₀ + a₁ and all a_i ≠ 0. Then w = (a₀/a₂)u + (a₁/a₂)v + const, so F(x) = kx + b with k = a₁/a₂, and k ≠ 0, 1 because a₁, a₀ ≠ 0. ∎

So Theorem C says exactly: f is not additive.

### 2.2 Lemma F: the lines follow the points

**Lemma F.** If w = (1 − k)u + kv on interior points, then c₂ = (1 − k)c₀ + kc₁ on interior lines; that is, G = F = multiplication by k.

*Proof.* An interior line ℓ meets L_a in s_a(c_a) and meets every p_a(x) once; the meeting point is interior unless x = c_a. So the n − 2 = N − 1 interior points of ℓ have u-coordinates E ∖ {c₀}, v-coordinates E ∖ {c₁}, w-coordinates E ∖ {c₂}, each once. Since N is odd, the sum of all elements of E is 0, so Σu = −c₀, Σv = −c₁, Σw = −c₂. Summing w = (1 − k)u + kv over the points of ℓ gives c₂ = (1 − k)c₀ + kc₁. ∎

In particular the interior point (c₀, c₁, c₂) is the **pole** of ℓ, and ℓ ↦ pole is a bijection.

**Sources.** The summation in this proof is a known lemma on Latin squares. The interior points of ℓ form a partial transversal of length N − 1 of the Cayley table of E, missing row c₀, column c₁ and symbol c₂, and for an abelian group whose Sylow 2-subgroups are trivial or non-cyclic the missing symbol is the sum of the missing row and column: Best, Marbach, Stones and Wanless (2019), Lemma 1, who attribute the result to Belyavskaya and Russu. When the plane has an abelian collineation group of order (n − 1)² fixing the triangle, the corresponding statement is also known: Ghinelli and Jungnickel (2003), Proposition 4.3, and Kantor (1974), (4.12)(i), who quotes it from Hughes (1955). We have not found it stated for a group of order n − 1 only, or without a group; we claim no priority.

**Remark (general form).** The proof uses no collineation, only that each pencil line meets ℓ once. Let Π be any plane of order n with a triangle, N = n − 1, and suppose the pencil lines can be labelled by a group G of order N (not necessarily abelian, N odd or even) so that p₀(x), p₁(y), p₂(z) are concurrent exactly when z = xy. Let δ be the image in G/G′ of the product of all elements of G; δ ≠ 1 exactly when the Sylow 2-subgroups of G are cyclic and non-trivial. Multiplying z = xy over the interior points of ℓ in G/G′ gives

  c₂ ≡ δ · c₀ · c₁ (mod G′).

- If the Sylow 2-subgroups of G are cyclic and non-trivial (so n is odd), no interior line has c₂ = c₀c₁: no quadrangle containing the triangle has collinear diagonal points, and the triangle lies in no Fano subplane. Example: PG(2, q), q odd.
- If G is abelian and its Sylow 2-subgroups are trivial or non-cyclic (in particular if G is abelian and n is even), then c₂ = c₀c₁ for every interior line, as in Lemma F: every quadrangle containing the triangle has collinear diagonal points, and the triangle lies in exactly (n − 1)² Fano subplanes.
- For non-abelian G only the congruence modulo G′ holds. In the nearfield plane of order 9, with the triangle (0,0), (0), (∞), G is the quaternion group, δ = 1, and c₂ = −c₀c₁ for every interior line.

### 2.3 Four classes of k suffice

Renaming the vertices changes k but not Π or σ (the labels keep σ = +1):

- V₀ ↔ V₁ (u ↔ v): w = (1 − k)u + kv becomes w = ku + (1 − k)v, so k ↦ 1 − k;
- V₁ ↔ V₂ (v ↔ w): solving for v gives v = (1 − 1/k)u + (1/k)w, so k ↦ 1/k.

These generate an action of S₃ on Z₁₉ ∖ {0, 1}. Its orbits, computed by hand:

| class | k | size |
|---|---|---|
| f = −1 | {18, 2, 10} | 3 |
| k² − k + 1 = 0 | {8, 12} | 2 |
| | {3, 17, 13, 9, 7, 11} | 6 |
| | {4, 16, 5, 6, 15, 14} | 6 |

3 + 2 + 6 + 6 = 17. So it suffices to treat **k = 18, 8, 3, 4**.

Remark: k = 18 is f = −1, the net of Theorem D(b) in [`d19.md`](d19.md). So Theorem C for k = 18, together with Theorem D(b), gives another proof that type D19 does not occur.

## 3. The finite problem

Fix k. Use coordinates x = u, y = v on interior points; the pencils are

  x = c (through V₀), y = c (through V₁), (1 − k)x + ky = c (through V₂),

and σ acts by (x, y) ↦ (x + 1, y + 1).

- **Point orbits.** Representatives P_t = (0, t), t ∈ E.
- **Line orbits.** By Lemma F an interior line is determined by (c₀, c₁) and has c₂ = (1 − k)c₀ + kc₁. Let ℓ_j be the line with (c₀, c₁) = (0, j) (pole (0, j)). Then ℓ_j + c has (c₀, c₁, c₂) = (c, j + c, kj + c), and every interior line is ℓ_j + c for exactly one (j, c).
- **Unknowns.** For t ∈ E and c ∈ E ∖ {0}, the line joining P_t and s₀(c) is interior (P_t lies on p₀(0), so it is not p₀(c), and a line through s₀(c) and V₁ or V₂ is L₀). Put **d[t][c] = j** if this line is ℓ_j + c. This is an N × (N − 1) array, 19 × 18 = 342 cells for n = 20.

The conditions (all necessary for a plane):

- **Row t.** The 18 interior lines through P_t meet L₁ and L₂ in distinct points, and not in the points on the pencil lines of P_t: the values c + d[t][c] are distinct and ≠ t, and the values c + k·d[t][c] are distinct and ≠ kt.
- **Column j.** The points of ℓ_j are (−c, t − c) for the cells with d[t][c] = j. They lie on distinct pencil lines of each class: the values c, t − c and kt − c are each distinct over the column.
- **Row pair (t, t′).** The points P_t and P_{t′} + e = (e, t′ + e) share a pencil line iff e ∈ {0, t − t′, k(t − t′)}. A common interior line is ℓ_j + c with d[t][c] = j = d[t′][c′], c = c′ + e. So over the pairs of cells (t, c), (t′, c′) with the same j, the differences e = c − c′ are distinct and avoid {0, t − t′, k(t − t′)}; together they must be all other elements of E (each other pair of points spans exactly one line). For t = t′ only e = 0 is avoided.
- **Column pair (j, j′).** Dually: over the cells (t, c), (t, c′) with d[t][c] = j, d[t][c′] = j′, the values c′ − c are distinct and avoid {0, j − j′, k(j − j′)}.

These are necessary conditions, which is all a contradiction needs. (They are also sufficient: every solution found in the controls was rebuilt into a set of points and lines and checked to be a projective plane, §4.2, §5.2.)

**Multipliers.** For m ∈ Z₁₉^×, (x, y) ↦ (mx, my) maps pencils to pencils of the same class, P_t to P_{mt} and ℓ_j + c to ℓ_{mj} + mc. So it maps a solution d to the solution d′[mt][mc] = m·d[t][c], with the same k. The ratios r(c) = d[0][c]/c of row 0 are preserved as a multiset (r′(mc) = r(c)), so multiplying by m = 1/c*, where c* attains the minimum of r, gives a solution whose minimum ratio is at c = 1. The search may therefore assume: **the minimum of d[0][c]/c over c ≠ 0 is attained at c = 1.** (A multiplier is not assumed to be a collineation of Π; it only maps one solution to another.)

## 4. Computation: ksearch2

### 4.1 The program

[`ksearch2.c`](../code/cayley_net/ksearch2.c) searches the array d row by row with the conditions of §3 as bit masks and forward checks. In the current row it branches on the missing coincidence (t′, e) of the row-pair condition with the fewest options (including t′ = t), or on a single cell if some cell has fewer candidates. The multiplier normalisation is applied in row 0.

For resumability the search is split into **tasks**: the nodes at depth 3 inside row 0, numbered in search order. Each task writes one line `number nodes solutions` to `done19_k<k>.txt`.

The split covers the whole tree: each branching step places one or two cells of row 0, and row 0 has 18 cells, so row 0 is never complete by depth 3. Every surviving path therefore passes through exactly one node of row 0 at depth 3; branches cut before depth 3 are dead ends.

### 4.2 Controls (ksearch2)

| N (n) | k | solutions (sym = 1) | rebuilt and checked by `check_k.py` | expected |
|---|---|---|---|---|
| 3 (4) | 2 | 1 | plane | PG(2,4) |
| 5 (6) | 2, 3, 4 | 0 | — | no plane of order 6 |
| 7 (8) | 2, …, 6 | 1 each (2 each with sym = 0) | all planes | PG(2,8) |
| 9 (10) | 2, …, 8 | 0 | — | no plane of order 10 |
| 11 (12) | 2, …, 10 | 0 | — | (plane of order 12 open) |
| 13 (14) | 2, …, 12 | 0 | — | no plane of order 14 |
| 15 (16) | 2, 8, 14 | 1 each | all planes | PG(2,16) |
| 17 (18) | 2 | 0 (31,862,084 nodes) | — | — |

`check_k.py` shares no code with `ksearch2`. It builds the n² + n + 1 points and lines from a solution and checks that every two points lie on exactly one line. The controls with n = 6, 10, 14 are weak: there is no plane of these orders at all.

### 4.3 n = 20

One run for each representative k (one core, idle priority):

| k | tasks | nodes | solutions | time |
|---|---|---|---|---|
| 18 | 1052 | 2,892,137,012 | 0 | 3.2 h |
| 8 | 1041 | 2,644,055,004 | 0 | 2.9 h |
| 3 | 1048 | 2,757,796,511 | 0 | 3.0 h |
| 4 | 1053 | 2,727,254,250 | 0 | 2.8 h |

**A contradiction in every case.** Each log ends with `all tasks done: N=19 k=<k> sym=1 tasks=<T> (of <T>) nodes=… sols=0`. Each run started from `resume: 0 tasks done`, so it was a single run. The done files contain the task numbers 0, …, T − 1 each exactly once, the solution column sums to 0, and no log has a `SOL` line.

With §2 this proves Theorem C (subject to the correctness of the program).

## 5. Independent program: vsearch3

### 5.1 The program

[`vsearch3.c`](../code/cayley_net/independent/vsearch3.c) was written from the specification of §3 without reading `ksearch2.c`. It takes the line side:

- the interior points of ℓ_j are written (x, ψ_j(x)) for x ≠ 0, and the cell (j, x) holds t = ψ_j(x) − x, the point orbit of that point;
- conditions C1–C5 say that five maps are permutations avoiding the appropriate values, and C6 that each key (j, j′, x − x′) made by two cells with the same t occurs at most once (exactly once when complete);
- it branches on a cell value or on a "permutation slot" of C1–C5 or a key of C6, whichever has the fewest candidates;
- the multiplier normalisation is on ψ₀ (the minimum of ψ₀(u)/u is at u = 1);
- at a leaf, all keys are recounted by a separate function (a failure would print `BUG`; none was printed).

[`geo.py`](../code/cayley_net/independent/geo.py) shares no code with `vsearch3`. Its `verify` mode builds the plane from the ψ of each solution and checks the incidence axioms. Its `brute` mode is a naive search that fixes the pencils and edges, places ψ_j(x) cell by cell, and uses only "two points lie on at most one line".

### 5.2 Controls (vsearch3)

| N (n) | k | vsearch3 solutions, sym = 1 / sym = 0 | geo.py | expected |
|---|---|---|---|---|
| 3 (4) | 2 | 1 / — | brute 1; verify: plane | PG(2,4) |
| 5 (6) | 2, 3, 4 | 0 | brute 0 | no plane |
| 7 (8) | 2, …, 6 | 2 / 2 each | **brute 2 each**; verify: all planes | PG(2,8) |
| 9 (10) | 2, 5, 8 | 0 | — | no plane |
| 11 (12) | 2, …, 10 | 0 | — | — |
| 13 (14) | 2, …, 12 | 0 (about 1.4 × 10⁵ nodes each) | — | no plane |
| 15 (16) | 2, 8, 14 | 1 each / 2 (k = 14) | verify: all planes | PG(2,16) |
| 17 (18) | 2 | 0 (32,290,223 nodes) | — | agrees with ksearch2 |

(For N = 9 only the k with k and 1 − k units are possible; vsearch3 rejects the others.)

- For N = 7, the number of solutions equals that of the naive search for all five k. This is a direct check that the pruning of `vsearch3` loses no solution.
- The normalisations of `ksearch2` (on row 0 of d) and `vsearch3` (on ψ₀) are different, so their sym = 1 counts need not agree (1 and 2 for N = 7). The sym = 0 counts agree (2 and 2).

### 5.3 n = 20, k = 18: what has been run

The `vsearch3` tree for N = 19, k = 18 has 343,700 nodes at depth 6. From the random sample below its size is about **2.30 × 10¹⁰ nodes** (about 8 times that of `ksearch2`).

| part | tasks | nodes | solutions |
|---|---|---|---|
| depth 3 (1029 tasks in all): tasks 2, 7, 9 (the first three of a random list of 160; the run was stopped after them) | 3 | 177,123,009 | 0 |
| depth 6: random sample of 400 (seed 20261218) | 400 | 22,610,121 | 0 |
| depth 6: random sample of 8000, disjoint from the 400 (seed 7777) | 8000 | 540,067,532 | 0 |
| **depth 6, total** | **8400 (2.44% of 343,700)** | **562,677,653** | **0** |

**A contradiction in every case that was run.** All four processes report `tasks_total=343700` and `pre_sols=0` (no configuration was completed above depth 6).

A random sample cannot show that there is no solution. It is a check on the two implementations: if `ksearch2` had wrongly cut a subtree that contains a solution, the sample would meet it with probability about 2.4% for each such solution, more if solutions are spread out.

**The full `vsearch3` run for k = 18 is in progress** (4 processes, about 50 hours at the current load). k = 8, 3, 4 have not been run with `vsearch3`. This note will be updated when the run ends.

## 6. Confidence and what is not checked

- **Confidence that Theorem C holds: 96%.**
  - §1–3 (by hand): 99%. The reduction was derived twice, in two coordinate systems (point side for `ksearch2`, line side for `vsearch3`), and re-checked line by line by a second agent, including the orbit table in §2.3 and the multiplier normalisation. The direction (⇒) of Lemma 1 was missing in the first write-up and was added after that re-check.
  - The computation: one exhaustive program (`ksearch2`) with controls; a second program (`vsearch3`) that passes its controls, including an exact match with a naive search, and that found a contradiction in every sampled part of the n = 20 tree.
- **Shared assumptions.** Both programs use the conditions of §3. The weak point is therefore the derivation of §3 itself. It was derived twice, and the positive controls (PG(2,4), PG(2,8), PG(2,16)) rebuild into planes; for n = 8 the solution count also matches a naive search that uses only the plane axioms.
- **Not checked.** A second exhaustive search for n = 20 (running for k = 18; not started for k = 8, 3, 4). No certificate.
- **Scope.** Theorem C does not by itself remove types B or A1 of [`order19_normalizer.md`](order19_normalizer.md) §6; those are about the normaliser, while Theorem C is about the net of σ alone.
- **Not peer reviewed.** Most derivations and all programs were made by AI (Claude, Anthropic) under the author's direction.
