# Homologies of order 19 of a projective plane of order 20

Π is a projective plane of order 20 and G = Aut Π. Kramer (1985, by computer; we know only the zbMATH review) states that Π has no homology of order 19. We do not use that. This note shows by hand that such a homology would be normal in G (Theorem 19h). It also shows by computer that it cannot commute with an element of order 7 (Proposition H7).

**Update (2026-12-22).** [`homology19_group.md`](homology19_group.md) continues from Theorem 19h: if Π has a homology ψ of order 19, then **G = ⟨ψ⟩ ≅ Z₁₉** (Theorem H; by hand and two computer searches). The bound 20520 below is superseded by it. We use [`sylow.md`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/blob/main/notes/sylow.md) and Lemma 16 of [`order7.md`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/blob/main/notes/order7.md).

## Main results

**Proposition H7 (computer).** No projective plane of order 20 has a homology ψ of order 19 and a collineation of order 7 commuting with ψ.

**Theorem 19h.** Suppose Π has a homology ψ of order 19, with centre P and axis L. Then:

- H = ⟨ψ⟩ is normal in G, and G fixes P and L (by hand);
- |C_G(ψ)| divides 19 · 60, and **|G| divides 19 · 60 · 18 = 20520** (uses Proposition H7);
- without Proposition H7, |C_G(ψ)| divides 19 · 420 and |G| divides 19 · 420 · 18.

**Dependence and confidence.**
- Proposition H7: computer search by two independently written programs, with controls. Confidence 97%. Code and expected output: [`../code/z133/`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/tree/main/code/z133/).
- Theorem 19h: normality by hand. It uses [`sylow.md`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/blob/main/notes/sylow.md) (Lemma 2, Proposition 12, which uses Ghinelli–Jungnickel 2003) and Lemma 16 of [`order7.md`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/blob/main/notes/order7.md) (CFSG). The bound 20520 also uses Proposition H7. Confidence 90% (our own estimate after an independent re-derivation; not peer reviewed).

## 1. Proposition H7: reduction to a finite search

Let ψ be a homology of order 19 = n − 1 with centre P and axis L, and τ a collineation of order 7 commuting with ψ.

**Orbits of ψ.**
- The homologies with centre P and axis L form a group of order dividing 19, so it is ⟨ψ⟩. It is regular on the 19 points ≠ P of each line r through P that are not on L.
- Dually, for R ∈ L, ⟨ψ⟩ is regular on the 19 lines through R other than L and RP.

**τ.** τ fixes P and L (they are determined by ψ). By Lemma 2 of [`sylow.md`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/blob/main/notes/sylow.md), τ fixes exactly one point and one line, so its antiflag is (P, L). Hence τ is semiregular on the 21 points of L (3 orbits) and on the 21 lines through P.

**Coordinates.**
- Rows: the 21 lines r through P. On each, choose a base point x_r (not P, not on L).
- Columns: the 21 points R_c of L. Through each, choose a base line m_c (not L, not R_cP).
- W[r][c] = a if ψ^a x_r ∈ m_c. It is defined unless R_c = r ∩ L (a **hole**): otherwise m_c meets r in a point other than P and r ∩ L.

**The plane condition.** For distinct rows r ≠ r′, the 19 differences W[r][c] − W[r′][c] over the columns c defined in both are distinct (each element of Z₁₉ once).
- The points ψ^a x_r and ψ^{a′} x_{r′} lie on distinct lines through P, so exactly one line joins them. It is neither L nor a line through P, so it is ψ^b m_c for a unique (c, b).
- ψ^b m_c contains ψ^{W[r][c] + b} x_r. So (c, b) covers the pair (a, a′) iff a − a′ = W[r][c] − W[r′][c] and b = a − W[r][c].
- Each of the 19² pairs (a, a′) is covered exactly once iff the differences are distinct. Conversely, such a W defines a plane of order 20 (this is how `verify.py` builds it).
- This is a generalised Bhaskar Rao design BGW(21, 20, 19) over Z₁₉.

**Using τ.** Write the rows as (i, t) = τ^t r_i and the columns as (j, s) = τ^s R_j (i, j ∈ {0, 1, 2}, t, s ∈ Z₇).
- Take x_{(i,t)} = τ^t x_{(i,0)} and m_{(j,s)} = τ^s m_{(j,0)}. Since τ commutes with ψ, W[(i,t)][(j,s)] = φ[i][j][s − t] for an array φ (3 × 3 × 7 entries in Z₁₉).
- Label the columns so that R_{(i,t)} = r_{(i,t)} ∩ L (r ↦ r ∩ L is τ-equivariant). The holes are then φ[i][i][0].
- **Normalisation.** Replacing the base points of a row orbit by ψ^e x shifts that orbit's values, and likewise for columns. Only differences matter, so 2B − 1 = 5 shifts are free. Replacing ψ by a power multiplies all values by a unit. The programs fix φ[0][j][0] = 0 (j ≥ 1), φ[i][0][0] = 0 (i ≥ 1), φ[0][0][1] = 0, and restrict the first free cell to 0 or 1.

**Result.** For (N, B, T) = (19, 3, 7) there is **no solution**: no plane exists.

| program | method | nodes | solutions |
|---|---|---|---|
| `zsearch.c` | fixed cell order, difference sets | 924,758,021 | 0 |
| `zcheck.c` (written separately) | dynamic cell choice (MRV), forward checking | 540,900,473 | 0 |

The two programs use different formulations of the search, so their node counts need not agree. `zcheck` also finds no solution for T = 21 (B = 1), which is implied by T = 7.

**Controls** (both programs; every solution is turned into a plane and checked by `verify.py`).
- PG(2, 4), PG(2, 8), PG(2, 16): solutions exist and are all planes.
- n = 6, 10: no solution, as there is no plane.
- The normalisation loses no solutions: without it, the count equals the count with the shifts fixed × N^{2B−1} (e.g. PG(2, 8), B = T = 3: 36 → 605,052 = 36 · 7⁵).
- The full table is in [`../code/z133/README.md`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/blob/main/code/z133/README.md).

## 2. Theorem 19h

Let ψ be a homology of order 19 with centre P and axis L, and H = ⟨ψ⟩.

### (a) The Sylow 19-subgroup is H

By Proposition 12 of [`sylow.md`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/blob/main/notes/sylow.md), Sylow 19-subgroups have order 19.

### (b) The centraliser of ψ

Every element of C_G(ψ) preserves Fix(ψ) = L ∪ {P}, so it fixes P and L.

- **2-elements.** An involution t ∈ C_G(ψ) is an elation. Its fixed lines are the lines through its centre, and L is one of them, so **its centre lies on L**. (Also P lies on its axis.)
  - Let S be a 2-subgroup of C_G(ψ) and z ∈ Z(S) an involution with centre C ∈ L. S fixes C.
  - For R ∈ L ∖ {C}, an involution in S_R would fix P, R and C, which are not collinear. Elations have collinear fixed points. So S_R = 1.
  - S is semiregular on the 20 points of L ∖ {C}, so |S| divides 4.
- **3-elements.** Let ρ ∈ C_G(ψ) have order 3.
  - If ρ is of Fano type, ψ acts on F = Fix(ρ) through PGL(3, 2), of order 168, prime to 19. So ψ fixes the 7 points of F. But at most 3 of them lie on L, so at least 3 lie off L ∪ {P}, the set of fixed points of ψ. Contradiction.
  - So ρ is of antiflag type. It fixes P, so its antiflag is (P, L′) with L′ a ψ-invariant line not through P, i.e. L′ = L.
  - A 3-subgroup of C_G(ψ): every non-trivial element has a power of order 3 fixing no point of L, so the subgroup is semiregular on the 21 points of L, of order ≤ 3.
- **5-elements.** Let τ ∈ C_G(ψ) have order 5. τ fixes P and L. By Lemma 2 and its Remark in [`sylow.md`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/blob/main/notes/sylow.md), the fixed points of τ lie on a line l_τ and its fixed lines pass through c_τ ∈ l_τ.
  - τ fixes the antiflag (P, L), so it is not of flag type. So c_τ ∈ L (L is fixed) and P ∈ l_τ, hence l_τ = P c_τ.
  - ψ preserves Fix(τ) and fixes l_τ (a line through P). On l_τ ∖ {P, c_τ}, ψ is regular (19 points), so Fix(τ) meets it in 0 or 19 points. So f(τ) ∈ {2, 21}; f ≡ 1 (mod 5) gives f = 21.
  - So τ is an elation with centre c_τ and axis P c_τ.
  - Let S be a 5-subgroup of C_G(ψ) and z ∈ Z(S) of order 5. Every element of order 5 of S commutes with z, so it fixes c_z; its only fixed point on L is its centre, so its centre is c_z. So no non-trivial element of S fixes a point of L ∖ {c_z}, and |S| divides 20: |S| ≤ 5.
- **7-elements.** None, by Proposition H7. (Without it: at most 7, by Theorem S.1.)
- **19-elements.** H, by (a). No other prime divides |G|.

So |C_G(ψ)| divides 19 · 4 · 3 · 5 = 19 · 60 (with Proposition H7), or 19 · 420 (without).

### (c) Normal subgroups of order prime to 19 centralise ψ

Let O be the largest normal subgroup of G of order prime to 19.
- For each prime p, ψ normalises a Sylow p-subgroup S_p of O (their number divides |O|, so it is prime to 19).
- |S_p| ≡ |C_{S_p}(ψ)| (mod 19). The difference is p^b(p^{a−b} − 1) with p^a = |S_p|. The order of p modulo 19 is 18, 18, 9, 3 for p = 2, 3, 5, 7, larger than a − b ≤ 6, 3, 3, 1 (even with the first bounds 2⁶, 3³, 5³, 7 of [`sylow.md`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/blob/main/notes/sylow.md)). So S_p = C_{S_p}(ψ).
- These Sylow subgroups, one for each p, generate O (the subgroup they generate has order divisible by every prime power dividing |O|). So **O ≤ C_G(ψ)**.

### (d) The minimal normal subgroup of G/O

Put Ḡ = G/O. Ḡ has no non-trivial normal subgroup of order prime to 19, so a minimal normal subgroup M̄ has order divisible by 19. It is Z₁₉ or T^k with T simple; 19² ∤ |G| gives k = 1, and by Lemma 16 of [`order7.md`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/blob/main/notes/order7.md) the only non-abelian simple T with 19 | |T| and |T| dividing |G| is PSL(2, 19).

**Case M̄ ≅ Z₁₉.** Its preimage is HO = H × O (by (c)). H is characteristic in it, so **H ⊴ G**. Then G preserves Fix(ψ): it fixes P and L (L is the only line fixed pointwise, P the only fixed point off L). G/C_G(ψ) embeds in Aut(Z₁₉) ≅ Z₁₈, so |G| divides 18 · |C_G(ψ)|, which divides 20520 (or 19 · 420 · 18 without Proposition H7).

### (e) The case M̄ ≅ PSL(2, 19) does not occur

Let M be the preimage of M̄. Standard facts on PSL(2, 19): it acts 2-transitively on its 20 Sylow 19-subgroups as on PG(1, 19); the stabiliser of two points is cyclic of order 9; a Sylow 19-subgroup fixes one point and is regular on the other 19; the stabiliser of a point is Z₁₉ ⋊ Z₉.

**Setup.**
- The Sylow 19-subgroups of M are H_x (x ∈ PG(1, 19)), each of order 19. H_x is the unique Sylow 19-subgroup of H_x O = H_x × O. Conjugation by M permutes them as M̄ permutes PG(1, 19).
- H_x is generated by a conjugate ψ_x of ψ, a homology with centre P_x and axis L_x. O ≤ C_G(ψ_x) for all x ((c) and O ⊴ G).
- The maps x ↦ P_x and x ↦ L_x are M-equivariant. By 2-transitivity each is constant or injective.

**Not all centres equal.** Suppose all P_x = P. Then Y = ⟨H_x : x⟩ fixes every line through P. YO/O is a non-trivial normal subgroup of M̄, so it is M̄, and Y contains a 3-element y ≠ 1. y fixes every line through P, so it is a perspectivity with centre P (standard), of order divisible by 3. But that order divides 19 or 20. Contradiction. **Dually, not all axes are equal.** So the centres are distinct and the axes are distinct.

**All centres on one line m; all axes through one point Q ∈ m.**
- ψ_∞ fixes H_∞ and permutes the other 19 subgroups H_x transitively, so it permutes the 19 centres P_x (x ≠ ∞) transitively. ψ_∞ fixes every line through P_∞, so these 19 points lie on one line m_∞ through P_∞.
- Likewise for x = 0, giving m₀ ∋ P₀. m_∞ and m₀ share P₁ and P₂ (say), so m_∞ = m₀ =: m contains all 20 centres.
- ψ_x fixes exactly two points of m: P_x and m ∩ L_x (m ≠ L_x as P_x ∉ L_x). It moves the other 19 centres. So m ∩ L_x is the 21st point Q of m, for every x. The 20 axes are distinct lines through Q, other than m.

**O is small.** O commutes with every ψ_x, so it fixes every P_x and every L_x, hence every point of m and every line through Q. So O consists of elations with centre Q and axis m, and |O| divides 20. In particular O contains no element of order 3.

**An element ρ of order 3.** Let C = C_G(O), normal in G. Each H_x ≤ C, so Y ≤ C ∩ M, and YO/O = M̄.
- Take ρ̄ ∈ M̄ of order 3 in the stabiliser of the points ∞, 0. Take y ∈ Y with image ρ̄, and let ρ be its 3-part. Then ρ ∈ C maps to ρ̄, and ρ³ ∈ O has no 3-part, so ρ has order exactly 3.
- ρ normalises H_∞O = H_∞ × O, hence H_∞; likewise H₀. So ρ fixes P_∞, P₀, the line m = P_∞P₀, and L_∞, hence Q.
- ρ has ≥ 3 fixed points, so it is of Fano type (Lemma 2 of [`sylow.md`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/blob/main/notes/sylow.md)). Let F = Fix(ρ). m, L_∞, L₀ are lines of F.

**Labels in F.** F ∩ L_∞ = {Q, U₁, U₂} and F ∩ L₀ = {Q, V₁, V₂}. The 7 points P_∞, P₀, Q, U₁, U₂, V₁, V₂ are distinct (L_∞ ∩ m = L₀ ∩ m = L_∞ ∩ L₀ = Q). The two lines of F through P_∞ other than m are a₁ = P_∞U₁V₁ and a₂ = P_∞U₂V₂ (after renaming). The two through P₀ are then b₁ = P₀U₁V₂ and b₂ = P₀U₂V₁ (b₁ = P₀U₁V₁ would equal a₁ and contain P_∞, P₀, so be m).

**Two conjugates of ρ.**
- Let y = ψ_∞(0), i.e. ψ_∞H₀ψ_∞⁻¹ = H_y, and choose j with ψ₀^j(∞) = y.
- Put ρ′ = ψ_∞ρψ_∞⁻¹ and ρ″ = ψ₀^jρψ₀^{−j}. Both lie in C (C ⊴ G) and normalise H_y.
- In M̄, the subgroups of order 3 of the point stabiliser H̄_y ⋊ Z₉ are conjugate under H̄_y. So ⟨ρ̄″⟩ = h̄⟨ρ̄′⟩h̄⁻¹ for some h ∈ H_y. Then h⟨ρ′⟩h⁻¹ ≤ ⟨ρ″⟩ × O, whose only subgroup of order 3 is ⟨ρ″⟩. So **h⟨ρ′⟩h⁻¹ = ⟨ρ″⟩**.
- h fixes L_y pointwise, so **Fix(ρ′) ∩ L_y = Fix(ρ″) ∩ L_y**. (This needs ρ ∈ C: elements of O do not fix L_y pointwise.)

**Contradiction.**
- ψ_∞ fixes each a_i (a line through P_∞) and maps L₀ to L_y. So a_i ∩ L_y = ψ_∞(V_i) ∈ Fix(ρ′).
- Likewise ψ₀^j fixes each b_i and maps L_∞ to L_y. So b_i ∩ L_y = ψ₀^j(U_i) ∈ Fix(ρ″).
- L_y is a fixed line of ρ′ and ρ″ carrying 3 fixed points: Q (fixed by ψ_∞ and ψ₀) and two more. So {a₁ ∩ L_y, a₂ ∩ L_y} = {b₁ ∩ L_y, b₂ ∩ L_y}.
- So a₁ and some b_k meet in a point X ∈ L_y. X ≠ Q (a₁ ∩ m = P_∞). They also meet in U₁ ∈ L_∞ or V₁ ∈ L₀, which is not on L_y (L_y meets L_∞ and L₀ only in Q). So a₁ and b_k share two points, and a₁ ≠ b_k (else = m). Contradiction. ∎

*Control.* In PG(2, q), the homologies with centre on a line m and axis through a point Q ∈ m generate a solvable group (matrices [[1,0,0],[a,b,0],[c,d,1]] in suitable coordinates). A doubly transitive family of q + 1 homology groups, as in (e), does not occur. In PG(2, q) the homology group is not normal because PSL(3, q) is a minimal normal subgroup; for n = 20 the list of simple groups (Lemma 16) rules this out.

## References

- D. Ghinelli, D. Jungnickel, On finite projective planes in Lenz–Barlotti class at least I.3, Adv. Geom. (2003), Special Issue, S28–S48 (via Proposition 12 of [`sylow.md`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/blob/main/notes/sylow.md)).
- E. Kramer, On projective planes of order 20, Rad. Mat. 1 (1985) 173–177 (zbMATH 0588.51007). Not used.
