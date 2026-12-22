# A homology of order 19 forces Aut Π ≅ Z₁₉

Π is a projective plane of order 20 and G = Aut Π. This note continues [`homology19.md`](homology19.md).

**Theorem H.** If Π has a homology ψ of order 19, then **G = ⟨ψ⟩ ≅ Z₁₉**.

This replaces the bound "|G| divides 20520" of Theorem 19h (and |G| ≤ 760 in the other repository). Together with Theorem 8 of [`order19_normalizer.md`](order19_normalizer.md) (triangle type), it gives: *if Π has a collineation of order 19, then Aut Π ≅ Z₁₉*, without Kramer 1985.

The proof has a part by hand (§1–§5) and two computer searches (§6, §7):

| step | content | method | confidence |
|---|---|---|---|
| Lemma 1.1, Theorem H1 | the normal form is symmetric; Π has a polarity inverting ψ; G = ⟨ψ⟩ ⋊ K with K the centraliser of a polarity | by hand (uses Theorem 19h for G = HK) | 97% |
| Lemma H2 | an element of C_G(ψ) of order prime to 19 fixing a point of the axis is 1 or an involution; no elements of order 4 or 5 in C_G(ψ) | by hand | 97% |
| Lemma H3 | an involution of C_G(ψ) acts on the axis as one colour class; no Klein four-group in C_G(ψ) | by hand, Baer 1946 | 95% |
| Lemma H4 | no collineation inverts ψ | by hand (a rationality argument) | 95% |
| Theorem H5 | \|G\| divides 342 = 2 · 3² · 19 | by hand, from H1–H4, Theorem 19h, H7, Theorem S | 90% |
| Computation 6 | no element of order 3 | computer, two programs | 96% |
| Computation 7 | no involution commutes with ψ | computer, two programs | 96% |
| Theorem H | G ≅ Z₁₉ | H5 + Computations 6, 7 | 88% |

Confidences are our own estimates after an independent re-check of the proofs and an independent second implementation of the searches; not peer reviewed.

**What it rests on.** Theorem 19h (H ⊴ G) uses Lemma 16 of [`order7.md`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/blob/main/notes/order7.md) (CFSG) and Proposition 12 of [`sylow.md`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/blob/main/notes/sylow.md) (Ghinelli–Jungnickel 2003). Theorem H5 also uses Proposition H7 (computer) and the shape of the Sylow 3-subgroups (Theorem 9 of `sylow.md`). Lemma H3 uses Baer's theorem on absolute points. Theorem H1 itself and Lemmas H2–H4 use none of these. Kramer 1985 is not used.

**Literature.** That a plane with a full homology group corresponds to a generalised conference matrix (a BGW(n + 1, n, n − 1)) is known (Jungnickel 1982). Theorem H1 may be in Ionin 2007 (cf. [I]), which works with this correspondence; we could not read that paper and know it only from its zbMATH review. We found Lemmas H2–H5 and the computations nowhere in the literature.

## 1. Normal form and the polarity

Let ψ have centre P and axis L, H = ⟨ψ⟩, and let A₀, …, A₂₀ be the points of L. H is regular on the 19 points ≠ P, A_k of each line PA_k, and on the 19 lines ≠ L, PA_i through each A_i ([`homology19.md`](homology19.md) §1).

Choose a base point Q_{k,0} on each PA_k and a base line line(i, 0) through each A_i, and put Q_{k,h} = ψ^h Q_{k,0}, line(i, r) = ψ^r line(i, 0). Define w_ik ∈ Z₁₉ (i ≠ k) by

  Q_{k,h} ∈ line(i, r) ⇔ h = w_ik + r.

(This is the array W of [`homology19.md`](homology19.md) §1, transposed, with the lines PA_k through P and the points A_i of L indexed by the same set {0, …, 20}; the hole is the diagonal.) Π is a plane if and only if for rows i ≠ j the 19 differences w_ik − w_jk (k ≠ i, j) are all the elements of Z₁₉. Changing the base points and lines replaces w_ik by w_ik + a_i + b_k.

**Lemma 1.1.** Put s_i = Σ_{k≠i} w_ik. Then w_ij − w_ji = s_i − s_j.

*Proof.* The differences of rows i and j sum to Σ_{x∈Z₁₉} x = 0 (19 is odd). The left side is (s_i − w_ij) − (s_j − w_ji). ∎

**Normal form.** Shift so that row 0 and column 0 are 0. For i ≥ 1, the condition for rows i and 0 says {w_ik : k ≠ 0, i} = Z₁₉, so s_i = 0; also s₀ = 0. By Lemma 1.1 **W is symmetric**. Write c(i, k) = w_ik for i, k ∈ {1, …, 20}, i ≠ k. Then:

- for each i, k ↦ c(i, k) is a bijection {1..20} ∖ {i} → Z₁₉; so c is a **1-factorisation of K₂₀ with colour set Z₁₉**, and f_x(i) = k ⇔ c(i, k) = x defines fixed-point-free involutions f_x;
- for i ≠ j ≥ 1: {c(i, k) − c(j, k) : k ≠ i, j} = Z₁₉ ∖ {0}.

**Theorem H1.** With W symmetric, the map

  δ: Q_{k,h} ↔ line(k, −h), A_k ↔ PA_k, P ↔ L

is a polarity of Π. It inverts ψ, and its absolute points are exactly the 21 points of L.

*Proof.* Q_{k,h} ∈ line(i, r) ⇔ h = w_ik + r ⇔ −r = w_ki − h ⇔ Q_{i,−r} ∈ line(k, −h). A_k ∈ line(i, r) ⇔ i = k ⇔ Q_{i,−r} ∈ PA_k. The incidences with P, L and the lines PA_k are checked the same way. δ² = 1 and δψδ⁻¹ = ψ⁻¹. Q_{k,h} is not on line(k, −h) (that line meets PA_k only in A_k), P ∉ L, and A_k ∈ PA_k. ∎

**Consequences.** Let Δ be the set of correlations κ with κ(P) = L, κ(A_k) = PA_k for all k, and κψκ⁻¹ = ψ⁻¹.

- Δ = {δψ^j : j ∈ Z₁₉}: for κ ∈ Δ, the collineation δκ fixes P, every point A_k (κ(A_k) = PA_k, δ(PA_k) = A_k) and every line PA_k (κ(PA_k) = L ∩ PA_k = A_k), and commutes with ψ; so it is a homology with centre P and axis L, an element of H.
- By Theorem 19h of [`homology19.md`](homology19.md), H ⊴ G and G fixes P and L. So G acts on Δ by conjugation (gδg⁻¹ maps gA_k to P·gA_k and inverts gψg⁻¹ = ψ^m). H is transitive on Δ: ψδψ⁻¹ = δψ⁻².
- Hence **G = H ⋊ K** with K = C_G(δ), and C_G(ψ) = H × K₀ with K₀ = C_K(ψ).

*Control (computer, [`ctl_polarity.py`](../code/homology19/ctl_polarity.py)).* For PG(2, q), q = 4, 8, 16, 32: the normal form is symmetric, δ is a polarity, the f_x are fixed-point-free involutions and the 1-factorisation has the property above.

## 2. Lemma H2

**Lemma H2.** Let g ∈ C_G(ψ) have order prime to 19 and fix a point of L. Then g² = 1.

*Proof.* Use the normal form with base A₀ = the fixed point. Since g commutes with ψ and fixes P and L, g(Q_{k,h}) = Q_{gk, h+β_k} and g(line(i, r)) = line(gi, r + α_i), and w_{gi,gk} = w_ik + β_k − α_i. Row 0 and column 0 give β_k = α₀ (k ≥ 1) and α_i = β₀ (i ≥ 1). So c(gi, gk) = c(i, k) + e with e = α₀ − β₀; iterating r = |g| times gives re = 0, so e = 0: **g preserves every colour**, g f_x = f_x g.

- If g fixes a vertex i ≥ 1, it fixes every f_x(i), hence every point of L; it also fixes every line through P, so g ∈ H, and g = 1. So g ≠ 1 is semiregular on {1, …, 20}.
- Take i and x = c(i, gi). Then c(gi, g²i) = x, and by symmetry c(gi, i) = x. In row gi the colour x occurs once, so g²i = i, and g² = 1 by semiregularity. ∎

- An element of order 5 of C_G(ψ) fixes a point of L (21 ≡ 1 mod 5); an element of order 4 fixes a point of L (its orbits on the 21 points have length 1, 2 or 4). So **C_G(ψ) has no element of order 4 or 5.**
- *Control.* In PG(2, q), q = 4, 8, 16, 32, the colour-preserving permutations of the vertices are q in number, all involutions or 1.

## 3. Lemma H3

Let t ∈ C_G(ψ) be an involution. It is an elation; its centre A₀ lies on L and its axis is PA₀ ([`homology19.md`](homology19.md) §2(b)).

**Lemma H3.** In the normal form with base A₀, t acts on {1, …, 20} as f_{x₀} for one colour x₀.

*Proof.* As in §2, with α = β = 0 since t fixes the axis pointwise and every line through A₀: t(Q_{k,h}) = Q_{tk,h}, t(line(i, r)) = line(ti, r). So t commutes with the polarity δ₀ of the normal form, and δ₀t is a polarity. Its absolute points are A₀ and, for each k ≥ 1, the point Q_{k,h_k} with 2h_k = c(k, tk): 21 = n + 1 points. Since n = 20 is even, they are collinear (Baer 1946, [B]). The line through A₀ and Q_{1,h₁} is line(0, h₁) = {A₀} ∪ {Q_{k,h₁} : k}, so all h_k are equal: c(k, tk) = x₀ for all k. ∎

**Corollary.** C_G(ψ) contains no Klein four-group, so its Sylow 2-subgroup has order ≤ 2.

*Proof.* Let S ≅ Z₂² ≤ C_G(ψ). Its involutions have a common centre A₀ and S is semiregular on L ∖ {A₀} ([`homology19.md`](homology19.md) §2(b)). By Lemma H3 they act as f_{x₁}, f_{x₂}, f_{x₃}. Take a fourth colour x. f_x commutes with S (Lemma H2), so it permutes the 5 orbits of S on the 20 vertices; 5 is odd, so it fixes an orbit B. S is regular and abelian on B, so f_x|_B is the restriction of some s ∈ S; s ≠ 1 because f_x has no fixed point. So f_x(b) = f_{x_s}(b) for b ∈ B, and x = x_s, a contradiction. With Lemma H2 (no element of order 4) and the bound |S| ≤ 4 of [`homology19.md`](homology19.md) §2(b), the Sylow 2-subgroup has order ≤ 2. ∎

*Control.* In PG(2, q), q ≥ 8, the analogue of 5 is q/4, which is even, and Klein four-groups exist.

## 4. Lemma H4

**Lemma H4.** No collineation inverts ψ. So N_G(H)/C_G(H) = G/C_G(ψ) has odd order.

*Proof.* Suppose g inverts ψ. Writing g = hk (h ∈ H, k ∈ K), k also inverts ψ, and so does its 2-part; so we may take g ∈ K a 2-element.

- g is not an involution: an involution is an elation fixing P, with axis PA_k for some k; it fixes the 19 points Q_{k,h} of the axis, but g Q_{k,h} = g ψ^h Q_{k,0} = ψ^{−h} Q_{k,0} = Q_{k,−h}.
- So g² ≠ 1. g² ∈ K₀ is a 2-element of C_G(ψ), so g² = t is an involution (§3) and g has order 4.
- κ = δg is a correlation commuting with ψ and with g, and κ² = t. Let B be the 421 × 421 matrix with B_XY = 1 ⇔ X ∈ κ(Y), on V = Q^{points}. Then (B²)_XZ = |κ⁻¹(X) ∩ κ(Z)|, so **B² = J + 20 P_t** (P_t the permutation matrix of t). B commutes with the action of Γ = ⟨ψ, g⟩ (order 76).
- Let λ be a non-trivial character of H and χ the character of Γ induced from λ ⊗ 1 on H × ⟨t⟩ (degree 2; it is a character of the dihedral quotient Γ/⟨t⟩, realisable over F = Q(ζ₁₉)⁺ and absolutely irreducible). Its multiplicity m in V: the λ-eigenspace of ψ on V has dimension 21 (one vector e_k for each orbit Q_{k,·}); t fixes e₀ and swaps the other 20 in pairs, so the t = +1 part has dimension 11, and m = 11 by Frobenius reciprocity.
- B acts on the 11-dimensional multiplicity space over F, and there B² = 20 (P_t = 1, J = 0). So (det)² = 20¹¹ with det ∈ F, i.e. √20 ∈ F. But √5 ∉ Q(ζ₁₉) (its only quadratic subfield is Q(√−19)). Contradiction. ∎

*General form.* The argument works when n ≡ 0 (mod 4), √n ∉ Q(ζ_{n−1}) and H1, H2 hold for a cyclic homology group of order n − 1: the multiplicity is (n + 2)/2, which is odd. It gives "no collineation inverts ψ"; that N(H)/C(H) is odd needs n − 1 prime.

## 5. Theorem H5

**Theorem H5.** If Π has a homology ψ of order 19, then G = H ⋊ K with |K| dividing 18, so |G| divides 342. K₀ = C_K(ψ) is 1, Z₂, Z₃ or S₃, and K/K₀ is isomorphic to a subgroup of Z₉. 5 ∤ |G|.

*Proof.* The prime divisors of |K₀|:
- 2: at most 2 (§3); 5: none (§2); 7: none (Proposition H7); 19: none (H ∩ K = 1);
- 3: at most 3 (a 3-subgroup of C_G(ψ) is semiregular on L, [`homology19.md`](homology19.md) §2(b)).

So |K₀| divides 6. An element u of order 6 would fix the centre of the involution u³, a point of L, contradicting Lemma H2. So K₀ ∈ {1, Z₂, Z₃, S₃}. K/K₀ embeds in Aut(H) ≅ Z₁₈ and has odd order (Lemma H4), so it is a subgroup of Z₉, and |K| divides 54. A Sylow 3-subgroup T of K has |T ∩ K₀| ≤ 3 and T/(T ∩ K₀) cyclic. If |T| = 27, T is 3^{1+2}_+ (Theorem 9 of [`sylow.md`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/blob/main/notes/sylow.md)), which has exponent 3 and no cyclic quotient of order 9. So |T| ≤ 9 and |K| divides 18. ∎

## 6. Computation 6: no element of order 3

**Proposition 6.** If Π has a homology ψ of order 19, then G has no element of order 3.

*Reduction (by hand).* Let ρ ∈ G have order 3. It normalises H. ρ permutes the 19 polarities of Δ (§1); 19 ≡ 1 (mod 3), so it fixes one, and after conjugation by an element of H, ρ ∈ K = C_G(δ). In the symmetric form,

  ρ(Q_{k,h}) = Q_{πk, mh+β_k}, ρ(line(i, r)) = line(πi, mr + α_i), m³ = 1,

and ρδ = δρ gives α_k = −β_k and w_{πi,πk} = m·w_ik + β_i + β_k. The changes of base Q′_{k,h} = Q_{k,h+b_k}, line′(k, r) = line(k, r − b_k) keep δ and replace β_k by β_k + m b_k − b_{πk}; on a 3-cycle of π this can be made 0 (using ρ³ = 1), and on a fixed index with m ≠ 1 as well. So we may assume

  **w_{πi,πk} = m·w_ik**, W symmetric, and rows i ≠ j have differences covering Z₁₉.

Cases (replacing ρ by ρ⁻¹ if necessary, m ∈ {1, 7}):
- **(A)** m = 1: ρ ∈ C_G(ψ) is of antiflag type (P, L) and semiregular on L; π consists of seven 3-cycles.
- **(B1)** m = 7, ρ of Fano type (P a point and L a line of the Fano subplane): π fixes 3 points of L and has six 3-cycles.
- **(B2)** m = 7, ρ of antiflag type (P, L): π consists of seven 3-cycles.

The first row is normalised further, and the remaining symmetries (permuting the cycles, rotating a cycle, multipliers, and ρ ↔ ρ⁻¹ in case A, swapping the two other fixed indices in case B1) are divided out. The program `gen_rows.py` lists the classes of first rows with their sizes; `zrho2` searches each class to the end.

**Result.**

| case | classes of first rows | sum of the class sizes | nodes | solutions |
|---|---|---|---|---|
| (A) m = 1 | 112 | 1,746,800,640 | 1,557,439 | **0** |
| (B1) Fano type, m = 7 | 479 | 2,740,398,480 | 5,687,684 | **0** |
| (B2) antiflag type, m = 7 | 30 | 217,825,200 | 424,964 | **0** |

A second implementation (`vclasses.py` + `vsolve`, written from the specification without the first program's source or logs) gives the same classes, the same class sizes and 0 solutions in each case. The symmetries used to form classes were checked on explicit matrices (`symcheck.py`).

*Controls.* N = 7 (PG(2, 8)): Σ (solutions in a class × class size) equals the number of solutions of the search without symmetry reduction: (A) 36 = 36, (B1) 36 = 36, (B2) 0 = 0, for both implementations. N = 13 (order 14, no plane): 0 in all three cases; the class sizes add up to Knuth estimates of the unreduced searches.

## 7. Computation 7: no involution commutes with ψ

**Proposition 7.** If Π has a homology ψ of order 19, then C_G(ψ) has no involution.

*Reduction (by hand).* Let t ∈ C_G(ψ) be an involution with centre A₀. By Lemma H3, in the normal form with base A₀, t = f_{x₀} on {1, …, 20}; adding a constant to all c(i, k) (a change of base) gives x₀ = 0. Then t fixes index 0, pairs the other 20, c(ti, tk) = c(i, k), and c(k, tk) = 0. Number the pairs (2p − 1, 2p). The condition for rows 1 and 2 = t(1) says that the pairs {c(1, 2p − 1), c(1, 2p)} (p ≥ 2) have differences ± covering Z₁₉ ∖ {0} once: row 1 is a **starter** of Z₁₉. There are 25,905 starters, 1453 classes under multipliers (`gen_starters.py`).

**Result.** `INV=1 zrho2 19 1 1 rows_19_t.txt`: 1453 classes (sum of class sizes 4,813,008,076,800), 7,274,466 nodes, **0 solutions**. The second implementation gives the same classes and sizes and 0 solutions.

*Controls.* N = 7: Σ (solutions × class size) = 96 = the unreduced count. N = 15 (PG(2, 16)): solutions exist (1,290,240 counted with class sizes, both implementations). N = 9, 11, 13: none.

## 8. Proof of Theorem H

By Theorem H5, G = H ⋊ K with |K| dividing 18. By Proposition 6, 3 ∤ |K|, so |K| ≤ 2. If |K| = 2, then K = K₀ (K/K₀ has odd order), so K is generated by an involution commuting with ψ, which Proposition 7 excludes. So K = 1 and G = H ≅ Z₁₉. ∎

## 9. Re-checks

- The proofs of §1–§5 and the reductions of §6–§7 were re-derived by a separate agent; no error was found (a few wordings were corrected: the fixed point of an element of order 4 on L comes from 21 being odd; the general form of Lemma H4 gives "N(H)/C(H) odd" only for n − 1 prime; Baer's theorem is used in the form "n even and exactly n + 1 absolute points ⇒ collinear").
- The second implementation of §6–§7 shares no code with the first, but it was written from the same specification and branches in the same order: its node counts equal those of `zrho2` in every class of cases B1 and T and in 88 of the 112 classes of case A (in case B2 they differ). So it checks the implementation, not a different method.
- [`controls/check_pg.py`](../code/homology19/controls/check_pg.py) checks the statements of §1–§6 in PG(2, 4) and PG(2, 8): the normal form is symmetric, δ is a polarity with the absolute points on L, Lemma H2, the involutions act as colours, the multiplicity (q + 2)/2, and the form of order-3 elements of K.

## References

- [B] R. Baer, Polarities in finite projective planes, Bull. Amer. Math. Soc. 52 (1946) 77–93 (Corollary 2, p. 83).
- [I] Y. J. Ionin, Generalized conference matrices and projective planes, European J. Combin. 28 (2007) 1943–1954, doi:10.1016/j.ejc.2006.08.006. We have not read the paper; we know it from its zbMATH review (Zbl 1126.51002), which says that it studies the correspondence between (p, L)-transitive planes and generalized conference matrices of index 1 and proves that in a plane of odd order n every abelian group of n − 1 homologies contains a unique involution.
- D. Jungnickel, On automorphism groups of divisible designs, Canad. J. Math. 34 (1982) 257–297 (Proposition 6.10).
- D. Ghinelli, D. Jungnickel, On finite projective planes in Lenz–Barlotti class at least I.3, Adv. Geom. (2003), Special Issue, S28–S48 (through Theorem 19h).
- E. Kramer, On projective planes of order 20, Rad. Mat. 1 (1985) 173–177 (zbMATH 0588.51007). Not used.
