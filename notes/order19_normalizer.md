# Collineations of order 19 of a projective plane of order 20: the normaliser

Π is a projective plane of order 20 (v = 421 points, 421 is prime), G = Aut Π. All proofs here are by hand, except that Theorem 8 combines them with the computer results of [`d19.md`](d19.md) and [`order3.md`](order3.md).

**The main results (Proposition 4, Theorem 6, Corollary 7) use only [GJ] and the standard facts below; Theorem 8 adds computer results (types D19, B, A1, A7).** [K], [C] and [G] are used only in Lemma 1.

Results used without proof:

- **[GJ]** D. Ghinelli, D. Jungnickel, On finite projective planes in Lenz–Barlotti class at least I.3, Adv. Geom. (2003), Special Issue, S28–S48, Theorem 5.7(c) (p. S45). It says: if a plane of order n ≡ 4 or 6 (mod 8) has an abelian collineation group of order (n − 1)² that fixes a triangle and is regular on the points off the triangle's sides, then n is a square. We have read this paper.

- **[K]** Kramer (1985), Rad. Mat. 1, 173–177: Π has no homology of order 19. This was proved by computer. We have read only the zbMATH review.
- **[C]** Cigić (1985), Rad (Sarajevo) 78, 45–51: Π has no collineation of order 17 (theorem on p. 50, proved by hand). We have read this paper (Zbl 0576.51006).
- **[G]** Gordon (1994), Electron. J. Combin. 1, #R6: there is no cyclic planar difference set of order 20. Hence Π has no collineation of order 421.
- Standard facts:
  - The fixed elements of a collineation form a closed configuration.
  - A proper subplane of order m has m² ≤ n (Bruck).
  - A perspectivity with a given centre and axis has order dividing n (elation) or n − 1 (homology).
  - An involution of a plane of even order is an elation or a Baer involution. Since 20 is not a square, every involution of Π is an elation.

Notation: f is the number of fixed points of a collineation. For a collineation of prime order p, f ≡ 421 (mod p). The number of fixed points on a fixed line is ≡ 21 (mod p), and the number of fixed lines through a fixed point is ≡ 21 (mod p).

## 1. Primes dividing |G|

**Lemma 1.** Every prime divisor of |G| is one of 2, 3, 5, 7, 19.

*Proof.*
- **p ≥ 23, p ≠ 421.** p ∤ 421, so σ fixes a point P. The 21 lines through P cannot contain an orbit of length p > 21, so all of them are fixed. Then σ is a perspectivity, and its order divides 19 or 20. Contradiction.
- **p = 421.** Excluded by [G].
- **p = 17.** Excluded by [C].
- **p = 11, 13.** Here 421 ≡ 3 (mod 11) and 421 ≡ 5 (mod 13), so f ≥ 1. A fixed line carries either 21 fixed points or k fixed points with k ≡ 21 (mod p), that is k = 10 (p = 11) or k = 8 (p = 13). Dually, a fixed point lies on 21 or k fixed lines.
  - 21 fixed points on a fixed line make σ a perspectivity of order 11 or 13. These orders divide neither 19 nor 20, so this is impossible.
  - So, taking a fixed point P, at least k ≥ 8 fixed lines pass through P, and each of them carries k − 1 ≥ 7 fixed points besides P. Therefore the fixed points contain a quadrangle.
  - Then the fixed structure is a subplane of order k − 1 ≥ 7. But Bruck's bound requires (k − 1)² ≤ 20. Contradiction. ∎

## 2. Fixed structures

**Lemma 2.** Every collineation σ of order 19 is either a homology (f = 22) or of *triangle type*: it fixes exactly 3 non-collinear points V₀, V₁, V₂ and exactly the 3 lines through two of them. (By [K] there is no homology of order 19, but we do not use this for the main results.)

*Proof.*
- f ≡ 3 (mod 19). A fixed line carries 2 or 21 fixed points, and a fixed point lies on 2 or 21 fixed lines.
- **21 fixed points on some fixed line.** Then σ is a perspectivity. An elation has f = 21, which is not ≡ 3, so σ is a homology with f = 22.
- **Otherwise, dually as well.** Every fixed point lies on exactly 2 fixed lines and every fixed line carries exactly 2 fixed points, so the number F of fixed lines equals f.
  - Any two fixed points span a distinct fixed line, so f(f − 1)/2 ≤ f, which gives f ≤ 3. With f ≡ 3, f = 3.
  - The 3 fixed points are not collinear, since 3 fixed lines are needed. ∎

For σ of triangle type, call **edges** the lines L_a (the line opposite V_a, that is through the other two vertices). Each edge carries 19 non-fixed points, and they form one ⟨σ⟩-orbit.

**Lemma 3.**
- A collineation of order 7 fixes exactly one point and one line, and they are not incident.
- A collineation of order 3 fixes either a non-incident point–line pair (f = 1) or a Fano subplane (f = 7).
- An involution is an elation (f = 21).

*Proof for orders 3 and 7.* Write p ∈ {3, 7}. Then f ≡ 1 and k ≡ 0 (mod p), where k is the number of fixed points on a fixed line. Go through the possible shapes of the fixed structure:

1. **A subplane of order m.** This needs m ≤ 4, and each fixed line has m + 1 fixed points, so p | 20 − m. For p = 7 there is no such m. For p = 3 only m = 2 is possible, the Fano plane.
2. **All fixed points on one line.** Then f = k ≡ 0, but f ≡ 1. Impossible.
3. **Fixed points on a line l plus one point P off l.** For a fixed point R on l, the line PR has exactly 2 fixed points, but 2 ≢ 0 (mod p). Impossible unless l has no fixed points.
4. **Only P, with l having no fixed points.** Then f = 1. A fixed line through P would carry ≡ 0 fixed points, but it contains P, so it would need at least p fixed points. Hence no fixed line passes through P, and the fixed line is non-incident with P. ∎

## 3. The centraliser and the Sylow 19-subgroup

From now on, σ is a collineation of order 19 of triangle type.

**Proposition 4.** C_G(σ) = ⟨σ⟩, and the Sylow 19-subgroups of G are cyclic of order 19.

*Proof.*
1. **A commuting τ of order prime to 19 that fixes all three vertices is trivial.**
   - τ maps each edge to itself. On the 19 non-fixed points of an edge, ⟨σ⟩ is regular, so τ acts there as a power of σ.
   - Since gcd(|τ|, 19) = 1, τ is trivial there. So τ fixes all 21 points of each of the 3 edges.
   - A collineation fixing two lines pointwise is the identity.
2. **Every τ ∈ C_G(σ) permutes the vertices.** These are the fixed points of σ.
3. **τ of prime order r ≥ 5, r ≠ 19.** Such a τ cannot move 3 points non-trivially, so it fixes the vertices and τ = 1 by step 1.
4. **τ an involution.** τ is an elation. Its axis is ⟨σ⟩-invariant, hence an edge, so τ fixes two vertices and therefore all three. By step 1, τ = 1.
5. **τ of order 3.** If τ fixes the vertices, τ = 1 by step 1. Otherwise τ permutes them cyclically.
   - Fix(τ) is ⟨σ⟩-invariant and contains no vertex, so 19 divides f(τ).
   - But f(τ) ∈ {1, 7} by Lemma 3. Contradiction.
6. **Conclusion for the centraliser.** By steps 3–5, C_G(σ) has no element of prime order other than 19, so C_G(σ) is a 19-group.
7. **Elements of order 19 commuting with σ.** Let τ have order 19 and commute with σ. Then τ fixes the vertices, and on each edge's 19 points τ acts as σ^j for some j.
   - Then τσ^{−j} fixes an edge pointwise, so it is a perspectivity of order 1 or 19. Elations have order dividing 20, so it is 1 or a homology with that edge as axis (and the opposite vertex as centre).
   - Suppose τ ∉ ⟨σ⟩, so that P₂ = ⟨σ, τ⟩ ≅ Z₁₉ × Z₁₉. Doing this for each edge shows that P₂ contains, for each edge L_a, the group K_a of order 19 of homologies with axis L_a and centre V_a. Every non-identity element of P₂ is either in some K_a (54 elements) or of triangle type with the same triangle (306 elements). No non-identity element fixes a point off the edges, so P₂ is regular on those 361 points.
   - Then P₂ is an abelian group of order (n − 1)² as in [GJ], and n = 20 ≡ 4 (mod 8) is not a square. Contradiction. So τ ∈ ⟨σ⟩, and C_G(σ) contains no Z₁₉ × Z₁₉.
8. **No Z₃₆₁.** If τ has order 361 and τ¹⁹ = σ, then τ fixes the vertices and acts on an edge's 19 points as some σ^j. Then τ¹⁹ = σ acts trivially there. Contradiction.
9. So C_G(σ) = ⟨σ⟩. Let P be a Sylow 19-subgroup containing σ. If |P| ≥ 361, then ⟨σ⟩ lies in a subgroup of P of order 361 (in a p-group every subgroup of order p lies in one of order p²). That subgroup is abelian, so it lies in C_G(σ). Contradiction. So P = ⟨σ⟩. ∎

## 4. What can normalise ⟨σ⟩

N_G(⟨σ⟩)/C_G(σ) embeds in Aut(Z₁₉) ≅ Z₁₈.

**Proposition 5.** If N_G(⟨σ⟩) ≠ ⟨σ⟩, then G contains one of the following:

- **(D19)** an involution ι with ισι = σ⁻¹. Then:
  - ι is an elation;
  - it fixes V₀ and interchanges V₁ and V₂;
  - its axis is a line through V₀ other than an edge;
  - its centre lies on L₀.
- **(B)** an element ρ of order 3 normalising ⟨σ⟩, not centralising it, and fixing every vertex. Its fixed structure is a Fano subplane.
- **(A_f)** an element ρ of order 3 normalising ⟨σ⟩, not centralising it, and permuting the vertices cyclically, with f(ρ) = f ∈ {1, 7}.

*Proof.*
1. **Reduction to an element of prime-power order.** Let g ∈ N_G(⟨σ⟩) have image of prime order q ∈ {2, 3} in Z₁₈. Replacing g by a suitable power, we may assume g has q-power order.
   - g^q centralises σ, so g^q ∈ ⟨σ⟩, and it is a q-element, so g^q = 1.
   - Images of order 9, 6 or 18 have a power with image of order 3 or 2, so they reduce to the cases below.
2. **q = 2.** g is an involution, hence an elation, and it inverts σ. It permutes the vertices.
   - If it fixed all three, they would lie on its axis, but they are not collinear. So it fixes one vertex, V₀, and swaps V₁ and V₂.
   - V₀ is fixed, so it is on the axis.
   - L₀ = V₁V₂ is a fixed line, so it passes through the centre.
   - The axis is not an edge: L₁ and L₂ would contain a swapped vertex, and L₀ does not contain V₀.
3. **q = 3.**
   - If g fixes the vertices, its fixed points contain a triangle. By Lemma 3, its fixed structure is then a Fano subplane.
   - Otherwise g permutes the vertices cyclically, and Lemma 3 gives f ∈ {1, 7}. ∎

## 5. The main reduction

**Theorem 6.** If N_G(⟨σ⟩) = ⟨σ⟩, then G = ⟨σ⟩ ≅ Z₁₉.

*Proof.*
1. **A normal complement.** P = ⟨σ⟩ is a Sylow 19-subgroup (Proposition 4) and is central in its normaliser. By Burnside's normal p-complement theorem, G = K ⋊ P with K normal and 19 ∤ |K|.
2. **σ acts fixed-point-freely on K.** C_K(σ) ≤ C_G(σ) ∩ K = 1.
3. **A σ-invariant Sylow subgroup.** Let r be a prime divisor of |K|. By the first bullet of the proof of Lemma 1 (which uses no reference), r is 421 or at most 17. The number of Sylow r-subgroups of K divides |K|, so it is prime to 19. Hence ⟨σ⟩ fixes one of them, R.
4. **The key congruence.** E = Ω₁(Z(R)) is a non-trivial elementary abelian r-group, and σ acts on it fixed-point-freely. Hence |E| ≡ 1 (mod 19).
   The order of r modulo 19 is 18, 18, 9, 3, 3, 18, 9, 18 for r = 2, 3, 5, 7, 11, 13, 17, 421. This gives |E| ≥ 2¹⁸, 3¹⁸, 5⁹, 7³, 11³, 13¹⁸, 17⁹, 421¹⁸ respectively.
5. **Upper bounds on |E|.**
   - **r = 2.** Every non-identity element of E is an elation, with exactly 21 fixed points. By Burnside's lemma, E has 21 + 400/|E| orbits on points. So |E| divides 16.
   - **r = 7.** Every non-identity element of E fixes exactly one point (Lemma 3). The number of orbits is 1 + 420/|E|, so |E| ≤ 7.
   - **r = 3.** E fixes a point Q, since 421 ≡ 1 (mod 3). An element acting trivially on the 21 lines through Q is a perspectivity with centre Q, whose order divides 19 or 20, so it is not of order 3. Hence E embeds in a Sylow 3-subgroup of Sym(21), which has order 3⁹. So |E| ≤ 3⁹.
   - **r = 11, 13, 17.** 421 is not divisible by r, so E fixes a point Q. An element acting trivially on the 21 lines through Q would be a perspectivity of order r, which divides neither 19 nor 20. So E embeds in a Sylow r-subgroup of Sym(21), of order r. So |E| ≤ r.
   - **r = 421.** E acts faithfully on 421 points, so |E| ≤ 421.
   - **r = 5.** E fixes a point Q. The kernel of the action on the 21 lines through Q consists of elations with centre Q. A non-trivial such elation fixes only the lines through Q, so the kernel acts semiregularly on the 400 lines not through Q, and its 5-part is at most 25. The image lies in a Sylow 5-subgroup of Sym(21), of order 5⁴. So |E| ≤ 5⁶.
6. **Conclusion.** In every case the upper bound in step 5 contradicts the lower bound in step 4. Hence K = 1. ∎

**Corollary 7.** Let Π be a projective plane of order 20 that has a collineation of order 19 of triangle type. Then Aut Π ≅ Z₁₉, unless Aut Π contains a subgroup of type D19, B, A1 or A7 of Proposition 5.

**Theorem 8.** Let Π be a projective plane of order 20 that has a collineation of order 19 of triangle type. Then **Aut Π ≅ Z₁₉**.

*Proof.* By Corollary 7 it suffices that none of the types D19, B, A1, A7 occurs. D19: Theorem D of [`d19.md`](d19.md) (by hand) and the computer result there. B, A1, A7: Theorem T3 of [`order3.md`](order3.md) (by computer). ∎

Theorem 8 uses [GJ] (Proposition 4) and computer searches (D19, B, A1, A7). It does not use [K], [C], [G] or CFSG.

**Remark.** Theorem H of [`homology19_group.md`](homology19_group.md) gives the same conclusion when Π has a homology of order 19, without [K]. By Lemma 2 every collineation of order 19 is a homology or of triangle type, so **every plane of order 20 with a collineation of order 19 has Aut Π ≅ Z₁₉**. (With [K] alone, Theorem 8 would already cover every collineation of order 19.)

## 6. Status of the four types (2026-12-22)

None of the four types occurs.

| type | group | status |
|---|---|---|
| D19 | dihedral of order 38 | **does not occur**: Theorem D (by hand, all even n ≥ 6) and a computer search, two independent pairs of programs plus a certificate; see [`d19.md`](d19.md) and [`../code/d19/`](../code/d19/). Theorem C for k = 18 ([`cayley_net.md`](cayley_net.md)) is a further proof |
| B | Z₁₉ ⋊ Z₃ | **does not occur**: two separately written exhaustive searches; see [`order3.md`](order3.md) §2 |
| A1 | Z₁₉ ⋊ Z₃ | **does not occur**: an exhaustive row search and a search through the 500 orbit matrices; see [`order3.md`](order3.md) §3.1 |
| A7 | Z₁₉ ⋊ Z₃ | **does not occur**: the fixed-row problem of the unique orbit matrix, by a search and by CP-SAT; a third, row search is in progress; see [`order3.md`](order3.md) §3.2 |
