# Collineations of order 19 of a projective plane of order 20: the normaliser

Π is a projective plane of order 20 (v = 421 points, 421 is prime), G = Aut Π. All proofs here are by hand.
Results used without proof:

- **[K]** Kramer (1985), Rad. Mat. 1, 173–177: Π has no homology of order 19. This was proved by computer. We have read only the zbMATH review.
- **[C]** Cigić (1985), Rad (Sarajevo) 78, 45–51: Π has no collineation of order 17. We have read only the zbMATH review (Zbl 0576.51006).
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

**Lemma 2.** Every collineation σ of order 19 is either a homology (f = 22) or of *triangle type*: it fixes exactly 3 non-collinear points V₀, V₁, V₂ and exactly the 3 lines through two of them. By [K], every collineation of order 19 is of triangle type.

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

Let σ be of order 19 (of triangle type by Lemma 2).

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
   - Then τσ^{−j} fixes an edge pointwise, so it is a perspectivity of order 1 or 19.
   - Elations have order dividing 20, and homologies of order 19 are excluded by [K]. So τ ∈ ⟨σ⟩.
   - Hence C_G(σ) contains no Z₁₉ × Z₁₉.
8. **No Z₃₆₁.** If τ has order 361 and τ¹⁹ = σ, then τ fixes the vertices and acts on an edge's 19 points as some σ^j. Then τ¹⁹ = σ acts trivially there. Contradiction.
9. So C_G(σ) = ⟨σ⟩. A Sylow 19-subgroup P containing σ has σ in its centre, so P ≤ C_G(σ) and P = ⟨σ⟩. ∎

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
3. **A σ-invariant Sylow subgroup.** Let r be a prime divisor of |K|; by Lemma 1, r ∈ {2, 3, 5, 7}. The number of Sylow r-subgroups of K divides |K|, so it is prime to 19. Hence ⟨σ⟩ fixes one of them, R.
4. **The key congruence.** E = Ω₁(Z(R)) is a non-trivial elementary abelian r-group, and σ acts on it fixed-point-freely. Hence |E| ≡ 1 (mod 19).
   Since the order of r modulo 19 is 18, 18, 9, 3 for r = 2, 3, 5, 7, this gives |E| ≥ 2¹⁸, 3¹⁸, 5⁹, 7³ respectively.
5. **Upper bounds on |E|.**
   - **r = 2.** Every non-identity element of E is an elation, with exactly 21 fixed points. By Burnside's lemma, E has 21 + 400/|E| orbits on points. So |E| divides 16.
   - **r = 7.** Every non-identity element of E fixes exactly one point (Lemma 3). The number of orbits is 1 + 420/|E|, so |E| ≤ 7.
   - **r = 3.** E fixes a point Q, since 421 ≡ 1 (mod 3). An element acting trivially on the 21 lines through Q is a perspectivity with centre Q, whose order divides 19 or 20, so it is not of order 3. Hence E embeds in a Sylow 3-subgroup of Sym(21), which has order 3⁹. So |E| ≤ 3⁹.
   - **r = 5.** E fixes a point Q. The kernel of the action on the 21 lines through Q consists of elations with centre Q. A non-trivial such elation fixes only the lines through Q, so the kernel acts semiregularly on the 400 lines not through Q, and its 5-part is at most 25. The image lies in a Sylow 5-subgroup of Sym(21), of order 5⁴. So |E| ≤ 5⁶.
6. **Conclusion.** In every case the upper bound in step 5 contradicts the lower bound in step 4. Hence K = 1. ∎

**Corollary 7.** Let Π be a projective plane of order 20 that has a collineation of order 19. Then Aut Π ≅ Z₁₉, unless Aut Π contains a subgroup of type D19, B, A1 or A7 of Proposition 5.

## 6. Status of the four remaining types (2026-12-18)

After D19, the open types are B and A1.


| type | group | status |
|---|---|---|
| A7 | Z₁₉ ⋊ Z₃ | no plane: two independent computer searches agree (code will be added here) |
| B | Z₁₉ ⋊ Z₃ | search running; the subcase "f additive" gives no plane |
| A1 | Z₁₉ ⋊ Z₃ | search running (500 orbit matrices × 2) |
| D19 | dihedral of order 38 | **does not occur**: Theorem D (by hand, all even n ≥ 6) and a computer search, two independent pairs of programs plus a certificate; see [`d19.md`](d19.md) and [`../code/d19/`](../code/d19/) |
