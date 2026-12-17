# Collineations of order 7 of a projective plane of order 20

Π is a projective plane of order 20 and G = Aut Π. We use the results of [`sylow.md`](sylow.md) (Theorem S and its lemmas). All proofs are by hand, except that the list of simple groups in §4 depends on the classification of finite simple groups (CFSG).

## Main theorem

**Theorem 7.** Suppose Π has a collineation τ of order 7, with fixed antiflag (P, L) (Lemma 2 of [`sylow.md`](sylow.md)). Then one of the following holds.

- **(I)** ⟨τ⟩ is normal in G. G fixes P and L, and |G| divides 126 = 2 · 3² · 7. Moreover C_G(τ) is Z₇ or Z₂₁, G/C_G(τ) embeds in Z₆, and the Sylow 3-subgroup of G is elementary abelian.
- **(II)** G ≅ PSL(2, 7) (order 168) or G ≅ A₇ (order 2520).

In particular |Aut Π| ≤ 2520. If moreover N_G(⟨τ⟩) = C_G(τ), then Aut Π ≅ Z₇ or Z₂₁.

**Dependence.**
- **One step uses Kramer 1985** (no homology of order 19; computer proof, known to us only from its zbMATH review): that no element of order 19 commutes with τ (Step 1, used in Step 2 for p = 19). Without it, a homology of order 19 with centre P and axis L commuting with τ is not excluded.
- The list of simple groups in §4 depends on **CFSG**.
- Otherwise only [`sylow.md`](sylow.md) is used: Theorem S.1 (primes and Sylow bounds), Lemma 13 and Theorem 14 Step 1, Proposition 11.

**Confidence: 92%** (our own estimate after an independent re-derivation; not peer reviewed).

## 1. The centraliser of τ

**Step 1.** C_G(τ) is Z₇ or Z₂₁ (using Kramer 1985 for order 19).

*Proof.*
- Every element of C_G(τ) fixes P and L (the only fixed point and fixed line of τ).
- C_G(τ) has no element of order 2 or 5 (Proposition 11 of [`sylow.md`](sylow.md)).
- An element of order 19 in C_G(τ) is a homology with centre P and axis L (Proposition 11). **Kramer 1985 excludes it.**
- No other prime divides |G| (Theorem S.1).
- **Order 3.** Let ρ ∈ C_G(τ) have order 3. If ρ is of Fano type, then P ∈ F = Fix(ρ), and τ acts on F as an element of PGL(3, 2) fixing P. An element of order 7 of PGL(3, 2) fixes no point of F, so τ acts trivially on F and fixes 7 points. But f(τ) = 1. So **ρ is of antiflag type, with antiflag (P, L).**
- **Sylow 3.** Let A be a Sylow 3-subgroup of C_G(τ). Every non-trivial element of A has a power of order 3 in C_G(τ), which fixes no point of L. So A is semiregular on the 21 points of L, and |A| ≤ 3.
- The Sylow 7-subgroup has order 7 (Theorem S.1). So |C_G(τ)| ∈ {7, 21}. τ is central in C_G(τ) and C_G(τ)/⟨τ⟩ is cyclic, so C_G(τ) is abelian: Z₇ or Z₂₁. ∎

## 2. The largest normal subgroup of order prime to 7

**Step 2.** Let O be the largest normal subgroup of G of order prime to 7. Then O = 1, or O = ⟨σ⟩ ≅ Z₃ with σ of antiflag type (P, L) commuting with τ.

*Proof.*
- For each prime p, the number of Sylow p-subgroups of O divides |O|, so it is prime to 7. Hence τ normalises a Sylow p-subgroup S_p of O.
- ⟨τ⟩ acts on S_p ∖ C_{S_p}(τ) with orbits of length 7, so **|S_p| ≡ |C_{S_p}(τ)| (mod 7)**. Also C_{S_p}(τ) ≤ C_G(τ), which is Z₇ or Z₂₁ (Step 1).
- **p = 2.** C_{S_2}(τ) = 1, so |S_2| ≡ 1 (mod 7). As |S_2| ≤ 16 (Theorem 14), |S_2| ∈ {1, 8}.
  - If |S_2| = 8, its 7 non-identity elements form one ⟨τ⟩-orbit, so they all have the same order. So S_2 ≅ Z₂³ has 7 involutions.
  - But **a 2-subgroup of G has at most 5 involutions**: by Theorem 14 Step 1 every involution lies in K or K′, by Lemma 13 |K|, |K′| ≤ 4, and both contain z. So there are at most 3 + 3 − 1 = 5. Contradiction. So S_2 = 1.
- **p = 5.** C_{S_5}(τ) = 1, and 5 ≡ 5, 25 ≡ 4 (mod 7). As |S_5| ≤ 25 (Theorem 15), S_5 = 1.
- **p = 19.** C_{S_19}(τ) = 1 (Step 1, using Kramer), and 19 ≡ 5 (mod 7). As |S_19| ≤ 19, S_19 = 1.
- **p = 3.** |C_{S_3}(τ)| ≤ 3, and 3^b ≡ 1, 3, 2, 6 (mod 7) for b = 0, 1, 2, 3. As |S_3| ≤ 27, either S_3 = 1, or |S_3| = 3 and τ centralises S_3.
- No other prime divides |G|. So O = 1 or O = ⟨σ⟩ ≅ Z₃ commuting with τ, and σ has antiflag (P, L) by Step 1. ∎

## 3. The two cases

Put Ḡ = G/O. Then Ḡ has no non-trivial normal subgroup of order prime to 7 (its preimage would be one in G, larger than O). So every minimal normal subgroup N̄ of Ḡ has order divisible by 7. N̄ is characteristically simple, so:
- N̄ is elementary abelian, hence of order 7 (the Sylow 7-subgroup has order 7); or
- N̄ ≅ T^k with T non-abelian simple; 7^k divides |G|, so k = 1, and 7 | |T|, |T| divides |G|.

**Case N̄ ≅ Z₇: (I).**
- Its preimage M is normal in G and contains a Sylow 7-subgroup; replacing τ by a conjugate, M = O⟨τ⟩.
- O is 1 or centralised by τ (Step 2), so M = O × ⟨τ⟩ is abelian. ⟨τ⟩ is its Sylow 7-subgroup, characteristic in M ⊴ G. So **⟨τ⟩ ⊴ G**.
- G permutes Fix(τ), so it fixes P and L.
- G/C_G(τ) embeds in Aut(Z₇) ≅ Z₆, and |C_G(τ)| divides 21 (Step 1). So |G| divides 126.
- **Sylow 3 is elementary abelian.** Let g be a 3-element of G. Its image in Z₆ has order ≤ 3, so g³ ∈ C_G(τ). If g had order 9, then g³ would have antiflag (P, L) (Step 1). Every non-trivial subgroup of ⟨g⟩ contains ⟨g³⟩, which fixes no point of L, so ⟨g⟩ would be semiregular on the 21 points of L. But 9 ∤ 21. So the Sylow 3-subgroup (order ≤ 9) has exponent 3.
- If N_G(⟨τ⟩) = C_G(τ), then G = C_G(τ), which is Z₇ or Z₂₁.

**Case N̄ ≅ T non-abelian simple: (II).**
- **Ḡ embeds in Aut T.** C_Ḡ(T) is normal in Ḡ and meets T trivially (Z(T) = 1). 7 divides |T| and 7² ∤ |G|, so 7 ∤ |C_Ḡ(T)|. So C_Ḡ(T) contains no minimal normal subgroup of Ḡ, hence C_Ḡ(T) = 1.
- By §4, T ∈ {PSL(2, 7), PSL(2, 8), A₇}.
- O has odd order, so G and Ḡ have isomorphic Sylow 2-subgroups, with at most 5 involutions (Step 2).
  - PSL(2, 8) and PΓL(2, 8): Sylow 2-subgroup Z₂³, 7 involutions. Excluded.
  - PGL(2, 7) = Aut PSL(2, 7): Sylow 2-subgroup D₁₆, 9 involutions. Excluded.
  - S₇ = Aut A₇: Sylow 2-subgroup D₈ × Z₂, 11 involutions. Excluded.
  - So Ḡ = T ∈ {PSL(2, 7), A₇} (Sylow 2-subgroup D₈, 5 involutions).
- **O = 1.** Suppose O = ⟨σ⟩ ≅ Z₃.
  - C_G(σ) has index ≤ 2 in G (Aut Z₃ ≅ Z₂), contains O, and its image is normal of index ≤ 2 in the simple group T, hence all of T. So C_G(σ) = G: σ is central.
  - |T| is even, so G has an involution ι, an elation. σ commutes with ι, so it fixes the centre and the axis of ι. The only fixed point of σ is P and its only fixed line is L, so the centre is P and the axis is L. But the centre lies on the axis, and P ∉ L. Contradiction.
- So G = T ≅ PSL(2, 7) or A₇. ∎

*Remark on (II).* We have not excluded (II). Its picture is that of PSL(3, 2) = PSL(2, 7) acting on a Fano subplane, with τ a Singer cycle of it, as inside PG(2, 8). Counting arguments give no contradiction.

## 4. Simple groups whose order divides |G|

By Theorem S.1, |T| divides 2⁴ · 3³ · 5² · 7 · 19 = 1,436,400.

**Lemma 16 (uses CFSG).** The non-abelian simple groups whose order divides 2⁴ · 3³ · 5² · 7 · 19 are A₅ (60), PSL(2, 7) ≅ PSL(3, 2) (168), A₆ (360), PSL(2, 8) (504), A₇ (2520), PSL(2, 19) (3420). Those of order divisible by 7 are PSL(2, 7), PSL(2, 8), A₇.

*How the list is made.* By CFSG, T is alternating, of Lie type, or sporadic.

| family | order | survivors |
|---|---|---|
| A_m (m ≥ 5) | m!/2 | m = 5, 6, 7. For m ≥ 8, 2⁶ divides m!/2. |
| PSL(2, q) | q(q² − 1)/gcd(2, q − 1) | q must be a power of 2, 3, 5, 7 or 19 with q ≤ 2⁴, 3³, 5², 7, 19. Checking q = 4, 5, 7, 8, 9, 16, 19, 25, 27: only q = 4, 5 (≅ A₅), 7, 8, 9 (≅ A₆), 19 survive. (16: 17 divides; 25: 13; 27: 13.) |
| other Lie type in characteristic p, over F_q | divisible by q^N, N = number of positive roots, N ≥ 3 except Sz(q) (N = 2, q = 2^{2e+1} ≥ 8) | Sz(q): 2⁶ divides. Otherwise q^N ≤ the p-part forces q^N ∈ {2³, 2⁴, 3³}: PSL(3, 2) ≅ PSL(2, 7); PSU(3, 2), PSp(4, 2) ≅ S₆ are not simple (PSp(4, 2)′ ≅ A₆); PSL(3, 3) (5616 = 2⁴ · 3³ · 13) and PSU(3, 3) (6048 = 2⁵ · 3³ · 7) fail. |
| sporadic, and the Tits group ²F₄(2)′ | — | every one has order divisible by 11 or by 2⁷. None. |

We also generated the list by computer from the standard order formulas of all families (not in this repository); it agrees.

*What the list depends on.* Theorem S.1 in full: the bounds 2⁴ and 5² remove PSU(3, 3), A₈, PSL(3, 4) (2-part) and PSU(3, 5) (5³); the absence of 11, 13, 17 and primes ≥ 23 removes PSL(2, 13), PSL(2, 27), PSL(2, 16), J₁ and others.

## References

- E. Kramer, On projective planes of order 20, Rad. Mat. 1 (1985) 173–177 (zbMATH 0588.51007).
- Finite simple groups: the classification (CFSG) and the standard order formulas; for automorphism groups and Sylow 2-subgroups of PSL(2, 7), PSL(2, 8), A₇, see the ATLAS of Finite Groups (Conway et al., 1985).
