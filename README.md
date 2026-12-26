# Collineations of order 19 of a projective plane of order 20

Let Π be a projective plane of order 20 (whether one exists is open). This repository is about collineations of Π of order 19.

**Main theorem.** If a projective plane Π of order 20 has a collineation of order 19, then **Aut Π ≅ Z₁₉**.

**What was known.** The homology case does not occur: Kramer 1985 (by computer; known to us from the zbMATH review) shows that a plane of order 20 has no homology of order 19. Given that result, only the triangle case remains, and that is the part of the theorem we did not find in the literature we searched. The homology case below is independent of Kramer's result and weaker than it.

A collineation of order 19 is a homology or fixes exactly a triangle (Lemma 2 of [`notes/order19_normalizer.md`](notes/order19_normalizer.md)). The two cases are proved separately:

- **Triangle type (Theorem 8 of [`notes/order19_normalizer.md`](notes/order19_normalizer.md)).** By hand: the centraliser of σ is ⟨σ⟩, the Sylow 19-subgroups have order 19, and if the normaliser of ⟨σ⟩ is ⟨σ⟩ then Aut Π = ⟨σ⟩ (Theorem 6). Otherwise Aut Π contains one of four groups normalising ⟨σ⟩: D19 (dihedral of order 38) or Z₁₉ ⋊ Z₃ of type B, A1 or A7. None of them occurs:
  - **D19** ([`notes/d19.md`](notes/d19.md)): Theorem D by hand (for every even n ≥ 6, an inverting involution forces a Hadamard design and n ≡ 0 mod 4), then a computer search for n = 20 (two independent pairs of programs and a certificate).
  - **B, A1, A7** ([`notes/order3.md`](notes/order3.md), Theorem T3): computer searches, each type by two separately written programs.
- **Homology (Theorem H of [`notes/homology19_group.md`](notes/homology19_group.md)).** By hand: ⟨ψ⟩ is normal (Theorem 19h of [`notes/homology19.md`](notes/homology19.md)); Π has a polarity inverting ψ, so Aut Π = ⟨ψ⟩ ⋊ K with K the centraliser of the polarity (Theorem H1); then |Aut Π| divides 342 (Lemmas H2–H4, Theorem H5). Two computer searches remove the elements of order 3 and the involutions commuting with ψ, so K = 1.

Kramer 1985 (no homology of order 19, by computer, which we know only from its zbMATH review) is not used.

**What the theorem rests on.**

| piece | method | external results |
|---|---|---|
| Proposition 4, Theorem 6 (triangle type, by hand) | by hand | Ghinelli–Jungnickel 2003, Theorem 5.7(c) (read) |
| D19 | Theorem D by hand + computer | — |
| B, A1, A7 | computer (two programs each; the second program for A1 and both programs for A7 use a list of orbit matrices from a separate enumeration, not included; a third run for A7 that does not use it also finds no solution) | — |
| Theorem 19h (homology is normal) | by hand | CFSG (through Lemma 16 of `order7.md` in the other repository), Ghinelli–Jungnickel 2003 (through Proposition 12 of `sylow.md`) |
| Proposition H7 (no element of order 7 commutes with a homology of order 19) | computer, two programs | — |
| Theorem H1, Lemmas H2–H4 | by hand | Baer 1946 (absolute points of a polarity) for H3 |
| Theorem H5 | by hand | Theorem 19h, H7, Theorem 9 of `sylow.md` (shape of a Sylow 3-subgroup of order 27) |
| Computations 6 and 7 (no element of order 3; no involution commuting with ψ) | computer, two implementations | — |

The triangle case does not use CFSG; the homology case does (through Theorem 19h). Theorem H1 (a polarity inverting ψ) may be in Ionin 2007 (cf. [`notes/homology19_group.md`](notes/homology19_group.md)); we could not read that paper.

**The 3-net is not the Cayley net of Z₁₉** ([`notes/cayley_net.md`](notes/cayley_net.md)). **Theorem C.** If Π has a collineation σ of order 19 of triangle type, then the 3-net formed by the points off the triangle and the lines through its vertices is not isomorphic to the Cayley net of Z₁₉; equivalently, the function f (w − u = f(v − u) on the points off the triangle) is not additive. No assumption is made on the normaliser of ⟨σ⟩. (This is now implied by the main theorem for the planes with a collineation of order 19, but its proof is independent: a reduction by hand to four values k = 18, 8, 3, 4 of f(x) = kx and an exhaustive search for each; a second program has covered a 2.4% sample and three heavy subtrees for k = 18, its full run is in progress. k = 18 is the net of Theorem D(b), so this is another proof that D19 does not occur.)

| result | note | method | confidence |
|---|---|---|---|
| Order 19, triangle type: centraliser, Sylow 19-subgroups, the four types B, A1, A7, D19 | [`order19_normalizer.md`](notes/order19_normalizer.md) | by hand | 95% |
| no inverting involution (D19) | [`d19.md`](notes/d19.md), [`code/d19/`](code/d19/) | Theorem D by hand + computer | 98% |
| no type B, A1, A7 (Theorem T3) | [`order3.md`](notes/order3.md), [`code/order3/`](code/order3/) | computer, two programs for each type | B 96%, A1 94%, A7 94% |
| **triangle type ⇒ Aut Π ≅ Z₁₉** (Theorem 8) | [`order19_normalizer.md`](notes/order19_normalizer.md) | the rows above | 92% |
| homology of order 19 is normal (Theorem 19h) | [`homology19.md`](notes/homology19.md) | by hand (CFSG) | 90% |
| H7: no homology of order 19 commutes with an element of order 7 | [`homology19.md`](notes/homology19.md), [`code/z133/`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/tree/main/code/z133/) | computer, two independent programs | 97% |
| polarity inverting ψ, Lemmas H2–H4, \|Aut Π\| divides 342 (Theorem H5) | [`homology19_group.md`](notes/homology19_group.md) | by hand | 95–97% (H5: 90%) |
| no element of order 3, no involution commuting with ψ (Computations 6, 7) | [`homology19_group.md`](notes/homology19_group.md), [`code/homology19/`](code/homology19/) | computer, two implementations | 96% |
| **homology ⇒ Aut Π ≅ Z₁₉** (Theorem H) | [`homology19_group.md`](notes/homology19_group.md) | the rows above | 88% |
| Theorem C: the 3-net of σ is not the Cayley net of Z₁₉ | [`cayley_net.md`](notes/cayley_net.md), [`code/cayley_net/`](code/cayley_net/) | reduction by hand + computer (one exhaustive program; second program: controls and a 2.4% sample, full run in progress) | 96% |

The results on the whole group Aut Π (Aut Π is solvable, |Aut Π| ≤ 100 or Aut Π ≅ Z₁₉, the Sylow structure, the order-7 case, no subgroup of order 400, and so on) are in [projective-plane-order-20-solvable-collineation-group](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group). The notes here link to them where they are used.

> **Status.** **Not peer reviewed.** The proofs by hand were re-derived independently. The searches were each done by two separately written programs with controls; in the homology case the two implementations follow the same search order (see [`notes/homology19_group.md`](notes/homology19_group.md) §9). The published theorems we use are Ghinelli–Jungnickel 2003 (Theorem 5.7(c)) and Baer 1946, which we have read, and CFSG (homology case only). Kramer 1985 is not used. The confidences above are our own estimates.
> Most derivations and all programs were made by AI (Claude, Anthropic) under the author's direction.

## Terms

- A **projective plane of order n** has n² + n + 1 points and as many lines. Every line has n + 1 points and every point is on n + 1 lines. Two points span one line, and two lines meet in one point. For n = 20 there are 421 points; whether such a plane exists is open.
- A **collineation** is a permutation of the points that maps lines to lines. Aut Π is the group of all of them.
- An **elation** (or **homology**) is a collineation that fixes every point of a line (the axis) and every line through a point (the centre), with the centre on the axis (or off the axis).

## Known results on order 19

| case | status |
|---|---|
| 19, homology | excluded by Kramer 1985 (computer; known to us from the zbMATH review). Here, without Kramer: Aut Π ≅ Z₁₉ ([`homology19_group.md`](notes/homology19_group.md)) |
| 19, triangle type | Aut Π ≅ Z₁₉ (this repository; D19, B, A1, A7 removed) |

Groups of order 19², 19²·2, 19²·6 and 19²·18 are known not to occur (Kramer 1983, 1985).

## Contents

- [`notes/order19_normalizer.md`](notes/order19_normalizer.md): the proofs for the triangle type (Lemmas 1–3, Propositions 4–5, Theorem 6, Corollary 7), Theorem 8 and the status of the four types.
- [`notes/d19.md`](notes/d19.md): Theorem D with proof, the reduction of D19 to a finite problem, and the computer result with controls.
- [`notes/order3.md`](notes/order3.md): Theorem T3 (types B, A1, A7 do not occur): the coordinates, the normal forms of the element of order 3, the searches, controls and what is not checked.
- [`notes/cayley_net.md`](notes/cayley_net.md): Theorem C (the 3-net is not the Cayley net of Z₁₉).
- [`notes/homology19.md`](notes/homology19.md): Theorem 19h (a homology of order 19 is normal) and Proposition H7 (the Z₁₉ × Z₇ search; its programs are in [`code/z133/`](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/tree/main/code/z133/) of the other repository).
- [`notes/homology19_group.md`](notes/homology19_group.md): Theorem H (a homology of order 19 forces Aut Π ≅ Z₁₉): the symmetric normal form and the polarity (Theorem H1), Lemmas H2–H4, Theorem H5, Computations 6 and 7.
- [`code/d19/`](code/d19/): the D19 programs, the certificate, and how to run them.
- [`code/order3/`](code/order3/): the programs and logs for types B, A1, A7.
- [`code/homology19/`](code/homology19/): the programs and logs for Computations 6 and 7, and the second implementation.
- [`code/cayley_net/`](code/cayley_net/): the Theorem C programs, logs, controls, and how to run them.

## References

- D. Ghinelli, D. Jungnickel, On finite projective planes in Lenz–Barlotti class at least I.3, Adv. Geom. (2003), Special Issue, S28–S48.
- E. Kramer, On projective planes of order 20, Rad. Mat. 1 (1985) 173–177 (zbMATH 0588.51007; known to us from the review).
- E. Kramer, On projective planes of order 20, Mat. Vesnik 37 (1985) 385–388 (zbMATH 0587.51007; read; no group of order 19²·18).
- E. Kramer, A new result about projective planes of order 20, Rad Jugoslav. Akad. Znan. Umjet. 413, Mat. Znan. 4 (1985) 31–37 (zbMATH 0591.51005; no group of order 19²·2).
- E. Kramer, doctoral dissertation, Priština 1983 (not obtained; by the previous paper it excludes groups of order 19²·18 and 19²·6).
- V. Cigić, Neke mogućnosti operiranja kolineacije prim reda p na projektivnim ravninama reda p+2 i p+3 (German summary: Einige Möglichkeiten einer Kollineation der Primzahlordnung p auf projektiven Ebenen der Ordnung p+2 und p+3), Rad. ANUBiH 78, Odjeljenje Prir. Mat. Nauka 24 (1985) 45–51 (zbMATH 0576.51006; read).
- R. Baer, Projectivities with fixed points on every line of the plane, Bull. Amer. Math. Soc. 52 (1946) 273–286.
- R. Baer, Polarities in finite projective planes, Bull. Amer. Math. Soc. 52 (1946) 77–93.
- Y. J. Ionin, Generalized conference matrices and projective planes, European J. Combin. 28 (2007) 1943–1954 (cf.; not read, see [`notes/homology19_group.md`](notes/homology19_group.md)).
- D. Jungnickel, On automorphism groups of divisible designs, Canad. J. Math. 34 (1982) 257–297.
- D. M. Gordon, The prime power conjecture is true for n < 2,000,000, Electron. J. Combin. 1 (1994) #R6.
- P. Dembowski, F. Piper, Quasiregular collineation groups of finite projective planes, Math. Z. 99 (1967) 53–75.
- D. Best, T. Marbach, R. J. Stones, I. M. Wanless, Covers and partial transversals of Latin squares, Des. Codes Cryptogr. 87 (2019) 1109–1136; arXiv:1712.02460 (Lemma 1; read; see Lemma F of [`notes/cayley_net.md`](notes/cayley_net.md)).
- W. M. Kantor, Projective planes of type I-4, Geom. Dedicata 3 (1974) 335–346 ((2.3), (4.12); read).
- D. R. Hughes, Planar division neo-rings, Trans. Amer. Math. Soc. 80 (1955) 502–527 (not read; cited from Kantor 1974).

## License

Text: CC BY 4.0. Code: MIT. See [`LICENSE`](LICENSE) and [`code/LICENSE`](code/LICENSE).
