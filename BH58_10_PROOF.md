# BH-012 — An explicit Butson Hadamard matrix of order 58 and phase 10

Xi Ge · [ORCID 0009-0009-3316-5622](https://orcid.org/0009-0009-3316-5622)

First recorded in the [24 December 2026 research increment](https://github.com/GeXi-hub/butson-hadamard-existence-survey/blob/main/RESEARCH_UPDATE_2026-12-24.md#bh-012--a-58-order-ten-phase-construction). Full witness export and independent exact replay: 26 December 2026.

**Theorem.** There exists a matrix H of order 58 with entries in the group of tenth roots of unity and HH* = 58 I. This is an unrestricted BH(58,10) construction, not a circulant BH(58,10).

**Proof.** Put ζ = exp(2πi/10). Partition the nonzero elements of Z/29Z by the following symmetric residue sets.

| r | Positive representatives of S_r = ±{…} |
|---|---|
| 1 | 1, 3, 8, 11 |
| 3 | 2, 14 |
| 5 | 4, 10 |
| 7 | 5, 6 |
| 9 | 7, 9, 12, 13 |

Set a(0)=0 and a(x)=r for x in S_r. These disjoint symmetric sets exhaust all 28 nonzero residues. For 0≤i,j<29 let A(i,j)=ζ^{a(j−i)} and B(i,j)=ζ^{3a(j−i)}, with differences modulo 29.

For a nonzero lag t write W(t) for the number of x with both x and x+t nonzero and a(x)=a(x+t). Directly from the displayed sets, the within-class count is

W(t) = Σ_r |S_r ∩ (S_r−t)| = 5 + 2·1_{S_5}(t).

The complete half-table (the other half is W(29−t)=W(t)) is:

| t | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| W(t) | 5 | 5 | 5 | 7 | 5 | 5 | 5 | 5 | 5 | 7 | 5 | 5 | 5 | 5 |

This is a finite exact tally, obtainable by testing the listed residues and independently reproduced by the verifier.

Define C_l(t)=Σ_x ζ^{l(a(x+t)−a(x))}, for l=1,3. These sums are real because x↦−x−t changes the exponent sign by symmetry of a. Among the 27 positions where both x and x+t are nonzero, equal exponents contribute 2 to C_1+C_3, and unequal exponents contribute −1/2 to the real part: their difference is a nonzero even residue modulo 10, and cos(2πu/5)+cos(6πu/5)=−1/2 for u=1,2,3,4. The latter identity follows because the four nontrivial fifth roots are ζ^{±2u}, ζ^{±6u}.

The two remaining positions (x=0, x=−t) contribute 2cos(πa(t)/5)+2cos(3πa(t)/5), equal to 1 for a(t)=1,3,7,9 and −4 for a(t)=5. This follows from the tenth-root cosine identity or direct substitution. Thus

- If a(t)≠5: 2·5 − (27−5)/2 + 1 = 0.
- If a(t)=5: 2·7 − (27−7)/2 − 4 = 0.

At lag zero C_1(0)+C_3(0)=58. Hence AA*+BB*=58 I_29.

Both A and B are circulant, so A,B and their adjoints commute. Let

    H = [ A     B  ]
        [ −B*   A* ].

The diagonal blocks of HH* are AA*+BB* and B*B+A*A, both 58 I_29. The upper-right block is −AB+BA=0, and the lower-left is its adjoint. Every entry is a tenth root of unity, including −1=ζ^5. Therefore HH*=58 I_58.

The displayed/downloaded exponent matrix D is the dephasing of H: if h_ij encodes H_ij=ζ^{h_ij}, put d_ij ≡ h_ij−h_i0−h_0j+h_00 mod 10. This multiplies rows and columns by unit roots and preserves orthogonality; its first row and first column are zero exponents. Thus the downloadable matrix is also a BH(58,10). ∎

**Verification.** For each pair of rows or columns, form the integer polynomial Σ_j X^{(d_ij−d_kj) mod 10}. The verifier divides by Φ_10(X)=X^4−X^3+X^2−X+1; the remainder must be zero. This is exact, with no numerical tolerance. All 1,653 distinct row pairs, 1,653 distinct column pairs and 116 row/column norms pass for the original, dephased and decoded files. All 28 lag counts also pass.

**Scope and provenance.** The two-circulant block method is established in the literature; see [Czifra, Matolcsi and Szőllősi, §4](https://arxiv.org/html/2511.11230#S4), which gives BH(34,10). This explicit residue partition provides the stated BH(58,10) witness. The whole matrix is not asserted circulant; the [square-free obstruction in acprk's Theorem S′](https://github.com/acprk/butson-hadamard-prime-once) excludes CBH(58,10). No exhaustive worldwide priority claim is made. The existing v0.1.3 DOI identifies an earlier frozen archive, not this witness.

Original proof and data: CC BY 4.0. Verification code: MIT. ChatGPT assisted with organizing research records, developing and checking mathematical arguments, developing and running verification programs, literature searches, and archive preparation.
