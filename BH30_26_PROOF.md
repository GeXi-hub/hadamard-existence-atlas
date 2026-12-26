# BH-047. An explicit BH(30,26)

Xi Ge · 26 December 2026. Original proof/data CC BY 4.0; verifier MIT.

**Theorem.** There is a 30 × 30 Butson Hadamard matrix whose entries are 26th roots of unity. This settles the p=13 instance of the conjecture of Czifra, Matolcsi and Szöllősi, [Conjecture 1](https://arxiv.org/html/2511.11230#S1), not the whole conjecture. This is an ordinary BH result, not a circulant CBH assertion. The following exact witness establishes existence; worldwide priority is not asserted.

Let ω = exp(2πi/13), and index by the cyclic field F_13. Let f,g be even functions, vanish at zero, and take the following values at 1,…,6:

| x | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| f(x) | 3 | 5 | 9 | 1 | 6 | 2 |
| g(x) | 6 | 12 | 5 | 2 | 4 | 10 |

Put v=(ω^j)_j (row vector), U=[v; conjugate(v)], P=[[0,1],[1,0]], Q=U*U/13, the orthogonal projection onto the two Fourier modes ±1, and S_ij=ω^{f(j-i)}, T_ij=2[i=j]-ω^{g(j-i)}. Thus S,T are symmetric circulant (normal, commuting with one another and their adjoints), while UU*=13I_2 and U^T conjugate(U)=13Q. The four maps f(x)±x and g(x)±x are permutations of F_13, as can be checked directly from the table. Therefore S and S* vanish on Q, and T and T* equal 2I on Q.

For nonzero t let D_w(t,z) count x with w(x+t)-w(x)=z. Direct subtraction gives the following entries of D_f+D_g (z=0,1,…,6; negatives are equal, as are opposite t's by evenness).

| t | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| 1 | 2 | 0 | 2 | 2 | 2 | 2 | 4 |
| 2 | 2 | 4 | 0 | 2 | 2 | 2 | 2 |
| 3 | 2 | 2 | 2 | 0 | 2 | 4 | 2 |
| 4 | 2 | 2 | 4 | 2 | 0 | 2 | 2 |
| 5 | 2 | 2 | 2 | 2 | 4 | 0 | 2 |
| 6 | 2 | 2 | 2 | 4 | 2 | 2 | 0 |

Equivalently D_f(t,z)+D_g(t,z)=2+2[z=g(t)]+2[z=-g(t)]-2[z=t]-2[z=-t].
Summing against ω^z gives 2(ω^{g(t)}+ω^{-g(t)})-2(ω^t+ω^{-t}) at nonzero t. Since T=2I-(ω^{g(j-i)})_{ij}, its diagonal correction cancels the g contributions, giving (SS*+TT*)_{ij}=-2(ω^{j-i}+ω^{i-j}) for i≠j. At i=j the sum is 26. Hence SS*+TT*=30I_13−26Q.

Define symmetric 15×15 block matrices

    A = [ I_2+P    U  ]     B = [ I_2−P   −U  ]
        [ U^T      S  ]         [ −U^T     T  ].

All their entries are 26th roots of unity, including T's diagonal. The top-right block of AB is −(I+P)U+UT=(I−P)U; that of BA is (I−P)U−US=(I−P)U. Their top-left blocks agree because (I+P)(I−P)=0; lower-right blocks agree by ST=TS, and symmetry gives agreement on the remaining block. Thus AB=BA.

In AA*+BB*, the top-left block equals (I+P)^2+(I−P)^2+2UU*=30I_2. The lower-right block equals 2 U^T conjugate(U)+SS*+TT*=30I_13. The top-right block equals 2P conjugate(U)+US*−UT*=0, since P conjugate(U)=U, US*=0 and UT*=2U. By symmetry of A and B, A*A+B*B=30I_15 also.

Therefore

    H = [ A    B  ]
        [ B*  −A* ]

satisfies HH*=30I_30: the diagonal blocks follow from the two Gram identities, and the off-diagonal block is AB−BA=0. Dephase by multiplying rows and columns by phase factors, preserving orthogonality. The accompanying CSV and BH1 contain this complete dephased exponent matrix. The verifier reconstructs the formula and checks each of the 435 distinct row pairs and 435 distinct column pairs over Z[x]/(Φ_26(x)), where Φ_26(x)=x^12−x^11+…−x+1. Every norm squared is 30. No numerical tolerance is used.

[Standalone data, page and verification program](https://gexi-hub.github.io/hadamard-existence-atlas/bh30-26.html).

**Coverage.** Checked the conjecture in the cited paper and searched indexed arXiv, GitHub and Zenodo results for this exact pair on 26 Dec 2026; no earlier direct witness was located in this bounded check. No global first-discovery claim, classification of all BH(30,26) matrices, or assertion about CBH(30,26) is made. The 27,040-class scoped classification is a separate result pending further review.

