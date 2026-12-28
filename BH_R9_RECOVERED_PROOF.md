# Recovered ordinary BH/GH parameter records
Xi Ge · 28 December 2026

This incremental register compares the 4,699 distinct ordinary-BH parameter rows of the R9 research inventory with the live 7,440-record Hadamard atlas. It recovers 341 previously unindexed parameter pairs (337 negative, four positive) and corrects four entries previously labelled not reviewed (one negative, three positive). The 345 updates are **not** 345 independent new theorems. Of the 338 negative entries, 180 are historical verified research deductions whose specific priority is pending, and 158 have a located external statement or established-method deduction. The four positive GH witnesses are recovered historical constructions; three other positive entries follow directly from earlier literature. No cyclic result is used as a nonexistence theorem for unrestricted BH.

The exact rows, method, attribution category and earlier atlas state are in [BH_R9_RECOVERED_POINTS.csv](BH_R9_RECOVERED_POINTS.csv). [Independent arithmetic verifier](verify_BH_R9_recovered.py) · [replay log](BH_R9_RECOVERED_RECHECK.log). All finite tests passed.

## 1. Ordinary BH nonexistence

Write BH(n,h) for an n×n matrix H over h-th roots of unity with HH*=nI. For distinct odd primes p,q and n=p+sq, 1≤s<p, a zero sum of n roots of order pq splits into p- and q-cycles by [Lam–Leung (2000)](https://doi.org/10.1006/jabr.1999.8089). The counts are uniquely 1 and s, since ap+bq=p+sq implies a≡1 mod q, and a≥q+1 would require s≥p.

Project each entry to its q-phase. Row and column phase normalization is possible as n is prime to q: subtract each row exponent sum divided by n, then each column exponent sum divided by n; the second set of corrections sums to zero. In every row or column difference the p-cycle then has constant q-exponent zero (complete q-cycles sum to zero modulo q and p is invertible). Thus for the normalized q-phase projection A,
$$AA^*=A^*A=sqI+pJ,\qquad AJ=JA=\alpha J,\qquad |\alpha|^2=sq+pn.$$
The middle identity follows from associativity since p≠0. Because the only rational coefficient relation on all q-th roots is their sum, every row and column has identical nonnegative multiplicities (w₀,…,w_{q−1}), of sum n. Counting each q-exponent difference t by columns and by row pairs yields
$$\sum_i w_i^2=n^2-s(q-1)(n-1),\quad \sum_i w_iw_{i+t}=s(n-1)\quad(t\ne0).$$
No hypothesis p>q is needed for these identities, and the same normalization covers q=3 and p=1 mod 3 as well as p=2 mod 3.

**Norm obstructions.** Whenever l is a prime not dividing the conductor h and some power of l is −1 mod h, the primes above l in Q(ζ_h) are fixed by conjugation. Thus the l-adic valuation of a positive rational number ββ̄ must be even, since it is twice the integer valuation of β (unramified at l). The classical ordinary determinant condition comes from |det H|²=n^n for odd n. If n is even, the projected Gram matrix has eigenvalues sq (n−1 times) and sq+pn once; hence |det A/α|²=(sq)^{n−1}. Apply the same obstruction at conductor q. For all n one may apply it to |α|²=sq+pn at conductor q. The verifier factors the integers, locates the witnessing prime, and checks its power congruence. These are algebraic-number-theoretic necessary conditions, not numerical tests of candidate matrices; the ordinary determinant criterion is classical (Brock, 1988).

**Ternary multiplicities.** At q=3 the autocorrelation equations are equivalent to a+b+c=n, ab+ac+bc=s(n−1). Permuting colors reduces to a≥b≥c≥0. The exact enumeration tests every c from 0 to floor(n/3) and b from c to floor((n−c)/2), so absence of a solution excludes BH(n,3p). For p≡2 mod 3 this is also a direct substitution in [Bruzda–Czifra–Nagy–Szöllősi, Lemma 3.1 and (11)](https://arxiv.org/html/2611.24322v1); we separately label the p≡1 mod3 normalization argument. For their Theorem 3.3 the verifier checks the complete hypotheses: p≡2 mod3, sqrt(4p+5)≤2s−3≤2p−5, integer k=(n−1−sqrt((n−1)(n−4s+3)))/2, unique triple (n−k−1,k,1), nonsquare 4s−3. The paper derives a strongly regular graph with restricted eigenvalues (−1±sqrt(4s−3))/2 and trace contradiction. The explicit BH(50,87) nonexistence is their Remark 3.5; it is attributed to that source, not to the arithmetic checker. External-derived labels also credit cases independently excluded by the known ordinary determinant or ternary conditions even when another projection proof is used in our list.

## 2. BH(116,355) does not exist (correction to the earlier finite screen)

This is a standalone first-power proof, not an assertion that every prior candidate in BH-015 is resolved. Take p=71,q=5,s=9,n=116. The exact sorted-multiplicity enumeration from the equations above, including all possible orderings for the autocorrelations t=1,2, yields the unique sorted vector (5,5,5,5,96). Rotate the maximal color to 0.

For the normalized projection use real vectors E(y) indexed by y∈Z₅, with inner product 1 on equality and −1/4 otherwise (normalized vector of powers of the four nontrivial characters). Each row and column has common sum U, and u=〈E(0),U〉=(5·96−116)/4=91.

For each ordered pair of distinct rows group positions by the p-phase exponent difference. Each group has L=5d+e positions, where d counts 5-cycles and e∈{0,1} counts the possible one position from the single p-cycle. The sums over groups are Σd=9 and Σe=71. Let F be the sum of E(y) for the second row's entries at these positions. Define the analogous groups for column pairs. On expanding squared norms, Σ over row-pair groups of (||F||²−L) counts ordered pairs of distinct columns in one difference group. Interchange the two summations: fixing the ordered column pair, equality of the p-difference for both rows means they lie in one column-pair group, and the inner product sum over the second rows in that group is e (five-cycles have zero character sums, the p-cycle entries have normalized q-phase difference zero). Therefore the swapped sum is Σ over column-pair groups (L−1)e. Adding the transpose identity gives
$$\sum_{\mathrm{both\ directions}}(\|F\|^2-L-(L-1)e)=0.$$

Let a count zeros in the second-row group and f_y count the five colors. Then
$$4\|F\|^2=5\sum_y f_y^2-L^2,\qquad 4\langle E(0),F\rangle=5a-L.$$
For fixed L,a, distribute the other L−a positions among four colors as evenly as possible to minimize their square sum. The verifier enumerates every d=0,…,9, e=0,1 and 0≤a≤5d+e with L>0, proving exactly
$$4(\|F\|^2-L-(L-1)e-6\langle E(0),F\rangle+6e)+50d\ge0.$$
Sum over both directions and all ordered pairs. The first three terms cancel by the double count. The remaining terms give 24u≤24p+50s, hence u≤p+25s/12=89.75, contradicting u=91. No BH(116,355) exists. This resolves just that previously pending point (a proof for fixed h=355); the 54 other candidates left by the combined earlier q=5 screen are not labelled existent.

## 3. Four recovered index-64 GH constructions

For q=227,239,251,263 (all primes ≡3 mod4), the following explicit eight-by-eight row/column direction witnesses satisfy the layered Walsh–Weil criterion already proved in [the public thresholds proof, Lemmas four and walsh](https://github.com/GeXi-hub/butson-hadamard-existence-survey/blob/main/proofs/thresholds.tex). Put T(b,m)=[[-b,1],[m−b²,b]] over GF(q); then T²=mI. Let R₀=((1,0),(0,e₁),e₂(−1,1),e₃(−u,1)), Z₀=((1,y)ᵗ : y∈Y). Form R=(R₀,R₀T(b,m)) and Z=(Z₀,T(c,l)Z₀).

|q|u|e|b|m|c|l|Y|
|---:|---:|---|---:|---:|---:|---:|---|
|227|30|−,−,−|11|124|129|31|14,18,124,158|
|239|72|+,−,+|221|13|140|238|75,127,144,174|
|251|77|−,−,+|130|151|234|40|43,71,137,224|
|263|8|+,+,−|210|171|85|113|109,133,222,223|

The verifier checks m,l are nonsquares, each side has eight distinct directions, and every one of the 64 cross products is a nonzero square. The outer copies therefore have opposite quadratic-character multipliers. For q≡3 mod4 every set of four directions has a projective double transposition whose determinant is a square: the double transpositions and identity form the Klein four group and determinant square class is a homomorphism, so a nonidentity member lies in the kernel. Scaling to determinant one gives T²=−I and opposite signs within each paired direction, since −1 is nonsquare. Consequently the inner four directions split into two pairs as required by the layered criterion; on the second copy conjugate the first-copy involution, preserving determinant and ratios. Taking the h=1 real seed and L=R=2, the criterion yields GH(2^(2+2+2)q;EA(q)). In that criterion, normalized Walsh steps and finite-field Weil operators are unitary, their signs cancel by the stated direction characters, and the resulting exponent matrix is independent of the chosen nontrivial additive character, so checking all nontrivial characters proves balanced row differences. The construction and its analytic unitarity proof are given in the linked thresholds proof; the finite checks here meet its exact hypotheses. Taking any nontrivial additive character gives BH(64q,q).

Thus **BH(14528,227), BH(15296,239), BH(16064,251), BH(16832,263)** exist. The four historical explicit witnesses reduce the upper bound of the particular layered-model least admissible domain to 227; they do not reduce the threshold for all odd prime powers or rule out smaller domains generally. The general uniform threshold 271 is unchanged. Quantitative prior-art attribution remains scoped; no global priority claim is made.

## 4. Three literature-positive status corrections

[Schmidt–Wong–Xiang (2021), Corollary 3.2](https://www3.ntu.edu.sg/home/Bernhard/Publications/pub/BH_Constructions.pdf) gives BH(p²,h) for elementary abelian groups when p belongs to the semigroup generated by prime divisors of h, or p+2 belongs and h is even, or p+1=(q₁−1)(q₂−1) for distinct primes dividing h. Taking p=5,h=14 (p+2=7), p=7,h=10 (7=2+5), and p=7,h=15 (8=2·4), respectively, proves BH(25,14), BH(49,10), BH(49,15). These are earlier-literature deductions and are not original research claims.

The corresponding [parameter ledger](BH_R9_RECOVERED_POINTS.csv) assigns an external or historical-pending attribution for each point. The four recovered positive witnesses and four status corrections do not change any frozen DOI. The complete CBH families retain their separate scope; see Kline's [quaternary circulant results](https://hexagonmath.org/2612.07921v1), which cover some h=4 subcases, not the general arbitrary-phase family and not unrestricted BH.
