# A conductor reduction and phase exclusion for order 400 cyclic Butson matrices

This is a proof supplement to [the order-400 R5 proof](R5-order400.md) and [its prerequisites](CBH-prerequisites.md). The results concern **cyclic** Butson matrices, not arbitrary Butson matrices. Write h = 2^a m, a >= 0, m odd. Throughout the exclusion proof assume 5 does not divide m.

Let
```
S0 = {3,7,11,13,17,19,23,29,31,41,43,61,71,101,241,257},
N0 = 3^2 * 7 * 11 * product(S0),
b  = gcd(m,N0),
D  = {11,31,41,61,71,101} intersect prime divisors of b.
```
**G.** If CBH(400,h) exists, its adjacent Fourier product V, and its central Fourier product U when the support has five points, both belong to K_b = Q(zeta_(5b)).

**H.** No CBH(400,h) exists if any of the following hold:
1. b has at most two distinct prime divisors;
2. b <= 1271, or all its prime divisors lie in {3,11,31};
3. D is empty, or D is one of {61}, {71}, {101}.

In particular, for a >= 0, CBH(400,2^a 1023) does not exist; all 41 formerly open two-prime support families in the R5 table are excluded, for every positive exponent of both primes. For 4 | h, m having at most two distinct prime divisors or m < 1287, and every prime p >= 5, CBH(16p^2,h) exists if and only if p | h. For p >= 7 use the preceding R4 theorem; for p = 5 use H. The construction giving sufficiency is Do Duc–Schmidt, Corollary 2.5. These claims do not settle arbitrary phases of order 400.

## 1. Notation and product relations

Use the R5 Fourier reduction and its notation: xi=zeta_25, omega=xi^5, lambda=omega-1, beta squares odd roots and fixes 2-power roots, alpha=beta^4, M(v)=mean of |sigma(v)|^2 over embeddings. Write its real inner product as <u,v>. A product v belongs to lambda^(-1) O_m, is nonzero, satisfies alpha(v)=omega^(-3)v and M(v)<=16. In the five-point case min(M(V),M(U))<=256/25. With B=16-|y_0|^2 and s^2=mean(B^2), the sharper bounds are M(V)<=s^2/16 and M(U)<=4s-s^2/4.

The Fourier sequence y_t on C_5 satisfies sum_t y_(t+j) conjugate(y_t)=16 delta_(j,0). Write x_i=y_(2^i) (i mod 4). The successive adjacent products b_i=x_(i+1) conjugate(x_i), and central products b_i=x_i conjugate(y_0), are the beta-orbits of xi V and xi U respectively. Put c_i=conjugate(b_i), S_i=b_i+c_(i+2), R_i=b_(i+1)b_(i+2), P_i=b_(i+1)c_i+b_(i+3)c_(i+1)+b_(i+2)c_(i+3), H0=sum_i b_i c_i.
The necessary equations from R5 are
```
(2) b0 b2 = c1 c3, b1 b3 = c0 c2                      [adjacent]
(3) R_(i+2)R_(i+3) = b_i c_i S_(i+2) S_(i+3)         [four-point]
(4) S1 P0 = S0 P1, P_i^2 +16 P_i S_i + H0 S_i^2=0     [central].
```
For five-point adjacency put (x,y,z,w)=(b0,b1,b2,b3), uppercase their conjugates, g=y/X, G=Y/x, t=|x0|^2, J=t conjugate(y0)x0, I=conjugate(J). Then x1=x/conjugate(x0), x2=g x0, x3=W/conjugate(x0). From the autocorrelations of lags 1 and 2, multiplying by t and t^2, and the energy identity multiplying by t^3:
```
(5) J+GI=-WX-(x+Z)t,    gJ+I=-wx-(X+z)t,
    xJ+wI+(y+W)t^2+Gt^3=0,
    WJ+XI+(Y+w)t^2+gt^3=0,
    IJ+(xX+wW)t^2-16t^3+(1+gG)t^4=0.
```
The coefficient of t^3 in the first cubic is G, not g: its contribution is x0 conjugate(x2)=Gt before multiplication by t^2. The published corrected R5 uses precisely these equations. If reductions of the denominators and 1-gG are nonzero in a finite field, solve the first pair and test whether the remaining polynomials have a common root, even in an algebraic closure. A constant gcd rules out the candidate. The monomial checks of the correction are in audit6.py.

**Product fibers.** In the five-point case fixing U determines V, and fixing V leaves at most six possibilities for U, even allowing extensions of the same embedding. Indeed, in central notation S0=0 implies all S_i=0, hence b2=-c0,b3=-c1; P0=P1=0 would give 2b1c0=c1^2 and -2c0c1=b0^2, contradicting absolute values. Thus A=|y0|^2=-P0/S0 and xi V=b1 c0/A. Conversely for fixed V, the adjacent products are fixed. If 1-gG is nonzero then the first equations of (5) solve J,I as affine functions of t; the first cubic has nonzero leading coefficient G and at most three roots. If 1-gG=0 and w!=xG, the first linear equation and the first cubic solve J,I with nonzero cubic leading terms G^2/(w-xG), -G/(w-xG); in the energy equation their product gives a nonzero term of degree six. If w=xG, substitute x(J+GI) in the cubic; it has nonzero leading term Gt^3. Each of at most three t then gives at most two I from the energy equation after solving J=-GI-WX-(x+Z)t. Since xi U=J/t and t!=0, the stated bound follows.

In the residual ring O_m/(lambda), let W(t,u)=lambda z_t conjugate(z_u). R5 gives W=FG with degrees 4-nu,nu-1, top product coefficient -16nu when nu!=0; when nu=0, W=0. Here nu is fixed by simultaneous squaring and fifth powering of odd roots, and negated by inversion. With rho=squaring, tau=fifth powering, iota=inversion, W decomposes into W_j for j=0..3, with rho W_j=2^(j+1)W_j; W_j(t,u) is the coefficient of Z^j in F(Zt)G(Zu). In particular tau W3=W3 and iota W(t,u)=-W(u,t). On four points W=W3+W2 and iota W2=-W2. The map g(nu)-g(-nu) for W3(2,1) takes the distinct values 0,-1,2,-2,1 mod 5, so reducing V and W3 to a smaller conductor also reduces nu. These residual conditions concern products only, not necessarily entries of the original matrix.

## 2. Average-trace formula and deletion of five large primes

The R5 conductor theorem reduces the products to K_gcd(m,M*) where M*=N0*151*251*331*1321*61681; all five indicated primes have exponent one. To remove a prime q among them, use the nonzero power basis for zeta_q and write N=q-1, L=ord_q(16), d=N/L, T=omega^3 alpha on the coefficient field. An orbit representative A_i obeys T^L A_i=A_i. The average P=(1/L)sum_(j=0)^(L-1) T^j is an orthogonal projection on this space. Write f_i=P A_i, h_i=M(A_i-f_i). The identity
```
(q-1) M(sum A_j zeta_q^j)=sum_(i<j) M(A_i-A_j)
```
uses A_0=0 and follows immediately by averaging over nonzero powers of zeta_q. Applying it to the d orbits gives
```
(6.1) d M(v)=q sum h_i+sum M(f_i)+L sum_(i<j) M(f_i-f_j).
```
The last two sums equal q sum M(f_i-mean(f))+d M(mean(f)), in particular they are at least q M(f_i-f_j)/2 for any i,j. If all but k representatives equal a fixed B, let D_i=A_i-B, S=sum_i M(D_i), G0=sum_i P D_i, over the exceptions. Since sum_(j=1)^(q-1) zeta_q^j=-1,
```
(6.2) v=-B+sum_i sum_(j=0)^(L-1) T^j D_i zeta_q^(a_i 16^j),
(6.3) M(v)=(q/d)(S-M(G0)/d)+M(B+G0/d),
(6.4) S<=d^2 M(v)/(q(d-k)).
```
For (6.3) the nonconstant term has mean -G0/d and mean square qS/d-LM(G0)/d; then complete the square. (6.4) follows from M(G0)<=k S.

For q>128, no equal-coefficient class of size >N/2 gives at least N^2/4 unequal pairs and M(v)>=N/8>16, impossible. Otherwise the strict majority coefficient is fixed by T, and with s=kL exceptions the bound s(N-s)<=32N holds. The following entries give (q,L,d,k maximum,ord_q(2),order of 5 in the quotient of units by <2>):
```
151    15    10     3  15   5
251    25    10     1  50   1
331    15    22     2  30  11
1321   15    88     2  60  11
61681  10  6168     3  40 771
```
A stabilizer of a nonconstant product must preserve the exception set, and acts freely on nonzero indices. Its order divides gcd(N,kL). Thus the product has at least d/gcd(d,k) images under changing the q-coordinate.

For q other than 251, reduce coefficients of lambda v modulo lambda, eliminating the common coefficient (constant vector in the nonzero power basis). The residual support of the exceptions is in k multiplication-by-16 orbits. Averaging the four simultaneous square transforms gives W3 supported in at most k multiplication-by-2 orbits. Its support and its fifth-power transform together occupy fewer than N positions (2k ord_q(2)<N), so their difference cannot be a nonzero constant vector. Since the order of 5 on the quotient exceeds k and W3 is fixed by tau, its nonconstant residual support vanishes. This holds for both products; nu is independent of q as well.

**Small product bound.** For q=151,251,331,1321 and M(v)<=256/25, (6.4) and M(D_i)>=1/2 give k<=1, and k=0 for 251. In the other cases k=1 implies M(D)<4/5. In any other prime coordinate r>=7, subtract a most frequent coefficient in its r-root expansion including zero at index 0. Two or more exceptional positions cost at least (r-2)/(r-1)>=5/6: use the unequal-pair count and M(nonzero difference)>=1/2. Higher layers are orthogonal. Thus D=c eta, c in K_3, eta an odd root coprime to 5 (single higher-layer monomials absorbed into eta). alpha^15 D=D, and alpha fixes c; eta has alpha-period dividing 15. If period divides 3, PD=0. Otherwise for the 12 j in [0,14] not divisible by 5 the ratio alpha^j(eta)/eta has a prime divisor >=11 in its order; averaging that coordinate bounds the inner product by M(D)/10. Hence
```
M(PD)=<D,PD> <= (3+12/10)M(D)/15 = 7M(D)/25.
```
If M(D)>=3/4, (6.3) implies M(v)>=3q(1-7/(25d))/(4d)>256/25. Otherwise the short coefficient lemma in the prerequisites gives D=epsilon/(1-omega^j) for a root of unity epsilon. After multiplying by lambda, the four square transforms contributing to W3 yield at any coincident position a nonzero constant times a sum of 1,2 or 4 odd roots of unity. Such a sum cannot vanish modulo 5 in the entire residual ring: divisibility by 5 gives every conjugate of absolute value at most 4/5, whence the sum is zero; two opposite odd roots are impossible, and a zero sum of four unit complex numbers must consist of opposite pairs. Thus on this sole exceptional orbit W3 is nonzero, contradiction.

On five points take the smaller of U,V. If U is independent of q then so is V by the fiber lemma. If V is independent of q, U has at most six images, whereas d/gcd(d,k)>6 for all possible k in the four rows, except q=151,k=2. In that case S<=1600/(151*8)<3/2, so one D_i has M<3/4. As ord_151(2)=L, separate exceptional orbits have disjoint square-average support, again a contradiction. This removes these four q in the five-point case.

## 3. Four-point support

For q=251,k=1 one has M(D)<3/4, hence a nonzero residual supported on one multiplication-by-16 orbit. Four points give only W3,W2. The action rho^2 preserves that orbit; projection onto its eigenvalues +1,-1 separates W3 and W2 with the same support. But rho exchanges it with a disjoint orbit, while each W_j is a rho eigenvector. The two orbits do not cover all nonzero indices. Thus both projections vanish modulo constants, impossible.

For the remaining four q, W3 has no q-dependence. The nonconstant residual W2, if nonzero, contains entire multiplication-by-2 orbits. This follows from its eigenvector property; comparing supports before and after squaring leaves missing indices, eliminating ambiguity from constant vectors. For q=1321 or 61681, ord_q(2)=4L and k<4, so every D_i is integral; (6.4) then leaves k<=1. If k=1 normalize a1=1 and take X={0} union <16> modulo q. Expand b0b2-c1c3 from (2) in zeta_q: exponent possibilities are u+4v and -2u-8v for u,v in X. For q=1321 and 61681 their unions have only 361 and 241 elements respectively; exponent 5 appears exactly once at u=v=1 in the first term, with nonzero coefficient. As some exponents are missing, the cyclotomic relation requires all coefficients zero, contradiction.

For q=151,k>=2, (6.4) gives S<3k/4; a short coefficient with M<3/4 has nonzero W3 as above with no overlap between multiplication-by-2 orbits. For q=331,k=2, S<1.171 so both M(D_i)=1/2. If B=0 the W3 residual vanishes, forcing nu=0 and all coefficients integral, contradiction. By R5 Lemma 3, M(B)>=37/15. The preceding projection bound gives M(G0)<=14/25; hence
```
M(V)>=(331/22)(1-14/550)+(1.57-.75/22)^2>16.
```

It remains that q=151 or 331 and k=1. Suppose D is not integral. Its nonzero residual is an eigenvector W2 and changes sign under rho^30, since 2^30 fixes q and 2^90=-1 mod 5. Some other genuine coordinate r has even-order action of 2^30; otherwise an odd common power would leave the vector fixed yet negate it. Consequently 4 divides ord_r(2); such r in the preceding conductor are >=13 and occur only to exponent one. In the r-coordinate subtract a most frequent coefficient. At most two positions remain, since three or more would cost at least 3(r-3)/(2(r-1))>=5/4, while M(D)<=16d^2/(q(d-1)). The residual support is invariant under 2^30, the two supports together having at most four positions. Hence two nonzero opposite indices are exchanged by 2^30=-1 mod r. If q=151, rho^15 must also preserve the support, but 2^15 has order four on r, impossible. If q=331, the sum of the two coefficient means is <=(r-1)M(D)/(r-2)<5/4, so each is 1/2. The two coefficients cannot agree, because their equal residual would need to change sign under squaring 30 times on the remaining coordinates, whereas it is a fixed nonzero constant times an odd root. Thus M(D)>=(2r-3)/(2r-2)>=23/24 and B!=0 (otherwise W3=0). Formula (6.3) gives
```
M(V)>=(331/22)(23/24)(21/22)+(1.57-1.06/22)^2>16.
```
If D is integral, M(D)<3/2 makes it a root of unity: at high layers the orthogonal decomposition must have one term; at new primes r>=5 at least two surviving positions after subtracting the largest class cost at least 2(r-2)/(r-1)>=3/2 using integral differences; for r=3, three distinct coefficients cost >=3/2. Continue to the rational field. The projection bound M(PD)<=7M(D)/25 and B!=0 would give (q/d)(1-7/(25d))+(1.57-.53/d)^2>16, leaving only B=0.

Take D=+/-omega^a eta with 0<=a<5. Change the exponents of eta by a Galois automorphism fixing xi,zeta_q to its standard primitive root of the same order. As alpha^15 D=D its order divides the gcd of M*/q and 16^15-1, namely
```
9*7*11*13*31*41*61*151*331*1321/q.
```
The 5*3*2^8=3840 cases for each q (global sign immaterial to (2)) are tested by reduce6.py in the field of order 2^61-1, at primitive elements 37 and 37^79. That 37 generates the full multiplicative order and hence the modulus is prime is verified by complete factorization and gcd/order tests. No candidate passes (2). These two evaluations use the same field; they are not independent prime moduli.

## 4. Five points, q=61681

As q=61681 has d=6168, if one product is fixed in this coordinate then the other is also (fiber bound and orbit count as above). Otherwise V has k>=1. For k=1, no square transform overlap, so W3 cannot vanish unless D is integral; then S>=1. For k=2,3 use S>=k/2. By (6.3) M(V)>9.99 in all cases; then s>12.64 and consequently M(U)<=4s-s^2/4<11. For U, k<=2 by (6.4).

If k=1, use X={0} union <16>. Expand S1 P0-S0 P1 from (4), with coefficients taken by inner products of elements of X^3 with triples from a choice of pair and number in the same row:
```
(2,-1),(8,-2),(4,-8) x {2,-8}
(4,-2),(1,-4),(8,-1) x {1,-4}.
```
There are only 5721 distinct exponents; 61539=2-16-8*16 occurs uniquely with nonzero coefficient (extra.py). Missing exponents force every coefficient zero, contradiction.

If k=2, (6.4) gives S<5/4, and each D_i is a short unit fraction whose lambda-residue is everywhere nonzero. The nonconstant part of the residual polynomial for lambda U lies on two length-ten multiplication-by-16 orbits. The four square transforms support at most 80 nonzero exponent positions, each occurring at most twice because ord_q(2)=4L. Fix the coordinates outside q, reversing them if necessary to arrange nu in {0,3,4}; nu does not depend on q. For nu=0 the residue is zero. Otherwise deg F<=1, so W(1,0)=W0+W1 at all q-roots; the four transforms satisfy rho^j W(1,0)=2^j W0(1,0)+4^j W1(1,0). Express both components by the j=0,1 formulas; all equations have a common missing exponent, so they hold coefficientwise. At each nonzero position at least two of these four coefficients vanish. The order of 2 mod 5 is four, so the two components vanish there. This contradicts the nonzero residues. Thus q=61681 is removed too. These deletions allow the simultaneous occurrence of the other primes; the cyclotomic field intersection formula gives G.

## 5. Two-prime support families

R5 Corollary F reduces the unresolved two-prime support cases to its 41 pairs (see the accompanying CSV), with both primes satisfying 5 | ord_q(16). The valuations and coprimality in its equation (8) reduce the products to first powers. After G only seven pairs survive the conductor test: (31,61), (41,61), (31,71), (41,71), (61,71), (71,101), (31,101). We give a direct elimination of all 41 earlier pairs (including those seven); this also permits particular proofs to be checked independently of G. In four points test V; in five points test U, using M(v)<=16. A reduction of the tested product to one prime is sufficient, by the R5 single-prime proof and the product fiber lemma.

For each pair choose the first prime q appearing in
```
71,251,61681,1321,331,151,101,61,
```
and let r be its partner. Put L=ord_q(16), R=ord_r(16), d=(q-1)/L. If q>128 use the majority argument in Section 2. The remaining pairs are q=61,d=4,r=31 or41, k<=2; q=71,d=2,r=31,41,61,101,151,251,331,1321,61681, k<=1; q=101,d=4,r=31,k<=1. In each of these three rows gcd(L,R)=5, hence T^5 A_i=A_i. For nonfixed A_i write D'=A_i-f_i and Delta_j=(1-T^j)A_i, j=1,2. The five-period identity, from the orthogonal averaging projection, is 5h_i=M(Delta_1)+M(Delta_2). If D' is not in K_1, neither difference is in K_1, because 1-T^j is invertible by a polynomial in T on the zero-projection subspace. After subtracting a largest coefficient class modulo zeta_r, each difference has at least two exceptions (a unique nonzero exponent projects nontrivially along the length-R orbit). Their mean squares are at least (r-2)/(r-1), giving h_i>=9/25.

If D' is in K_1, Delta_1=(1-omega^3)D' gives D' in lambda^(-2) O_1. For D' in lambda^(-1) O_1, h_i>=1/2. Otherwise the norm gives h_i>=1/5. For any fixed B in lambda^(-1) O_r, f_i-B=A_i-B-D' has all r-1 coefficients in the same nontrivial lambda^(-2) coset, of mean square at least 1/5. Their sum is zero by fixedness, so M(f_i-B)>=r/5. If no representative is fixed, taking B=0 gives each q h_i+M(f_i)>=min(9q/25,(q+r)/5)>16 in (6.1), impossible. With a fixed representative, q r/10>16d rules out the exceptional lambda^(-2) case using the pair lower bound after (6.1). Two distinct fixed representatives differ by mean square >=rR/(2(r-1)) because their nonzero coefficients rotate in length-R orbits with zero sum; the same pair bound excludes that. Hence all fixed representatives equal B, and 9qk/25<=16d yields the listed k bounds.

Let h_k=16 d^2/[q(d-k)], reduced by 9k^2/[25(d-k)] for q=61,k=2 because M(G0)<=k(S-sum h_i). Thus S<=h_k. In the r-coordinate of each D_i, subtract the most frequent coefficient from the r coefficients including zero, keeping t_i exceptions c_ij. These have denominator lambda at most, and their nonzero means are positive integer multiples of 1/2 (the five-root basis). Unequal-pair counting gives
```
M(D_i)>=max( t_i(r-t_i)/(2(r-1)), r t_i/(4(r-1)),
             (r-t_i)sum_j M(c_ij)/(r-1)).
```
Consequently except for q=61681 only t_1<=2 for k=1 (two coefficients each of mean 1/2), and for k>=2 each t_i=1 and M(D_i)=1/2, need be considered. In the latter case q=151,k=3 has the crude upper bound S<=1600/1057; the stricter projection bound below excludes this pattern. In detail limits.py checks the exact rational inequalities for every pair and pattern.

For q=61681, S<1.601 and W3 is independent of q. With k=1, D_1 must be integral and a single term. If k>=2 at least one exception is nonintegral and its W3 contribution cannot cancel by itself. For k=3 all three must have mean 1/2, hence all single-term and nonintegral. For k=2 both exceptions are nonintegral and at least one has one term. If the other has two terms their coefficients both have mean 1/2 by the bound above. Their two nonzero residues cannot cancel with one term: at the r-coordinate there are at most three indices and r>=11, so missing positions exclude a nonzero constant relation. Thus all exceptional nonintegral terms occur in the same multiplication-by-2 orbit. Normalize its first exponent to 1 and represent the k orbit representatives by 2^j for j in J subset {0,1,2,3}, 0 in J. At exponent 8 of their square average, each term from 2^j undergoes 3-j squarings; its r-index b_j then becomes 2^(3-j)b_j. All indices must coincide, else a nonzero isolated term survives. Therefore b_j=2^j b_0 and their five-root residues sum to zero. Normalize b_0 to 0 or 1; if R does not divide L, only 0 is possible, since each term is fixed by alpha^L.

For the other pairs normalize the first q-index to 1, with the second representative running over every other orbit; normalize the first nonzero r-index to 1, all remaining indices unrestricted. Put t=t_i (for multiple exceptions t=1). With
```
s = kt(r-t)/(2(r-1)), Z=tr/[R(r-t)],
S>=s, M(PD_i)<=Z M(D_i).
```
Use s=1 for q=61681,k=1. The projection estimate follows because the projected mean of c zeta_r^j for j!=0 is r M(c)/(R(r-1)) (the coefficients rotate with nonzero omega-character and sum zero); for j=0 it vanishes. Apply Cauchy–Schwarz and the third inequality above. So u=16-(q/d)s(1-kZ/d), w=kZh_k/d^2; u<0 excludes the pattern and otherwise M(B)<=(sqrt(u)+sqrt(w))^2 by (6.3). For B, define the total weight as the sum of 2M(c) of its r-root orbit representatives. Each unit contributes rR/[2(r-1)] by the trace identity, giving weight <=3 by exact comparison in limits.py. Coefficients of weights 1,2,3 in lambda^(-1) O_1 number respectively 20,30,60, enumerated in pairs.py: write c=(1/5)sum_(i=1)^4 u_i omega^i, u_i congruent to i*u_1 modulo 5. Then 2M(c)=[5 sum u_i^2-(sum u_i)^2]/50. The numerator is at least each u_i^2, so |u_i|<=15 for the unit weight bound. O_1 integrality is u_1 divisible by 5.

Use the negative B rather than B in (6.2), allowable because the fixed-coefficient set is sign symmetric. This specifies a finite candidate superset. For each pair choose a prime ell=1 mod 25qr with a primitive 25qr-th root (field0 checks primality and exact root order). Evaluate xi v in all eight automorphisms beta^i and their conjugates and test equations (2),(3),(4) as appropriate using rules.py, limits.py, pairs.py and pair.cpp. The modulus ell<10^12, and the integer products in the polynomial tests have absolute bound 80 ell^3<2^127. The two runs have identical candidate counts:
```
q      pairs  bound-only   enumerated in each run  survivors
61        2       0          84,961,400          0
71        9       7                  80          0
101       1       0               4,840          0
151       5       0          69,198,450          0
251       5       0               4,940          0
331       6       0          71,787,750          0
1321      6       0          90,539,000          0
61681     7       0          34,278,300          0
total    41       7         350,774,760          0
```
The seven bound-only pairs are q=71 with r>=61, different from the seven pairs left by G. Thus H(1).

## 6. The conductor 1023: analytic representative reduction

If all primes of b belong to {3,11,31}, only the case of all three is still needed. The order of 16 modulo 1023 is 5 and all three valuations in 16^5-1 are one. By the R5 equation (8) the higher conductor layers disappear, reducing products to K_1023. Work at q=31, L=5,d=6, coefficient field K_33. The group generated by 2 and 5 modulo 1023 is the group of units whose 31-coordinate is a square, with order 300. Since ord_1023(2)=10, W0=W2=0, W3 depends on the 31 square class, and W1 changes sign under inversion of the 3 and 11 coordinates (this is rho^5). On four points W1=0; the quadratic-character sum of R5 section 14 shows that the three representatives in at least one square class are integral. In five points take the product whose mean is <=256/25.

Call elements of K_3 scalar. For nonzero fixed B in lambda^(-1) O_33, its 11-root coefficients rotate on two cycles of length five, giving M(B)>=11/4. If B is integral, or its nonzero residue is scalar, then M(B)>=11/2: in the integral case any present coefficient is of mean >=1; in the latter all ten coefficients are nonintegral. The 11-cycle sums are zero.

For nonfixed A_i write D'=A_i-f_i and again 5h_i=M(Delta_1)+M(Delta_2). Both differences have antisymmetric residue under inversion of the 33-coordinate; for four points both are integral. If D' is not scalar then neither difference is scalar. Subtract a largest coefficient class in its 11-root expansion, retaining s>=2 exceptional coefficients (one term in a nonzero exponent orbit has nonzero projection); each occupied orbit contains at least two. If s>=4 there are at least 28 unequal pairs. If s=3, three equal coefficients would violate zero projection, since a sum of three of the distinct fifth-root rotations cannot be zero; hence there are at least 26 unequal pairs. If s=2 the coefficients in the same cycle have the form c,-omega^j c (j not divisible by five), at indices not opposite. The sign change under inversion forces c integral: otherwise the residual support and its inverse cannot agree modulo constants, since there is a missing exponent and the two indices are not opposite. If M(c)=1 then all conjugate moduli are one (arithmetic-geometric mean and the integral norm), and averaging gives M(difference)=39/20: the contribution is 2 + 2 Re mean(omega^j)/(10), with sign calculated from the nontrivial 11-coordinate difference. If M(c)>1, then M(c)>=3/2 by the prime-coordinate trace formula (at 3, three distinct integral coefficients cost >=3/2; at 5, two exceptional positions cost >=3/2). Thus every nonscalar difference has mean >=5/4; if integral, >=39/20. In particular h_i>=1/2, and for four-point nonscalar deviations h_i>=39/50.

For scalar D', D' lies in lambda^(-2) O_3. When Delta_1 is integral, D' lies in lambda^(-1) O_3 and h_i>=1/2. Otherwise only five points can occur. Write D'=c zeta_3+d' zeta_3^2. Residual inversion sign implies lambda^2 c and lambda^2 d' have nonzero opposite residues, so their two means and the mean of their difference are each >=1/5. Thus h_i>=3/10. For any fixed B in lambda^(-1) O_33 all ten 11-root coefficients of f_i-B=A_i-B-D' lie in this coset of mean at least 3/10 and their sum is zero, giving M(f_i-B)>=33/10.

For five points (6.1) is <=61.44. If no representative is fixed, with B=0 each 31h_i+M(f_i)>=12.6, contradiction. If a twice-denominator exception occurs and k>=2 representatives are nonfixed, the pair lower bound gives 31(.3k+3.3/2)>61.44; if k=1, its five differences against the fixed representatives contribute at least 25*3.3. Thus always h_i>=1/2 for a nonfixed representative and k<=3. Distinct fixed representatives would yield 31 k/2+5(5-k)11/4>61.44, impossible.

For four points (6.1) is <=96. Let s<=3 be the number of nonscalar deviations. For the other 6-s representatives their f_i have at most one lambda denominator with scalar residue. If these are not all equal, the bound 31s(39/50)+5(5-s)11/2>96 excludes them. Write the common value B. If k>=5 and B is nonintegral, the lower bound 31(5/2+7s/25)+(6-s)11/2>96 excludes it. If B is integral, at least two integral nonfixed representatives have h_i>=39/50: one square class consists of integral representatives and at most one is fixed, and if such a deviation is scalar then, since its projection equals integral B, the deviation itself is integral. Their contributions force B=0: the sum of deviations alone is at least 31(k/2+2(39/50-1/2))>=94.86, and if B is a nonzero integer the at least three projected scalar/fixed terms add at least 3*11/2. If k=6 the same deviation bound alone exceeds 96, so k!=6. For k=5 against the one fixed zero representative, those two contribute each 25 h_i+6 M(A_i)>=25.5, and the remaining three contribute 3*31/2>45, exceeding 96. Hence k<=4, all fixed representatives equal.

When k=1 or 2 both square classes contain fixed representatives. Comparing even parts of the residues under inversion of the 33-coordinate, W3 imposes that each D_i residue has only an odd part (the common fixed representative has a residual constant). For four points there is no odd part, so B and D_i are integral in these cases. For five points, k=1 forces D_1 integral as follows. Put A=W1(1,0), C=W1(2,1). At each residual point, W1 is linear in (t,u), and iota sends it to -W1(u,t); thus C=2A-iota A and 3A=2C+iota C. If nu=4, F is constant so A=0. If nu=2, F2!=0 and F2 G0=W2(1,0)=0 imply G0=0 and A=0. Since nu has opposite values on the two 31 square classes, A=0 on one class (both if nu=0).

Normalize the exception exponent to 1. The W1 polynomial P1(X) of the product under test has exponents J={0} union <16> mod 31. If testing U then P1 vanishes on one square class; if testing V then its coefficients are antisymmetric on 33, and 2P1(X)-P1(X^-1) vanishes on one square class by the preceding relation. For that class H let w(t)=sum_(u in H) zeta_31^(ut). In characteristic five w(0)=0 and the nonzero values on the two square classes are 1 and 3, by the R5 quadratic-character calculation. Multiply the vanishing equations by zeta_31^(-iu) and sum over u in H. This yields one of two matrices
```
(w(i-j))_(i in C31,j in J),
(2w(i-j)-w(i+j))_(i in C31,j in J).
```
For either order of 1,3, their rank over F5 is 6 (reduce6.py performs exact elimination). Reversing w's argument only exchanges the two classes. The coefficients vanish, giving D_1 integral.

## 7. Conductor 1023 lattice enumeration and completeness

Here H=16 on four points and H=256/25 on five points. Put
```
H_i=(31/6)(M(D_i)-(k/6) M(PD_i)), P0=sum M(PD_i).
```
Since h_i=M(D_i-PD_i)>=1/2, H_i>=31/12. By (6.3) and triangle inequality,
```
sum H_i+max(0,sqrt(M(B))-sqrt(k P0)/6)^2<=H,
sum H_i>=31k/12+31(6-k)P0/36.
```
Cauchy's inequality on the resulting two nonnegative variables gives
M(B)<=(H-31k/12)(1+k/[31(6-k)])<=H; k=0 simply gives M(B)<=H. It suffices to enumerate separately M(B)<=H and H_i<=H-(k-1)31/12. On joining keep a superset by excluding if
```
t=36(M(B)+sum H_i-H)-kP0>0 and t^2>144 M(B) kP0.
```
With sum H_i<=H, this is the region beyond the larger root in sqrt(M(B)), so an increasing-ordered B search may stop at the first excluded value.

Use the four-dimensional five-root basis of R5 and the products zeta_3^u zeta_11^v (u=1,2; v=1..10). The D_i have 80 integral lattice coordinates; fixed B uses 16 by choosing two length-five orbit representatives in the 11-coordinate. Let G be the six-orbit Gram matrix scaled by 60000 (tensor the 31/11 Gram with the 3-root matrix of diagonal 2, off-diagonal -1, rearranging the coordinates). Its diagonal block G00 and off-diagonal block G01 yield, after multiplying the means by 360000,
```
Gram(H_i)*360000 = 6 G00 + (31k-30)G01/5,
Gram(M(PD_i))*360000 = -36 G01/5.
```
The common fixed B embedding repeats the chosen representative through its internal five-cycle and all six external orbits; in product reconstruction one uses -B. Residue matching uses the representative B coefficients.

Each residual representative is a constant vector plus one antisymmetric under inversion of 33, with the latter removed for four points. For k=1,2 D_i constant parts vanish; for k=1 its antisymmetric part vanishes too. Otherwise match constant parts within each square class; if a fixed representative remains there, the corresponding exception constant must vanish. On four points at least one square class's total constant is zero. Enumerate subsets up to action of the units modulo 31. These constraints follow from the preceding section, or are deliberate relaxations leaving extra candidates.

The programs ext.py, split.py and split.cpp build the Gram matrices, residue lattices, and eight evaluation vectors. Every modular residue space is lifted to a full-rank integer lattice by row reduction mod 5 and a determinant check; exact LLL gives a unimodular change of basis verified against the Gram matrix. To certify exhaustive integer intervals, walk.py constructs an integer upper triangular R and positive diagonal D using a floating approximation, then checks exact strict diagonal dominance of a nonsingular congruence of 2^58 Gram - den*R^t D R; therefore this difference is positive definite. Floating arithmetic proposes only this certified bound. The recursion enumerates last coordinate first, with exact integer square root and endpoints in split.cpp; integer arithmetic updates remaining quadratic budget, full Gram cost and projection cost. Include both signs and skip only the zero exceptional vector. The filter 36H_i-31(6-k)M(PD_i)>=31/2 is weaker than the true lower bound 93 and hence safe; the join uses H_i>=31/12 to prune remaining slots. The 128-bit integer squared comparisons and coordinate bound checks are explicit. This is a full enumeration of a finite superset, not a search of sample vectors.

The exact congruence and residue calculations were also independently checked via Ramanujan sums: audit6.py constructs all 480 monomial vectors and checks a main and cross block, verifies remaining Gram blocks agree (230400 entries), and checks all eight evaluations of all 480 basis elements for each modulus. In each run the final candidate counts are:
```
k      four tested       four passes (2)      five tested     five passes (2)
0          13,560              420                57,940          120
1      10,902,030                0               374,460            0
2     158,244,300                0            11,275,200            0
3     157,079,500               30                67,500           30
4       5,055,000                0                     -            -
total 331,294,390              450            11,775,100          150
```
For each of the primes 358051 and 562651 none of the 450 four-point adjacent candidates passes (3). No five-point candidate passes the central tests (4); the 150 adjacent candidates fail the corrected (5), independently checking the three-polynomial gcd over FLINT with nonzero denominators (check6.py). This excludes all cases of conductor 1023, including arbitrary positive powers of 3,11,31 in the original phase number. Combining this with R5 Theorem C(1) proves H(2) (the bounded list excludes 1023 only in R5).

## 8. Only one prime with order divisible by five

If D is empty, the character equation alpha v=omega^-3 v is impossible by the order of alpha. Suppose D={q} with q=61,71,101. The R5 relative trace argument, using a power of alpha which fixes the coefficient field but not its omega-character, forces all q-root coefficients to sum to zero. As in R5 equation (7), the q-orbit representatives obey alpha^L c_i=c_i and sum M(c_i)<=16(q-1)/(qL). For q=71, L=35 and the bound is <1/2. For q=101, L=25 and the bound is <3/4, leaving exactly one root-fraction representative. The non-five root part of its order divides 16^25-1. Intersect with N0 removing all other primes with order divisible by five: only 3 remains. Then apply H(1).

For q=61,L=15, the bound is 64/61. At most two nonzero representatives are possible; when two occur their means are each 1/2. Examine r=17,19,23,29,43,241,257 for any representative in the coefficient field. Subtract the most frequent r-root coefficient; if r genuinely occurs, at most two exceptions remain, and the unique majority is fixed under alpha^15. The order of 16^15 modulo r is respectively 2,3,11,7,7,2,4. Only r=17 or241 can occur; its two exceptions must be exchanged. The two coefficient means sum to <=(64/61)(r-1)/(r-2)<5/4, so each is a unit fraction. Hence the representative is c(eta+alpha^15 eta) with c=+/-omega^i/(1-omega^j), alpha^30 eta=eta and eta containing the r-root. The mean is at least 15/16 (for exchanged roots the mean pair correlation is >=-1/16 times their norm), so it is the only representative. Its root order divides 819*17*241, with 17 or 241 present. The two length-15 terms combine into a length-30 orbit, and normalizing eta to the standard primitive root of its order gives 12*3*20=720 possibilities. extended.py tests them with two primes 51170505751 and 81872809201, zero survivors.

Without these primes only the factors 3^3,7^2,13 remain; 16^15 modulo 27 and 49 generates their respective high-layer kernels, so all representatives are in K_819 (819=9*7*13). For each, subtract a most frequent coefficient in the 13- then 7-root coordinates and absorb a single term into an outer unit root. Two retained terms must both have mean 1/2: if one exceeds 1/2, it is at least 3/4 and unequal to the other in the only feasible bound case, giving [(r-2)*5/4+1/2]/(r-1)>64/61. If the two equal coefficients are heavier the lower bound is larger. Three terms occur only for 7, must all agree and have mean 1/2, because otherwise there are at least 14 unequal pairs. More than three terms are excluded (with four exceptions in seven, the largest class has three; at least 3*3+3+3=15 unequal pairs). In the 9-root high layer orthogonality allows at most two terms, each of mean 1/2 when there are two. In the remaining 3-root expansion, if all three coefficients are distinct, the three differences have total mean <=128/61, so at least two are 1/2; subtract their shared endpoint. A solitary five-root coefficient has weight 1 or 2.

Let C_w be the finite coefficient set of weight w enumerated in pairs.py. Thus a candidate either consists of one representative c eta with c in C1 or C2, one representative c eta+c' eta' or two representatives c eta,c' eta' with c,c' in C1, or one representative c eta times a sum of three distinct 7th roots, c in C1. Each eta is an 819th root. Normalize the first nonzero q orbit to exponent 1, and the first 819 root to the standard primitive root of its order (12 divisors); the second root is unrestricted. In the three-root case absorb the 7th-root factor of eta into the three indices; the remaining root has 117 choices. Three other q orbits can carry a second representative. Delete the zero sum in the same-orbit case. This gives the following enumerated superset:
```
12*50 + 117*35*20 + 12*20*(4*819*20-1) = 15,807,060.
```
single.py evaluates equations (2),(3),(4) for each, using the primes 12489751 and 22481551, with zero survivors. This proves H(3).

## 9. Consequences, coverage and reproducibility

For odd m coprime to 5, the R5 order-400 table contains 508 excluded m<=1271, omitting 1023; this supplement excludes that remaining value giving all 509. For 1271<m<1287 with gcd(m,10)=1, the values are 1273=19*67,1277,1279,1281=3*7*61,1283. The fourth satisfies H(3) and the others H(1), so the asserted interval follows. They are not added to the bounded historical CSV. There is no claim to exclude m=1287 or all remaining conductors. The new necessary restriction for 5 not dividing h is that m contain at least three primes of S0 and either one of 11,31,41 or at least two of 61,71,101.

The bounded parameter register changes from 4899 to 4900 rows, excluded from 4619 to 4620, pending 280 unchanged (113 at order72, 167 at order144). The two-prime support CSV has 55 keys unchanged; its 41 previously open families are now excluded, not 41 new bounded point records. The remaining 14 were already settled in R5.

The R5 references remain applicable. Do Duc's Conjecture 3.1 predicts 20 | h in this order, and Do Duc–Schmidt Corollary 2.5 gives sufficiency. Do Duc's Theorem 3.2 assumes every prime divisor of the order is a divisor of the phase, so does not apply when 5 is absent; Theorem 3.3 requires self-conjugacy, not generally met. Lam–Leung's vanishing-sum weight condition is automatic if 2 divides h. For a=0 it excludes 40 of the 41 prime support pairs, except (31,61) where 400=7*31+3*61; Do Duc's Theorem 3.3 also excludes (41,61),(41,1321),(61,1321) already among those 40. Neither of these criteria excludes 1023: 400=3*123+31, and 2 has order 5 modulo 31. The overlap conditions for these support families depend on the prime support and two-parts of multiplicative orders, not on positive exponents. Literature coverage is bounded and global priority is not claimed. References: [Do Duc–Schmidt, 2019](https://arxiv.org/abs/1903.07310), [Do Duc, 2019](https://arxiv.org/abs/1903.07334), [Lam–Leung, On Vanishing Sums of Roots of Unity](https://arxiv.org/abs/math/9511209), and [Leung–Schmidt–Zhao, pure prime-square classification](https://arxiv.org/abs/2611.39328v1).

The attached clean verification ZIP contains original algorithms needed for the new proof, the R5 prerequisite program modules with the corrected equation, fixed parameter CSVs, replay logs, and an English replay guide; no full manuscript is included. See SHA-256 manifest and the root verification script. The two modular runs share enumeration logic; they are not a formal theorem-prover certificate. Each reduction is justified by an explicit candidate over-set argument, checked integer-lattice bound, and necessary equations, as detailed above. The polynomial exclusions are exact modular calculations.
