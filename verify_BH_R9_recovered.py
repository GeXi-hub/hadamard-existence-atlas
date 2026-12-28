#!/usr/bin/env python3
"""Independent arithmetic checks of finite ordinary BH/GH records, 28 Dec 2026."""
from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import gcd,isqrt
from pathlib import Path
import csv
def factor(n):
    r={}
    for p in range(2,isqrt(n)+1):
        while n%p==0:r[p]=r.get(p,0)+1;n//=p
        if n==1:break
    if n>1:r[n]=r.get(n,0)+1
    return r
def prime(n):return n>1 and factor(n)=={n:1}
def selfconj(l,h):
    if gcd(l,h)!=1:return False
    x=l%h
    while x!=1:
        if x==h-1:return True
        x=x*l%h
    return False
def obstruction(N,h):
    return [l for l,e in factor(N).items() if e%2 and selfconj(l,h)]
def triples(n,s):
    return [(n-b-c,b,c) for c in range(n//3+1) for b in range(c,(n-c)//2+1)
            if (n-b-c)*b+(n-b-c)*c+b*c==s*(n-1)]
def special116():
    n,p,q,s=116,71,5,9; C=s*(n-1);D=n*n-4*C
    # Enumerate all nondecreasing multiplicity multisets using full sum and squares.
    def parts(total,sq,k,lo):
        if k==1:
            if total>=lo and total*total==sq:yield (total,)
            return
        for a in range(lo,min(isqrt(max(0,sq)),total//k)+1):
            if sq-a*a<0:continue
            yield from ((a,)+rest for rest in parts(total-a,sq-a*a,k-1,a))
    sols=set()
    for w in parts(n,D,5,0):
        for v in set(permutations(w)):
            if all(sum(v[i]*v[(i+t)%5] for i in range(5))==C for t in (1,2)):
                sols.add(tuple(sorted(v)))
    assert sols=={(5,5,5,5,96)}
    # Exact local inequality: 4(||F||²-L-(L-1)e-6<u,F>+6e)+50d≥0.
    for d in range(s+1):
        for e in (0,1):
            L=5*d+e
            if not L:continue
            for a in range(L+1):
                r,t=divmod(L-a,4)
                ss=a*a+(4-t)*r*r+t*(r+1)**2
                val=5*ss-L*L-4*L-4*(L-1)*e-6*(5*a-L)+24*e+50*d
                assert val>=0,(d,e,a,val)
    u=Fraction(5*96-n,4)
    assert u==91 and u>p+Fraction(25*s,12)
    print('BH(116,355): exact multiplicities and all local group inequalities PASS')
def gh64(q,u,sign,b,m,c,l,Y):
    assert prime(q) and q%4==3
    squares={x*x%q for x in range(1,q)}
    assert 0<m<q and 0<l<q and m not in squares and l not in squares
    R=[(1,0)]+[(-sign[i]*t%q,sign[i]%q) for i,t in enumerate((0,1,u))]
    Z=[(1,y) for y in Y]
    R += [((-b*x+(m-b*b)*y)%q,(x+b*y)%q) for x,y in R]
    Z += [((-c*x+y)%q,((l-c*c)*x+c*y)%q) for x,y in Z]
    for S in (R,Z):
        for j,(x,y) in enumerate(S):
            assert x or y
            assert all((x*w-y*v)%q for v,w in S[:j])
    assert all((x*v+y*w)%q in squares for x,y in R for v,w in Z)
    print('GH/BH',64*q,q,'64 positive cross characters; 8 distinct directions each PASS')
W={227:(30,(-1,-1,-1),11,124,129,31,[14,18,124,158]),239:(72,(1,-1,1),221,13,140,238,[75,127,144,174]),251:(77,(-1,-1,1),130,151,234,40,[43,71,137,224]),263:(8,(1,1,-1),210,171,85,113,[109,133,222,223])}
C=Counter()
for x in csv.DictReader(Path(__file__).with_name('BH_R9_RECOVERED_POINTS.csv').open()):
    n,h=int(x['order']),int(x['phase']);m=x['method'];C[m]+=1
    if m=='GH64 four-field witness':assert n==64*h;gh64(h,*W[h]);continue
    if m=='Schmidt–Wong–Xiang Corollary 3.2':
        p=isqrt(n);assert p*p==n and prime(p)
        fs=list(factor(h))
        assert (n,h) in {(25,14),(49,10),(49,15)}
        def semigroup(v):
            S={0}
            for t in range(v+1):
                if t in S:S.update(t+ell for ell in fs if t+ell<=v)
            return v in S
        assert semigroup(p) or (h%2==0 and semigroup(p+2)) or (p+1)==(fs[0]-1)*(fs[1]-1)
        continue
    if m.startswith('Large-prime inequality'):assert (n,h)==(116,355);special116();continue
    if m=='Ordinary cyclotomic determinant':assert n%2 and obstruction(n,h);continue
    F=list(factor(h));assert len(F)==2 and all(prime(p) and p%2 for p in F) and h==F[0]*F[1]
    options=[(p,q,(n-p)//q) for p,q in permutations(F) if (n-p)%q==0 and 1<=(n-p)//q<p]
    def test(p,q,s):
        if m=='Projected determinant':return n%2==0 and bool(obstruction(s*q,q))
        if m=='Projected row sum norm':return bool(obstruction(p*n+s*q,q))
        if 'no integer triple' in m.lower() or 'No ternary multiplicity' in m:
            return q==3 and s>=2 and not triples(n,s)
        if 'Theorem 3.3' in m:
            D=(n-1)*(n-4*s+3);d=isqrt(D);k=(n-1-d)//2
            return q==3 and p%3==2 and 0<=2*s-3<=2*p-5 and (2*s-3)**2>=4*p+5 and d*d==D and (n-1-d)%2==0 and triples(n,s)==[(n-k-1,k,1)] and isqrt(4*s-3)**2!=4*s-3
        if 'Remark 3.5' in m:return (n,h)==(50,87) # direct published result, not independent proof
        return False
    assert any(test(*v) for v in options),(n,h,m,options)
print('PASS',sum(C.values()),'finite indexed rows;',dict(C))
