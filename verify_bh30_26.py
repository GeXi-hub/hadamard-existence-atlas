#!/usr/bin/env python3
"""BH-047: reproduce and check BH(30,26), Xi Ge, 26 Dec 2026.
MIT code; original result/data CC BY 4.0. Standard library only."""
import csv, argparse, hashlib
from pathlib import Path
from itertools import combinations
N,Q,P=30,26,13
HERE=Path(__file__).resolve().parent
F=(0,3,5,9,1,6,2,2,6,1,9,5,3)
G=(0,6,12,5,2,4,10,10,4,2,5,12,6)
def require(cond,msg):
    if not cond: raise ValueError(msg)
def construct():
    for w in (F,G):
        require(w[0]==0 and all(w[x]==w[-x%P] for x in range(P)), 'not even')
        for sign in (-1,1):
            require(len({(w[x]+sign*x)%P for x in range(P)})==P,'nonpermutation')
    for y in range(1,P):
        for z in range(P):
            require(sum((w[(x+y)%P]-w[x])%P==z for x in range(P) for w in (F,G))==
                    2+2*(z==G[y])+2*(z==-G[y]%P)-2*(z==y)-2*(z==-y%P),
                    f'bad difference count {y},{z}')
    def u(i,j):return 2*(j if i==0 else -j)%Q
    def entry(i,j,b):
        if i<2 and j<2:return 13*(b and i!=j)
        if i<2 or j<2:return (u(min(i,j),max(i,j)-2)+13*b)%Q
        x=(j-i)%P
        return (2*G[x]+13*(x!=0))%Q if b else 2*F[x]
    A=[[entry(i,j,0) for j in range(15)] for i in range(15)]
    B=[[entry(i,j,1) for j in range(15)] for i in range(15)]
    h=[A[i]+B[i] for i in range(15)]+[
        [(-B[j][i])%Q for j in range(15)]+[(13-A[j][i])%Q for j in range(15)] for i in range(15)]
    d=[[(h[i][j]-h[i][0]-h[0][j]+h[0][0])%Q for j in range(N)] for i in range(N)]
    return h,d
def reduce_phi26(c):
    # Phi26(x)=x^12-x^11+...-x+1; reduce integer coefficients.
    for i in range(Q-1,11,-1):
        v,c[i]=c[i],0
        for j in range(1,13):c[i-j]+=v*((-1)**(j+1))
    return c
def check(h,label):
    require(len(h)==N and all(len(r)==N and all(0<=x<Q for x in r) for r in h),'bad shape/phase')
    for name,a in [('row',h),('column',list(zip(*h)))]:
        count=0
        for i,j in combinations(range(N),2):
            c=[0]*Q
            for x,y in zip(a[i],a[j]):c[(x-y)%Q]+=1
            require(not any(reduce_phi26(c)),f'{label}: {name} pair {i},{j} failed')
            count+=1
        print(f'{label}: {count} {name} pairs PASS')
def encode(h):return b'BH1'+bytes((48+N,48+N,48+Q))+bytes(48+x for r in h for x in r)+b'\n'
def decode(b):
    require(b[:6]==b'BH1NNJ' and len(b)==7+N*N and b[-1:]==b'\n','bad BH1')
    require(all(48<=v<48+Q for v in b[6:-1]),'invalid exponent')
    return [[b[6+i*N+j]-48 for j in range(N)] for i in range(N)]
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--generate',action='store_true')
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    h,d=construct()
    print('Four permutation tests and all 156 joint difference counts PASS')
    check(h,'Original block matrix')
    check(d,'Dephased matrix')
    require(not any(d[0]) and all(r[0]==0 for r in d),'not dephased')
    a,b=HERE/'BH30_26.bh1',HERE/'BH30_26_exponents.csv'
    if args.generate:
        a.write_bytes(encode(d))
        with b.open('w',newline='')as f:csv.writer(f,lineterminator='\n').writerows(d)
    u=decode(a.read_bytes())
    with b.open(newline='')as f:v=[[int(x) for x in r]for r in csv.reader(f)]
    require(u==v==d,'round-trip mismatch')
    check(u,'BH1 round-trip');check(v,'CSV round-trip')
    for f in (a,b):print(f.name,len(f.read_bytes()),hashlib.sha256(f.read_bytes()).hexdigest())
if __name__=='__main__':main()

