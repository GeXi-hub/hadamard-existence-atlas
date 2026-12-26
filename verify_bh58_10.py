#!/usr/bin/env python3
"""BH-012: reproduce and verify BH(58,10) in exact integer arithmetic.
Xi Ge, 24 December 2026 (witness export 26 December 2026).
Code: MIT. Original matrix and proof: CC BY 4.0.
No third-party dependencies. Run: python3 verify_bh58_10.py --check
Use --generate to regenerate the two data files in the script directory.
"""
import argparse
import csv
from itertools import combinations
from pathlib import Path
import hashlib

M, N, Q = 29, 58, 10
HERE = Path(__file__).resolve().parent
PARTITION = {1: (1, 3, 8, 11), 3: (2, 14), 5: (4, 10),
             7: (5, 6), 9: (7, 9, 12, 13)}

def require(condition, message):
    if not condition:
        raise ValueError(message)

def construct():
    a = [None] * M
    a[0] = 0
    for phase, reps in PARTITION.items():
        for r in reps:
            for x in (r, (-r) % M):
                require(a[x] is None, "overlapping residue sets")
                a[x] = phase
    require(all(x is not None for x in a), "incomplete partition")
    counts = []
    for t in range(1, M):
        w = sum(x != 0 and (x+t) % M != 0 and a[x] == a[(x+t) % M]
                for x in range(M))
        require(w == 5 + 2 * (a[t] == 5), f"wrong lag count {t}")
        counts.append(w)
    def entry(i,j):
        e = a[(j-i) % M]
        return (e if j<M else 3*e) % Q if i<M else (5-3*e if j<M else -e) % Q
    h = [[entry(i,j) for j in range(N)] for i in range(N)]
    d = [[(h[i][j] - h[i][0] - h[0][j] + h[0][0]) % Q
          for j in range(N)] for i in range(N)]
    return h,d,counts

def encode(h):
    return b"BH1" + bytes((48+N,48+N,48+Q)) + bytes(48+x for row in h for x in row) + b"\n"

def decode(blob):
    require(len(blob) == 6 + N*N + 1 and blob[:6] == b"BH1jj:" and blob[-1:] == b"\n",
            "invalid BH1 header/length")
    require(all(48 <= x < 48+Q for x in blob[6:-1]), "invalid phase exponent")
    return [[blob[6+i*N+j]-48 for j in range(N)] for i in range(N)]

def reduce_phi10(c):
    # Phi_10(x) = x^4 - x^3 + x^2 - x + 1, exactly.
    for k in range(9,3,-1):
        z, c[k] = c[k], 0
        for j,sign in enumerate((1,-1,1,-1),1):
            c[k-j] += sign*z
    return c

def verify(h, label):
    require(len(h)==N and all(len(r)==N and all(0<=x<Q for x in r) for r in h),
            f"{label}: invalid shape or phase")
    counts = []
    for vectors in (h, list(zip(*h))):
        count = 0
        for i,j in combinations(range(N),2):
            c = [0]*Q
            for x,y in zip(vectors[i], vectors[j]):
                c[(x-y)%Q] += 1
            require(not any(reduce_phi10(c)), f"{label}: vectors {i},{j} not orthogonal")
            count += 1
        counts.append(count)
    # Each entry has modulus one, hence every row and column norm squared = N.
    print(f"{label}: {counts[0]} row pairs, {counts[1]} column pairs, {2*N} norms PASS")

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--generate", action="store_true")
    p.add_argument("--check", action="store_true", help="verify supplied BH1 and CSV (default)")
    args = p.parse_args()
    h,d,counts = construct()
    print("All 28 nonzero lags: exact residue counts PASS")
    print("Exceptional lags W=7:", [i+1 for i,w in enumerate(counts) if w==7])
    verify(h,"Original block matrix")
    verify(d,"Dephased matrix")
    require(all(x==0 for x in d[0]) and all(row[0]==0 for row in d), "not dephased")
    bh,cs = HERE/"BH58_10.bh1",HERE/"BH58_10_exponents.csv"
    if args.generate:
        bh.write_bytes(encode(d))
        with cs.open("w",newline="",encoding="ascii") as f:
            csv.writer(f,lineterminator="\n").writerows(d)
    b = bh.read_bytes()
    decoded = decode(b)
    with cs.open(newline="",encoding="ascii") as f:
        csv_h = [[int(x) for x in row] for row in csv.reader(f)]
    require(decoded==csv_h==d, "files do not match reconstructed dephased matrix")
    verify(decoded,"BH1 decode")
    verify(csv_h,"CSV decode")
    print(f"BH1: {len(b)} bytes, SHA-256 {hashlib.sha256(b).hexdigest()}")
    print(f"CSV: {cs.stat().st_size} bytes, SHA-256 {hashlib.sha256(cs.read_bytes()).hexdigest()}")
    print("BH1/CSV equality, dephasing, dimensions and exact orthogonality PASS")
if __name__ == "__main__":
    main()
