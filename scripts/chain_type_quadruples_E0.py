"""
Theorem 4.17 (non-existence part): for each k in E0 u {16}, list all D(-k^2)-quadruples
containing two regular triples (Proposition 4.16: they come from d1*d2 = 3k^2 and
u*u' = X^2 + 4k^2), and check that each has an element <= k.
Usage:  python3 chain_type_quadruples_E0.py
"""
from math import isqrt
from sympy import divisors
E0=[1,2,3,4,5,6,8,9,10,15,18,30]
def isq(n): return n>=0 and isqrt(n)**2==n
def chain_quads(k):
    out=set()
    for d1 in divisors(3*k*k):
        d2=3*k*k//d1
        if d1>=d2 or (d1-d2)%2: continue
        X=(d2-d1)//2; N=X*X+4*k*k
        for u in divisors(N):
            up=N//u
            if (u+up-2*X)%4 or u>=up: continue
            v=(u+up-2*X)//4
            if v<=0: continue
            q=tuple(sorted({u,up,v,v+X}))
            if len(q)<4: continue
            assert all(isq(q[i]*q[j]-k*k) for i in range(4) for j in range(i+1,4))
            out.add((q,X))
    return sorted(out)
for k in E0+[16]:
    Q=chain_quads(k)
    good=[q for q,X in Q if q[0]>=k+1]
    print(f"k={k:2d}: chain-type D(-k^2)-quadruples: {len(Q):2d}, with min>=k+1: {len(good)}; mins: {sorted(set(q[0] for q,_ in Q))}")
