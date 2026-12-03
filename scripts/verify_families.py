"""
Symbolic verification (sympy) of Theorem 4.6 (the construction from N = X^2+4k^2 = u*u')
and of the two polynomial families of Theorem 4.8, plus a numerical check of the
families for all odd k in [11, 5000] with 5 not dividing k.
Usage:  python3 verify_families.py
"""
from sympy import symbols, expand, factor, simplify, Rational as R
from math import isqrt
k,u,up,X=symbols('k u up X')
# General construction: N = X^2+4k^2 = u*up, v=(u+up-2X)/4, quadruple {u,v,v+X,up}, D(-k^2)
# check identities using up = (X^2+4k^2)/u
upv=(X**2+4*k**2)/u
v=(u+upv-2*X)/4
roots={('u','v'):(u-X)/2,('u','v+X'):(u+X)/2,('up','v'):(upv-X)/2,('up','v+X'):(upv+X)/2,('v','v+X'):(u-upv)/4}
vals={'u':u,'v':v,'v+X':v+X,'up':upv}
for (a,b),r in roots.items():
    print(a,b, simplify(vals[a]*vals[b]-k**2-r**2)==0)
print('u*up - k^2 - ((d1+d2)/2)^2 with X=(3k^2-1)/2:', simplify((X**2+4*k**2-k**2-(3*k**2+1)**2/4).subs(X,(3*k**2-1)/2)))
fams={'I':[(k**2+9)/10,(9*k**2+1)/10,(8*k**2+2)/5,5*(k**2+1)/2],
      'II':[(k**2+1)/10,(49*k**2+9)/10,(32*k**2+2)/5,5*(9*k**2+1)/2]}
for name,B in fams.items():
    A=[factor(b-k) for b in B]; print(name,'a_i =',A)
    for i in range(4):
        for j in range(i+1,4):
            print('   ',i,j,factor(expand(B[i]*B[j]-k**2)))
def isq(n): return n>=0 and isqrt(n)**2==n
bad=[]
for kk in range(11,5001,2):
    if kk%5==0: continue
    B=[int(x.subs(k,kk)) for x in fams['I' if kk%5 in (1,4) else 'II']]
    a=[b-kk for b in B]
    ok=len(set(a))==4 and min(a)>=1 and all(isq(a[i]*a[j]+kk*(a[i]+a[j])) for i in range(4) for j in range(i+1,4))
    if not ok: bad.append(kk)
print('failures for odd 11<=k<=5000, 5∤k:',bad)
