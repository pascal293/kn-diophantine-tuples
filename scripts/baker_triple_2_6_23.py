"""
Non-extendability of the (3,0)-triple {2,6,23}  <=>  D(-9)-triple {5,9,26}.
Extension D: 5D-9=x^2, 9D-9=9Y^2 (D=Y^2+1), 26D-9=z^2
 => x^2-5Y^2=-4  (Y = F_n, n odd)   and   z^2-26Y^2=17.

Theorem 4.20 of the paper: Nagell bound, Matveev (BMS06, Thm 9.4), Dujella-Petho
reduction (Lemma 5a of DP98), final direct check.
Usage:  python3 baker_triple_2_6_23.py
"""
from math import isqrt
import sympy as sp
import mpmath as mp
mp.mp.dps = 120

# ---------- 1. fundamental solutions of z^2-26Y^2=17 (Nagell bound) ----------
z1,y1 = 51,10                      # fundamental solution of z^2-26y^2=1
assert z1*z1-26*y1*y1==1
Ybound = y1*mp.sqrt(mp.mpf(17)/(2*(z1+1)))
fund=[(isqrt(17+26*Y*Y),Y) for Y in range(0,int(Ybound)+1) if isqrt(17+26*Y*Y)**2==17+26*Y*Y]
print("Nagell bound Y0 <=",mp.nstr(Ybound,6)," fundamental solutions:",fund)

# ---------- 2. exact heights ----------
x=sp.symbols('x')
s5,s26=sp.sqrt(5),sp.sqrt(26)
eta = 51+10*s26
phi = (1+s5)/2
def height(alpha):
    mpoly = sp.Poly(sp.minimal_polynomial(alpha,x),x)
    d = mpoly.degree(); lc = abs(mpoly.LC())
    roots = sp.Poly(mpoly,x).nroots(n=60)
    M = lc*sp.prod([max(1,abs(r)) for r in roots])
    return mp.log(mp.mpf(str(sp.N(M,60))))/d, mpoly
results={}
for gname,gam in [('11+2sqrt26',11+2*s26),('11-2sqrt26',11-2*s26)]:
    alpha3 = gam*s5/(2*s26)
    h1,p1=height(eta); h2,p2=height(phi); h3,p3=height(alpha3)
    print(f"\nclass gamma={gname}: minpoly(alpha3) = {p3.as_expr()}")
    print("  h(eta)=%s h(phi)=%s h(alpha3)=%s"%(mp.nstr(h1,8),mp.nstr(h2,8),mp.nstr(h3,8)))
    # ---------- 3. Matveev (Bugeaud-Mignotte-Siksek form), real case, t=3 logs, D=[Q(sqrt5,sqrt26):Q]=4 ----------
    D=4; t=3
    la1=mp.log(mp.mpf(str(sp.N(eta,80)))); la2=mp.log(mp.mpf(str(sp.N(phi,80)))); la3=mp.log(abs(mp.mpf(str(sp.N(alpha3,80)))))
    A1=max(D*h1,abs(la1),mp.mpf('0.16')); A2=max(D*h2,abs(la2),mp.mpf('0.16')); A3=max(D*h3,abs(la3),mp.mpf('0.16'))
    Cm = mp.mpf('1.4')*mp.mpf(30)**(t+3)*mp.mpf(t)**mp.mpf('4.5')*D**2*(1+mp.log(D))*A1*A2*A3
    # 0 < Lambda = m log eta - n log phi + log alpha3 < c phi^{-2n}, c = sqrt5*(1/sqrt5 + 17*sqrt5/104)
    c = mp.sqrt(5)*(1/mp.sqrt(5)+17*mp.sqrt(5)/104)
    # B = max(m,n) = n  (since eta^m < phi^n * const -> m < n). log Lambda > -Cm(1+log n)
    # => 2n log phi - log c < Cm (1 + log n)
    n=mp.mpf(10)
    for _ in range(200): n = (Cm*(1+mp.log(n))+mp.log(c))/(2*la2)
    nB = int(mp.ceil(n))
    print("  c=%s  Matveev constant=%s  => n < %s"%(mp.nstr(c,6),mp.nstr(Cm,6),mp.nstr(mp.mpf(nB),6)))
    results[gname]=(la1,la2,la3,c,nB)

# ---------- 4. Dujella-Petho reduction ----------
def reduce_once(kappa, mu, A, B, M):
    # continued fraction convergents of kappa
    a=[];xk=kappa
    p0,q0,p1,q1=0,1,1,0
    while True:
        ai=int(mp.floor(xk)); a.append(ai)
        p0,q0,p1,q1=p1,q1,ai*p1+p0,ai*q1+q0
        if q1>6*M:
            eps = abs(mu*q1 - mp.nint(mu*q1)) - M*abs(kappa*q1-mp.nint(kappa*q1))
            if eps>0:
                return int(mp.floor(mp.log(A*q1/eps)/mp.log(B))), q1, eps
        xk = 1/(xk-ai)
        if q1 > mp.mpf(10)**100: raise RuntimeError("no suitable convergent")
for gname,(la1,la2,la3,c,nB) in results.items():
    # |n*kappa - m + mu| < A*B^{-n}, kappa=log phi/log eta, mu=-log alpha3/log eta, A=c/log eta, B=phi^2
    kappa=la2/la1; mu=-la3/la1; A=c/la1; B=mp.exp(2*la2)
    M=nB; it=0
    while True:
        newM,q,eps=reduce_once(kappa,mu,A,B,M); it+=1
        print(f"  [{gname}] reduction {it}: M={M} -> n <= {newM}   (q~10^{len(str(q))-1}, eps={mp.nstr(eps,4)})")
        if newM>=M or it>5: break
        M=newM
    results[gname]=results[gname]+(M,)

# ---------- 5. direct check below the reduced bound ----------
Nmax=max(r[-1] for r in results.values())
F=[0,1]
while len(F)<=Nmax+5: F.append(F[-1]+F[-2])
sols=[(n,F[n]) for n in range(1,Nmax+3,2) if isqrt(26*F[n]**2+17)**2==26*F[n]**2+17]
print("\nodd n <= %d with 26F_n^2+17 a square:"%(Nmax+2), sols, " -> D = F_n^2+1 =",[f*f+1 for _,f in sols])
