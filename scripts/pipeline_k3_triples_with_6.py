"""
Non-extendability of every (3,0)-triple {6,a,c} with a<c<=X.
Shifted: {9, A, C}, A=a+3=t1^2+1, C=c+3=t2^2+1. Extension D=Y^2+1 (Y>=2) with
   x^2 - A Y^2 = A-9 ,   z^2 - C Y^2 = C-9.
For each class pair: linear form in 3 logs, Matveev (BMS06 Thm 9.4), Dujella-Petho reduction,
then exhaustive check below the reduced bound.

Theorem 4.21 of the paper (the 102 triples with c <= 10^4).
Usage:  python3 pipeline_k3_triples_with_6.py X      (e.g. X = 10000)
Writes results_X<X>.json. treat_triple(a, c, k) also works for other k when the
triple contains k^2 - k (e.g. k = 7: treat_triple(10, 115, k=7) recovers 318).
"""
import sys, json
from math import isqrt
import mpmath as mp
mp.mp.dps = 110

def isq(n): return n>=0 and isqrt(n)**2==n

def fund_unit(A):
    # smallest (u,v) with u^2-Av^2=1, via continued fraction of sqrt(A)
    a0=isqrt(A); m,d,a=0,1,a0; p0,p1=1,a0; q0,q1=0,1
    while p1*p1-A*q1*q1!=1:
        m=d*a-m; d=(A-m*m)//d; a=(a0+m)//d
        p0,p1=p1,a*p1+p0; q0,q1=q1,a*q1+q0
    return p1,q1

def fundamental_solutions(A,N,u1,v1):
    if N>0: ymax=mp.floor(v1*mp.sqrt(mp.mpf(N)/(2*(u1+1))))
    else:   ymax=mp.floor(v1*mp.sqrt(mp.mpf(-N)/(2*(u1-1))))
    sols=[]
    for y in range(0,int(ymax)+1):
        r=N+A*y*y
        if isq(r): sols.append((isqrt(r),y))
    # classes: s1*x0 + s2*y0*sqrt(A) taken positive
    G=set()
    for x0,y0 in sols:
        for sx in (1,-1):
            for sy in (1,-1):
                x,y=sx*x0,sy*y0
                if x+y*mp.sqrt(A)>0: G.add((x,y))
    return sols, sorted(G)

def Yvalues(A,G,u1,v1,mmin,mmax):
    out={}
    for (x0,y0) in G:
        # m>=0
        x,y=x0,y0
        for m in range(0,mmax+1):
            if y>0: out.setdefault(y,[]).append(((x0,y0),m))
            x,y=x*u1+A*y*v1, x*v1+y*u1
        x,y=x0,y0
        for m in range(-1,mmin-1,-1):
            x,y=x*u1-A*y*v1, -x*v1+y*u1
            if y>0: out.setdefault(y,[]).append(((x0,y0),m))
    return out

def hgam(x0,y0,A,N):
    g=mp.mpf(x0)+y0*mp.sqrt(A); gc=mp.mpf(x0)-y0*mp.sqrt(A)
    if y0==0: return mp.log(max(1,abs(g)))  # rational integer
    return (mp.log(max(1,abs(g)))+mp.log(max(1,abs(gc))))/2

def DP_reduce(kappa,mu,Aconst,Bbase,M,maxtries=60):
    xk=kappa; p0,q0,p1,q1=0,1,1,0; tries=0
    while True:
        ai=int(mp.floor(xk)); p0,q0,p1,q1=p1,q1,ai*p1+p0,ai*q1+q0
        if q1>6*M:
            eps=abs(mu*q1-mp.nint(mu*q1))-M*abs(kappa*q1-mp.nint(kappa*q1))
            if eps>0: return int(mp.floor(mp.log(Aconst*q1/eps)/mp.log(Bbase)))
            tries+=1
            if tries>maxtries: return None
        xk=1/(xk-ai)

def treat_triple(a,c,k=3,log=print):
    A,C=a+k,c+k
    NA,NC=A-k*k,C-k*k
    uA,vA=fund_unit(A); uC,vC=fund_unit(C)
    etaA=mp.mpf(uA)+vA*mp.sqrt(A); etaC=mp.mpf(uC)+vC*mp.sqrt(C)
    # label so that log eta1 <= log eta2  (m = exponent of eta1 is the larger one)
    E=[(A,NA,uA,vA,etaA),(C,NC,uC,vC,etaC)]
    E.sort(key=lambda e:e[4])
    (A1,N1,u1,v1,eta1),(A2,N2,u2,v2,eta2)=E
    s1,G1=fundamental_solutions(A1,N1,u1,v1); s2,G2=fundamental_solutions(A2,N2,u2,v2)
    deg2 = isq(A1*A2)
    l1,l2=mp.log(eta1),mp.log(eta2)
    kap0=mp.mpf(abs(N1))/(4*A1)+mp.mpf(abs(N2))/(4*A2)
    # P,Q >= Y/2 and |P-Y|<=|N1|/(4A1 P), |Q-Y|<=|N2|/(4A2 Q)  =>  Y-beta/Y <= P,Q <= Y+beta/Y
    beta=max(mp.mpf(abs(N1))/(2*A1),mp.mpf(abs(N2))/(2*A2))
    Y0=max(3,int(mp.ceil(mp.sqrt(4*beta)))+1)
    rho0=(Y0**2-beta)/(Y0**2+beta)          # min(P,Q) >= rho0*P  for Y>=Y0
    assert rho0>0
    Mfinal=0; notes=[]
    D=2 if deg2 else 4; t=3
    for g1 in G1:
        for g2 in G2:
            gam1=g1[0]+g1[1]*mp.sqrt(A1); gam2=g2[0]+g2[1]*mp.sqrt(A2)
            alpha3=gam1*mp.sqrt(A2)/(gam2*mp.sqrt(A1))
            la3=mp.log(alpha3)
            cL=4*kap0*A1/(rho0**2*gam1**2)       # |Lambda| <= kap0/min(P,Q)^2 < cL*eta1^{-2m}  (Y>=Y0)
            if deg2:
                # Q(sqrt A1) = Q(sqrt A2): the two units are multiplicatively dependent and the
                # three-log argument below does not apply. This case never occurs for c <= 10^4.
                raise NotImplementedError(f'degree-2 case for (a,c)=({a},{c}) not handled')
            h1=l1/2; h2=l2/2
            h3=hgam(*g1,A1,N1)+hgam(*g2,A2,N2)+mp.log(A1)/2+mp.log(A2)/2   # upper bound
            Am1=max(D*h1,l1,mp.mpf('0.16')); Am2=max(D*h2,l2,mp.mpf('0.16')); Am3=max(D*h3,abs(la3),mp.mpf('0.16'))
            Cm=mp.mpf('1.4')*mp.mpf(30)**(t+3)*mp.mpf(t)**mp.mpf('4.5')*D**2*(1+mp.log(D))*Am1*Am2*Am3
            s=int(mp.ceil((abs(la3)+1)/l2))+1          # n <= m + s
            m=mp.mpf(10)
            for _ in range(300): m=(Cm*(1+mp.log(m+s))+mp.log(cL))/(2*l1)
            M=int(mp.ceil(m))
            kappa=l1/l2; mu=la3/l2; Ac=cL/l2; Bb=eta1**2
            it=0
            while True:
                newM=DP_reduce(kappa,mu,Ac,Bb,M); it+=1
                if newM is None: notes.append(f'DP failed g1={g1} g2={g2} M={M}'); break
                if newM>=M or it>8: break
                M=newM
            Mfinal=max(Mfinal,M)
    # exhaustive check: all Y from equation 1 with exponent in [-3, Mfinal+2]
    Ys=Yvalues(A1,G1,u1,v1,-3,Mfinal+2)
    for Y in range(1,Y0+1): Ys.setdefault(Y,[])   # small Y checked directly
    ext=[Y*Y+1-k for Y in Ys if Y*Y+1>=k+1 and isq(A2*(Y*Y+1)-k*k) and isq(A1*(Y*Y+1)-k*k) and (Y*Y+1) not in (k*k,A,C)]
    return dict(Y0=Y0,a=a,c=c,A=A,C=C,classes=(len(G1),len(G2)),Mfinal=Mfinal,extensions=ext,notes=notes,deg2=deg2)

if __name__=="__main__":
    X=int(sys.argv[1])
    S=[a for a in range(1,X+1) if isq(6*a+3*(a+6))]
    T=[(a,c) for i,a in enumerate(S) for c in S[i+1:] if isq(a*c+3*(a+c))]
    res=[]
    for a,c in T:
        r=treat_triple(a,c); res.append(r)
        print(r['a'],r['c'],'classes',r['classes'],'Mred',r['Mfinal'],'ext',r['extensions'],r['notes'][:2],flush=True)
    json.dump(res,open(f'results_X{X}.json','w'),default=str)
    print('TRIPLES',len(res),' with extensions:',[ (r['a'],r['c'],r['extensions']) for r in res if r['extensions']],
          ' issues:',[(r['a'],r['c'],r['notes']) for r in res if r['notes']])
