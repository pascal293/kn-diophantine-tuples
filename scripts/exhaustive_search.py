"""
Exhaustive search for (k,0)-Diophantine triples and quadruples:
sets {a_i} of positive integers with a_i*a_j + k*(a_i+a_j) a perfect square.

Usage:  python3 exhaustive_search.py K_MIN K_MAX N
        (all elements <= N; prints k, number of triples, number of quadruples,
         the quadruple with the smallest largest element, time in seconds)
Writes  search_K_MIN_K_MAX_N.json  in the current directory.
Used for Table 1, Table 2 and Proposition 4.11 of the paper.
"""
import numpy as np, sys, json, time
def search(k,N):
    adj=[None]*(N+1)
    for x in range(1,N+1):
        y=np.arange(x+1,N+1,dtype=np.int64)
        v=x*y+k*(x+y)
        r=np.rint(np.sqrt(v.astype(np.float64))).astype(np.int64)
        adj[x]=set(y[r*r==v].tolist())
    adj[0]=set()
    tri=0; quads=[]
    for x in range(1,N+1):
        Ax=adj[x]
        for y in Ax:
            c=Ax&adj[y]; tri+=len(c)
            for z in c:
                for w in c&adj[z]:
                    quads.append((x,y,z,w))
    return tri,quads
lo,hi,N=map(int,sys.argv[1:4])
res={}
for k in range(lo,hi+1):
    t0=time.time(); t,q=search(k,N)
    res[k]={'triples':t,'quads':sorted(q,key=lambda s:(s[3],s))}
    print(k,t,len(q),res[k]['quads'][:1],round(time.time()-t0,1),flush=True)
json.dump(res,open(f'search_{lo}_{hi}_{N}.json','w'))
