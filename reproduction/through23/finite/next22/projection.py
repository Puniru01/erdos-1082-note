"""Enlarge the Gram constraints using nonzero linear combinations of chord vectors."""
from rank_ends import *
from itertools import combinations_with_replacement,chain
from functools import lru_cache

@lru_cache(None)
def directions(n,convex):
    """Nonzero vectors with integer coefficients summing to zero.
    Two disjoint noncrossing convex chords have distinct midpoints.
    """
    V=range(n)
    def diff(a,b,c,d):
        return tuple(int(j==a)+int(j==b)-int(j==c)-int(j==d) for j in range(n))
    U=set()
    for a,b in combinations(V,2):U.add(diff(a,a,b,b))
    for I in combinations(V,3):
        for a in I:U.add(diff(a,a,*(v for v in I if v!=a)))
    if convex:
        for a,b,c,d in combinations(V,4):
            U.add(diff(a,b,c,d))
            U.add(diff(a,d,b,c))
    return tuple(sorted(U))

def form(n,p):
    q=max(p)+1
    x=A.init(q)[0]
    D=table(n,p,list(x))
    return [[D[i][0]+D[j][0]-D[i][j] for j in range(1,n)] for i in range(1,n)]

def project(n,p,N,convex=True):
    q=max(p)+1
    x,X,M,I,_,_=A.init(q)
    d=n-1
    g=form(n,p)
    P=N.tolist()[:q]
    dim=N.ncols()
    hl={}
    for b in directions(n,convex):
        C=[[0]*d for _ in range(dim)]
        for j in range(d):
            h=sum(b[i+1]*g[i][j] for i in range(d))
            for e,a in h.to_dict().items():
                row=P[e.index(1)]
                for z,t in enumerate(row):C[z][j]+=a*t
        K=A.kernel(A.Z(C))
        if K.ncols()<2:continue
        Y=[[sum(k[a]*g[a][j] for a in range(d)) for j in range(d)] for k in K.transpose().tolist()]
        for u,v in combinations(Y,2):
            for a,c in combinations(range(d),2):
                w=u[a]*v[c]-u[c]*v[a]
                if w:hl[str(w)]=w
    equations=[]
    for w in hl.values():
        for z in x:
            row=[0]*len(X[3])
            for e,a in (w*z).to_dict().items():row[I[e]]=a
            equations.append(row)
    if not equations:return N
    B=A.Z(equations)*N
    if not B:return N
    K=A.kernel(B)
    assert K.ncols()<dim
    return A.normalize(N*K)

def shrink(n,p,show=False):
    q=max(p)+1
    N,tri=gram(p,n)
    N=sat(N,q,tri)
    if show:print("start",shape(N,q),flush=True)
    while N.ncols():
        r=N.ncols()
        M=project(n,p,N)
        if M.ncols()==r:break
        n0=M.ncols()
        N=sat(M,q,tri)
        if show:print("step",n0,"->",shape(N,q) if N.ncols() else None,flush=True)
    return N,tri

def rows(n,k):
    return [(tuple(map(int,w)),c,tuple(info)) for w,c,info in json.loads((BASE/f"end{n}_{k}.flex").read_bytes())]

def solve_group(n,k):
    start=time.monotonic()
    H=Counter();tot=Counter()
    for j,(p,c,info) in enumerate(rows(n,k)):
        q=max(p)+1
        N,tri=shrink(n,p)
        outcome=None
        if N.ncols():
            F=candidates(p,N)
            if F is None:outcome=shape(N,q)
            else:
                outcome=sum(extend(n,p,f,L,H) for f,L in F)
        tot[q,outcome]+=1
        print(j,word(p),c,info,"to",outcome,round(time.monotonic()-start,1),flush=True)
    print(n,k,dict(tot),dict(H),flush=True)
if __name__=="__main__":
    for s in sys.argv[1:]:solve_group(*map(int,s))
