"""Shared exact continuation for spokes over known and variable palettes."""
from quick_six import *
from quick_six import ARCH
from probe_word import extra_rows
from extension import inverse,good_point
from functools import lru_cache
from itertools import chain

def every_seven(D):
    B=unique(x for i,row in enumerate(D) for x in row[:i])
    if len(B)<7:return False
    masks=[[1<<B.index(D[i][j]) if i!=j else 0 for j in range(len(D))] for i in range(len(D))]
    for I in combinations(range(len(D)),7):
        m=0
        for i,j in combinations(I,2):m|=masks[i][j]
        if m.bit_count()<7:return False
    return True

def full_chain(D,L,f,H,first=9):
    n=len(D)
    if n>=7 and n<=16 and not every_seven(D):return
    if n==22:raise AssertionError(("possible 22-point counterexample",D,L,f))
    target,k=next((a,b) for a,b in ((9,7),(12,8),(16,9),(22,10)) if n<a and a>=first)
    assert len(D)>=2*(k-len(L))+3
    V=universe(D,L,f,k,False)
    H["chain",n,k,len(V)]+=1
    if n+len(V)<target:return
    Q=all_distances(D,V,f)
    for S,B in cliques(Q,n,target,f,k):full_chain(S,B,f,H)

def one_spoke(D,L,f,c):
    n=len(D);q=len(L)
    assert len(c)==n and max(c)<=q
    old=[i for i in range(n) if c[i]<q]
    new=[i for i in range(n) if c[i]==q]
    i,j,k=(old if len(old)>=3 else new)[:3]
    U,V,Z=D[i][j],D[i][k],D[j][k]
    W=U+V-Z
    H=area(U,V,Z)%f
    I=inverse(H,f)
    if len(old)>=3:
        a,b,e=L[c[i]],L[c[j]],L[c[k]]
        A=U+a-b;B=V+a-e
        if (V*A*A+U*B*B-W*A*B-H*a)%f:return None
    else:
        A=U;B=V;a=U*V*Z*I%f
    s=(2*V*A-W*B)*I%f
    t=(2*U*B-W*A)*I%f
    d=[(a+D[i][h]-s*(U+D[i][h]-D[j][h])-t*(V+D[i][h]-D[k][h]))%f for h in range(n)]
    if not all(d) or any(d[v]!=L[c[v]] for v in old):return None
    if new and (d[new[0]] in L or any(d[v]!=d[new[0]] for v in new)):return None
    return d if good_point(d,D,f) else None

def code_table(n,p,c):
    q=max(max(p),max(c))+1
    T=table(n,p,list(range(q)))
    return tuple(T[i][j] if j<n else c[i] for i,j in combinations(range(n+1),2))

def initial_space(n,p,M,c):
    q=max(p)+1;k=max(q,max(c)+1)
    if k==q:return M
    assert k==q+1
    U=lift(M,k,q)
    R=U.tolist()
    return A.Z([row+[int(j==len(R)-1)] for j,row in enumerate(R)])

def triangles(n,p):
    q=max(p)+1
    D=table(n,p,list(range(q)))
    return sorted({tuple(sorted((D[i][j],D[i][k],D[j][k]))) for i,j,k in combinations(range(n),3)})

def append_space(n,p,M,c):
    k=max(max(p),max(c))+1
    a=code_table(n,p,c)
    N=initial_space(n,p,M,c)
    B=extra_rows(n,p,c,k)
    K=A.kernel(B*N)
    if not K.ncols():return a,None
    U=A.normalize(N*K)
    tri=triangles(n+1,a)
    U=quick(U,k,tri)
    if not U.ncols():return a,None
    return a,U

def components(n,p,M):
    if M is None:return []
    F=A.cubic_lifts(p,M)
    if F is not None and F is not False:return F
    U=sat(M,max(p)+1,triangles(n,p))
    if not U.ncols():return []
    F=A.cubic_lifts(p,U)
    return None if F is None or F is False else F

def verify_table(n,p,f,L,H,diam=None):
    D=valid(n,p,f,L)
    if D is None:return
    if diam is not None and any(not positive(f,L[diam]-v) for j,v in enumerate(L) if j!=diam):return
    H["geometry"]+=1
    full_chain(D,L,f,H,12 if diam is not None else 9)
