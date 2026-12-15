"""Finite exact candidate and extension searches in Q[t]/(f)."""
from algebra import Poly, table
from itertools import product, combinations
from functools import lru_cache

def inverse(x,f):
    g,r,s=x.xgcd(f)
    assert g==1
    return r%f

def area(a,b,c):
    return 4*a*b-(a+b-c)**2

def key(x):
    return tuple(x.coeffs())

def good_point(d,D,f):
    return all(d) and all(area(d[i],d[j],D[i][j])%f for i,j in combinations(range(len(D)),2))

def universe(D,L,f,limit=7,force_all=True):
    """N>=2b+3. Return all vectors of a possible single extra point."""
    n=len(D)
    q=len(L)
    b=limit-q
    assert b>=0 and n>=2*b+3
    prefix=n if force_all else 2*b+3
    triples=list(combinations(range(n),3))
    Z=range(n)
    palette=tuple(L)
    found={}
    @lru_cache(None)
    def solved(u,v,z):
        U,V,W=L[u],L[v],L[u]+L[v]-L[z]
        H=area(U,V,L[z])%f
        E=inverse(H,f)
        sol=[]
        for a in L:
            A=[U+a-y for y in L]
            B=[V+a-z for z in L]
            B2=[U*y*y-H*a for y in B]
            for h in A:
                w=W*h
                m=V*h*h
                for j,k in zip(B,B2):
                    if not ((m+k-w*j)%f):
                        sol.append((h,j,a))
        return sol
    for i,j,k in triples:
        U,V,Z0=D[i][j],D[i][k],D[j][k]
        W=U+V-Z0
        H=area(U,V,Z0)%f
        E=inverse(H,f)
        specs=[(U,V,(E*U*V*Z0)%f)]
        if k<prefix:
            specs+=solved(L.index(U),L.index(V),L.index(Z0))
        for A,B,a in specs:
            u=((2*V*A-W*B)*E)%f
            v=((2*U*B-W*A)*E)%f
            d=[]
            news=[]
            for h in Z:
                t=(a+D[i][h]-u*(U+D[i][h]-D[j][h])-v*(V+D[i][h]-D[k][h]))%f
                if not t:break
                if t not in L and t not in news:
                    if len(news)>=b:break
                    news.append(t)
                d.append(t)
            else:
                k0=tuple(map(key,d[:3]))
                assert found.get(k0,d)==d
                found[k0]=d
    return [d for d in found.values() if good_point(d,D,f)]

def all_distances(D,C,f):
    """Exact distances among candidates, with verification back to the input D."""
    U,V,Z=D[0][1],D[0][2],D[1][2]
    W=U+V-Z
    H=area(U,V,Z)%f
    E=inverse(H,f)
    n=len(D)
    r=n+len(C)
    Q=[[Poly([]) for j in range(r)] for i in range(r)]
    coords=[(d[0]+U-d[1],d[0]+V-d[2]) for d in D+C]
    for i,j in combinations(range(r),2):
        A,B=coords[i][0]-coords[j][0],coords[i][1]-coords[j][1]
        z=(E*(V*A*A+U*B*B-W*A*B))%f
        assert z
        if i<n:assert z==(D+C)[j][i]
        Q[i][j]=Q[j][i]=z
    return Q

def unique(vals):
    u=[]
    for x in vals:
        if x not in u:u.append(x)
    return u

def cliques(Q,n,target,f,limit=7):
    """All target-sized subconfigurations extending the given first n points."""
    r=len(Q)
    palette=unique(Q[i][j] for i,j in combinations(range(n),2))
    ext=list(range(n,r))
    @lru_cache(None)
    def valid(a,b,c):
        return bool(area(Q[a][b],Q[b][c],Q[a][c])%f)
    def visit(P,B,Y):
        if len(P)==target:
            yield [[Q[i][j] for j in P] for i in P],B
            return
        for h,v in enumerate(Y):
            if len(P)+len(Y)-h<target:break
            L=unique(B+[Q[v][i] for i in P])
            if len(L)>limit:continue
            if any(not valid(i,j,v) for i,j in combinations(P,2)):continue
            J=P+[v]
            Z=[u for u in Y[h+1:] if len(unique(L+[Q[u][i] for i in J]))<=limit]
            yield from visit(J,L,Z)
    yield from visit(list(range(n)),palette,ext)

def extension_search(D,L,f,smin=12,nmin=17,full=True):
    C=universe(D,L,f,7,full)
    adds=len(C)
    row=[adds,0,0]
    if len(C)+len(D)<smin:return row
    Q=all_distances(D,C,f)
    for S,R in cliques(Q,len(D),smin,f,7):
        row[1]+=1
        extra=universe(S,R,f,8,full)
        row[2]=max(row[2],len(extra))
        if len(extra)+smin>=nmin:
            M=all_distances(S,extra,f)
            X=next(cliques(M,smin,nmin,f,8),None)
            if X is not None:
                print('candidate',f,X,flush=True)
                raise AssertionError("Unresolved candidate")
    return row
