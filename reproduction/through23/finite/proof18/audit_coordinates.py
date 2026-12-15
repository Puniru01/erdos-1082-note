"""Second geometry check: orthogonal projections, not the Gram-basis solver.
Retest finite candidates by direct five-subset enumeration.
The polynomial descriptor routine also serves audit_curves.py.
"""
from pathlib import Path
from itertools import product, combinations
from collections import Counter
from functools import lru_cache
from time import monotonic
import json, gzip
from algebra import Poly, table, deserialize, pats

def inv(x,f):
    g,a,_=x.xgcd(f)
    assert g==1 and (x*a)%f==1
    return a%f

def descriptors(D,L,limit,f=None):
    """On base ij use u=2 sqrt(U) x, v=2 sqrt(U) y.
    A circle triple fixes u=A, v_k*v=B; v_k^2=H.
    Distances to h then have denominator 4UH.
    """
    n=len(D); r=limit-len(L)
    m=2*r+3
    assert r>=0 and m<=n
    old=list(product(L,repeat=3))
    for i,j,k in combinations(range(n),3):
        U=D[i][j]
        V=D[i][k]
        W=U+V-D[j][k]
        H=4*U*V-W*W
        K=4*U*H
        # The circumcentre has u=U and is equidistant from i,k.
        A=U
        B=2*U*V-A*W
        cases=[(A,B,A*A*H+B*B,H-H)]
        if k<m:
            for a,b,c in old:
                A=U+a-b
                B=2*U*(a+V-c)-A*W
                E=(4*U*a-A*A)*H-B*B
                if f is None or not E%f:
                    cases.append((A,B,K*a,E))
        X=[U+d-e for d,e in zip(D[i],D[j])]
        Y=[2*U*(V+d-e)-W*x for d,e,x in zip(D[i],D[k],X)]
        for A,B,R0,E in cases:
            R=[R0+K*d-2*A*H*x-2*B*y for d,x,y in zip(D[i],X,Y)]
            yield E,K,R

def key(m):
    return tuple(v.coeffs() for v in m)

def orth(D):
    U=D[0][1]
    V=D[0][2]
    W=U+V-D[1][2]
    H=4*U*V-W*W
    def xy(d):
        x=d[0]-d[1]+U
        return x,2*U*(d[0]-d[2]+V)-x*W
    return U,H,xy

def candidates(D,L,limit,f):
    rows={}
    n=len(D)
    allowed={tuple(v.coeffs()) for v in L}
    @lru_cache(300)
    def invert(k):
        return inv(Poly(list(k)),f)
    for E,K,R in descriptors(D,L,limit,f):
        e=invert(tuple((K%f).coeffs()))
        d=[(v*e)%f for v in R]
        if not all(d):continue
        colors=allowed|{tuple(v.coeffs()) for v in d}
        if len(colors)>limit:continue
        rows[tuple(tuple(v.coeffs()) for v in d)]=d
    # Reject collinear placements by signed area in the orthogonal frame.
    U,H,xy=orth(D)
    fixed=[xy(r) for r in D]
    def feasible(d):
        x,y=xy(d)
        for (a,b),(c,e) in combinations(fixed,2):
            if not ((a-x)*(e-y)-(c-x)*(b-y))%f:return False
        return True
    return [d for d in rows.values() if feasible(d)]

def completions(D,C,f,s=12):
    n=len(D);m=n+len(C)
    U,H,xy=orth(D)
    points=[xy(d) for d in D+C]
    E=inv(4*U*H,f)
    Q=[[Poly([]) for i in range(m)] for j in range(m)]
    for i,j in combinations(range(m),2):
        x,y=points[i];a,b=points[j]
        d=(E*(H*(x-a)**2+(y-b)**2))%f
        assert d
        if i<n:assert d==(D+C)[j][i]
        Q[i][j]=Q[j][i]=d
    I=[list(map(lambda x:tuple(x.coeffs()),row)) for row in Q]
    @lru_cache(None)
    def collinear(i,j,k):
        a,b=points[i];c,d=points[j];e,g=points[k]
        return not ((a-c)*(g-d)-(b-d)*(e-c))%f
    K=list(range(n))
    A={I[i][j] for i,j in combinations(K,2)}
    for t in combinations(range(n,m),s-n):
        B=A|{I[i][j] for i in t for j in K}|{I[i][j] for i,j in combinations(t,2)}
        if len(B)>7:continue
        P=K+list(t)
        if any(collinear(i,j,k) for i,j,k in combinations(P,3)):continue
        yield [[Q[i][j] for j in P] for i in P],[Poly(list(v)) for v in sorted(B)]

def audit(p,f,X):
    D=table(p,X)
    C=candidates(D,X,7,f)
    row=[len(C),0,0]
    if len(C)>=5:
        for S,L in completions(D,C,f):
            row[1]+=1
            row[2]=max(row[2],len(candidates(S,L,8,f)))
    return row

def main():
    if not __debug__:raise SystemExit("Run without -O")
    P=pats()
    t=monotonic()
    record=json.loads(gzip.decompress(Path(__file__).with_name("cases.json.gz").read_bytes()))
    for k in ('rigid','curves'):
        hits=Counter()
        for j,text in enumerate(record[k]):
            i=int(text)
            fields=record[k][text]
            if k=='curves':fields=fields['cases']
            for h,(data,row) in enumerate(fields):
                f,X=deserialize(data)
                if len(X)<5:continue
                found=audit(P[i],f,X)
                assert row==found,(i,h,row,found)
                hits['total']+=1
                hits['12-sets']+=found[1]
                hits['max extra']=max(hits['max extra'],found[2])
            if j%100==99:print(k,j+1,dict(hits),"%.1fs"%(monotonic()-t),flush=True)
        print(k,"passed",dict(hits),"%.1fs"%(monotonic()-t),flush=True)
if __name__=="__main__":main()
