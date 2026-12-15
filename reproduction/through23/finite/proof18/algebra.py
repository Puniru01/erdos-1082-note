"""Polynomial elimination for the 4,667 seven-point patterns of Amit and Claude.
The input L7.json is pinned by SHA-256. No claims about reality, only a covering list.
"""
from itertools import combinations, combinations_with_replacement, chain
from functools import lru_cache
from pathlib import Path
from flint import fmpz_mat as Z, fmpz_mpoly_ctx
from flint import fmpq_mat as Q, fmpq_poly as Poly
from math import gcd
import json, hashlib

if not __debug__:
    raise SystemExit("Assertions are required. Disable -O, -OO and PYTHONOPTIMIZE.")

def pats():
    data=Path(__file__).with_name("L7.json").read_bytes()
    assert hashlib.sha256(data).hexdigest()=="20c9ee087b99a82c3ddf145f62c31afb78ffa96cd09128c26c419996574acb6c"
    blob=b"blob "+str(len(data)).encode()+bytes([0])+data
    assert hashlib.sha1(blob).hexdigest()=="ab9db2a15ace697740f3dee3af1516301d498f41"
    p=json.loads(data)["patterns"]
    assert len(p)==4667
    assert all(len(x)==21 and x[0]==0 and set(x)==set(range(max(x)+1)) and 2<=max(x)<=5 for x in p)
    return p

@lru_cache(None)
def init(q):
    x=fmpz_mpoly_ctx.get([f"x{i}" for i in range(q)]).gens()
    X=[list(combinations_with_replacement(range(q),i)) for i in range(4)]
    M=[{m:j for j,m in enumerate(L)} for L in X]
    exps={tuple(m.count(j) for j in range(q)):i for i,m in enumerate(X[3])}
    idx2=[[M[3][tuple(sorted(m+(i,)))] for m in X[2]] for i in range(q)]
    idx1=[[M[3][tuple(sorted(m+(i,)))] for i in range(q)] for m in X[2]]
    return x,X,M,exps,idx2,idx1

def kernel(A,complete=True):
    """A complete kernel is needed when passing to a smaller search space.
    For left relations in reduce_space, any kernel vectors suffice."""
    U,r=A.nullspace()
    B=Z(U.nrows(),r,[U[i,j] for i in range(U.nrows()) for j in range(r)])
    assert not A*B
    if complete:
        assert B.rank()==r and A.rank()+r==A.ncols()
    return B

def rowstack(D):
    if not D: raise ValueError
    return Z(sum(A.nrows() for A in D),D[0].ncols(),[x for A in D for x in A])

def minor_space(p):
    """All 3 x 3 minors, taking only one representative of a transpose pair."""
    q=max(p)+1
    x,X,M,exps,_,_=init(q)
    d=[[0]*7 for i in range(7)]
    for (i,j),c in zip(combinations(range(7),2),p):
        d[i][j]=d[j][i]=x[c]
    G=[[d[i][0]+d[j][0]-d[i][j] for i in range(1,7)] for j in range(1,7)]
    rows=list(combinations(range(6),3))
    F=Z(210,len(X[3]))
    for l,((a,b,c),(i,j,k)) in enumerate(combinations_with_replacement(rows,2)):
        A,B,C=G[a],G[b],G[c]
        v=A[i]*(B[j]*C[k]-B[k]*C[j])+A[j]*(B[k]*C[i]-B[i]*C[k])+A[k]*(B[i]*C[j]-B[j]*C[i])
        for e,u in v.to_dict().items(): F[l,exps[e]]=u
    return kernel(F)

def triangles(p):
    d=[[0]*7 for i in range(7)]
    for (i,j),c in zip(combinations(range(7),2),p): d[i][j]=d[j][i]=c
    return sorted({tuple(sorted((d[i][j],d[j][k],d[i][k]))) for i,j,k in combinations(range(7),3)})

def normalize(N):
    b=N.tolist()
    c=gcd(*(int(j) for i in b for j in i))
    if c>1: N=Z(N.nrows(),N.ncols(),[v//c for i in b for v in i])
    return N

def reduce_space(p,N):
    """If L(x) is nonzero at all true solutions, the projected vector
    L(x) m_d(x) in col(E) implies all multiples x^I m_d(x) lie in col(E).
    Intersect these necessary linear conditions, repeating to a fixed point.
    """
    q=max(p)+1
    x,X,M,_,idx2,idx1=init(q)
    tris=triangles(p)
    while N.ncols():
        r=N.ncols()
        vals=N.tolist()
        if not any(vals[0]):return Z(N.nrows(),0)
        Y=[Z([vals[t] for t in row]) for row in idx2]
        T=[Z([vals[t] for t in row]) for row in idx1]
        def H(i,j,k):
            pair=lambda i,j:T[M[2][tuple(sorted((i,j)))]]
            return 2*(pair(i,j)+pair(j,k)+pair(i,k))-pair(i,i)-pair(j,j)-pair(k,k)
        cond=[]
        for E,sources in [(T[0],T)]+[(H(i,j,k),T) for i,j,k in tris]+[(v,Y) for v in Y]+[(u-v,Y) for u,v in combinations(Y,2)]:
            if not E:return Z(N.nrows(),0)
            L=kernel(E.transpose(),False).transpose()
            if L.nrows():
                for V in sources:
                    W=L*V
                    if W:cond.append(W)
        if not cond:return normalize(N)
        K=kernel(rowstack(cond))
        assert K.ncols()<r
        N=normalize(N*K)
    return N

def independent(A):
    """Index a maximal linearly independent set of rows."""
    R,d,r=A.transpose().rref()
    return [next(j for j in range(A.nrows()) if R[i,j]) for i in range(r)]

def cubic_lifts(p,N):
    """For a solution x with x0=1, m3(x)=N a and T_j a=x_j a.
    Choose a cyclic row vector to recover all x_j from a single eigenvalue.
    None means the first multiplication map is not injective.
    False means the finite elimination failed, which must abort the run.
    """
    q=max(p)+1
    _,_,_,_,idx2,_=init(q)
    r=N.ncols()
    n=N.tolist()
    U=independent(Z([n[t] for t in idx2[0]]))
    if len(U)<r:return None
    W=[Q([n[row[i]] for i in U]) for row in idx2]
    B=W[0].inv()
    assert B*W[0]==Q(Z(r,r,[int(i==j) for i in range(r) for j in range(r)]))
    v0=Q([n[0]])
    T=[B*A for A in W]
    for weights in chain(([int(i==j) for i in range(q)] for j in range(1,q)),([i**d for i in range(q)] for d in range(1,15))):
        M=sum((a*b for a,b in zip(weights,T) if a),Q(r,r))
        V=[v0]
        for i in range(1,r):
            V.append(V[-1]*M)
        A=Q([v.entries() for v in V])
        if A.rank()!=r:continue
        B=Q(n[:q])*A.inv()
        assert B*A==Q(n[:q])
        X=[Poly(row) for row in B.tolist()]
        assert X[0]==1
        cp=M.charpoly()
        c,fac=cp.factor()
        y=Poly([c])
        for f,e in fac:y*=f**e
        assert y==cp
        return [(f,[x%f for x in X]) for f,e in fac]
    return False

def is_valid(p,f,X):
    if any(not v for v in X) or any(a==b for a,b in combinations(X,2)):return False
    if any(not ((4*X[i]*X[j]-(X[i]+X[j]-X[k])**2)%f) for i,j,k in triangles(p)):return False
    D=table(p,X)
    u,v,w=D[0][1],D[0][2],D[0][1]+D[0][2]-D[1][2]
    H=(4*u*v-w*w)%f
    a=[D[i][0]+u-D[i][1] for i in range(7)]
    b=[D[i][0]+v-D[i][2] for i in range(7)]
    for i,j in combinations(range(7),2):
        A=a[i]-a[j]
        B=b[i]-b[j]
        if (v*A*A+u*B*B-w*A*B-H*D[i][j])%f:return False
    return True

def table(p,X):
    d=[[X[0]-X[0] for j in range(7)] for i in range(7)]
    for (i,j),c in zip(combinations(range(7),2),p):d[i][j]=d[j][i]=X[c]
    return d

def serialize(f,X):
    return [[str(v) for v in f.coeffs()],[[str(v) for v in x.coeffs()] for x in X]]

def deserialize(a):
    from flint import fmpq
    p=lambda u:Poly([fmpq(v) for v in u])
    return p(a[0]),[p(v) for v in a[1]]

def cleanbasis(N):
    R,d,r=N.transpose().rref()
    A=[]
    for row in R.tolist()[:r]:
        c=gcd(*map(int,row))
        A.append([x//c for x in row])
    B=Z(A)
    assert B.rank()==r==N.rank()==rowstack([B,N.transpose()]).rank()
    return B.transpose()
