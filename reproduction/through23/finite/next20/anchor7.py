"""Algebraic tests on an endpoint pattern after assigning spokes to a new point."""
from flex7 import *
from functools import lru_cache
from collections import defaultdict

def padded(D,idx,c):
    H=[row[:] for row in D]
    H.append([-1]*len(D))
    for row in H:row.append(-1)
    H[-1][-1]=-1
    for v,b in zip(idx,c):H[v][-1]=H[-1][v]=b
    return H

def block(D,idx,c):
    g=padded(D,idx,c)
    V=tuple(idx)+(len(D),)
    h=V[0];U=V[1:]
    q=7
    x,X,M,I,e2,e1=A.init(q)
    G=[[x[g[i][h]]+x[g[j][h]]-(x[g[i][j]] if i!=j else 0) for i in U] for j in U]
    rows=list(combinations(range(len(U)),3))
    eq=[]
    for a,L in enumerate(rows):
        b0,b1,b2=L;P,Q,R=G[b0],G[b1],G[b2]
        for J in rows[a:]:
            if L[-1]!=len(U)-1 and J[-1]!=len(U)-1:continue
            i,j,k=J
            p=P[i]*(Q[j]*R[k]-Q[k]*R[j])+P[j]*(Q[k]*R[i]-Q[i]*R[k])+P[k]*(Q[i]*R[j]-Q[j]*R[i])
            if p:eq.append(p)
    F=A.Z(len(eq),len(X[3]))
    for i,p in enumerate(eq):
        for e,v in p.to_dict().items():F[i,I[e]]=v
    return F

def equation(N,D,tri,idx,c):
    E=block(D,idx,c)
    K=A.kernel(E*N)
    if not K.ncols():return A.Z(N.nrows(),0)
    B=A.normalize(N*K)
    H=sorted(set(tri)|{tuple(sorted((D[i][j],u,v))) for (i,u),(j,v) in combinations(zip(idx,c),2)})
    return sat(B,7,H)

def state(p,N):
    if not N.ncols():return "zero"
    M=A.init(7)[4][0]
    a=A.Z([N.tolist()[i] for i in M])
    return "rigid" if a.rank()==N.ncols() else "flex"

def colors(n,p):
    D=table(n,p,list(range(7)))
    d=D[0][n//2]
    return [i for i in range(7) if n!=7 or i!=d]

def allowed(D,idx,c):
    if any(all(D[v][i]==u for i,u in zip(idx,c)) for v in range(len(D)) if v not in idx):return False
    for (i,x),(j,y) in combinations(zip(idx,c),2):
        if x==y and sum(D[v][i]==D[v][j] for v in range(len(D)) if v!=i and v!=j)>=2:return False
    for v in range(len(D)):
        if sum(D[v][i]==u for i,u in zip(idx,c) if i!=v)>2:return False
    return True

def sample(n,p,idx,limit):
    D=table(n,p,list(range(7)))
    N,tri=gram(p,n)
    N=A.cleanbasis(sat(N,7,tri))
    H=Counter()
    t=time.monotonic()
    for j,c in enumerate(product(colors(n,p),repeat=len(idx))):
        if j==limit:break
        if not allowed(D,idx,c):continue
        B=equation(N,D,tri,idx,c)
        H[state(p,B),B.ncols()]+=1
    print(word(p),idx,H,round(time.monotonic()-t,2),flush=True)
if __name__=="__main__":
    top=int(sys.argv[1]) if len(sys.argv)>1 else 20
    for n,c,r,p in from_log():
        if c:continue
        sample(n,p,tuple(range(3)),top)
        sample(n,p,tuple(range(4)),top)
