"""Exact necessary projection conditions for five-, six- and seven-point patterns."""
from pathlib import Path
import sys, time
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'proof18'))
from algebra import Z, init, normalize, rowstack, kernel
from itertools import combinations, combinations_with_replacement
from functools import lru_cache
from collections import Counter

def cols(A):
    U,r=A.nullspace()
    return Z(U.nrows(),r,[U[i,j] for i in range(U.nrows()) for j in range(r)])
def gram(p,n):
    q=max(p)+1
    x,X,M,I,idx2,idx1=init(q)
    d=[[-1]*n for _ in range(n)]
    for (i,j),c in zip(combinations(range(n),2),p):
        d[i][j]=d[j][i]=c
    tri=sorted({tuple(sorted((d[i][j],d[j][k],d[k][i]))) for i,j,k in combinations(range(n),3)})
    G=[[x[d[i][0]]+x[d[j][0]]-(x[d[i][j]] if i!=j else 0) for i in range(1,n)] for j in range(1,n)]
    rows=list(combinations(range(n-1),3))
    F=Z(len(rows)*(len(rows)+1)//2,len(X[3]))
    for l,((a,b,c),(i,j,k)) in enumerate(combinations_with_replacement(rows,2)):
        A,B,C=G[a],G[b],G[c]
        v=A[i]*(B[j]*C[k]-B[k]*C[j])+A[j]*(B[k]*C[i]-B[i]*C[k])+A[k]*(B[i]*C[j]-B[j]*C[i])
        for e,u in v.to_dict().items():F[l,I[e]]=u
    return kernel(F),tri
def sat(N,q,tri):
    x,X,M,_,idx2,idx1=init(q)
    while N.ncols():
        r=N.ncols(); vals=N.tolist()
        if not all(any(vals[i]) for i in range(q)):return 0
        Y=[Z([vals[t] for t in row]) for row in idx2]
        T=[Z([vals[t] for t in row]) for row in idx1]
        def H(i,j,k):
            pair=lambda a,b:T[M[2][tuple(sorted((a,b)))]]
            return 2*(pair(i,j)+pair(j,k)+pair(k,i))-pair(i,i)-pair(j,j)-pair(k,k)
        cond=[]
        for E,sources in [(v,Y) for v in Y]+[(u-v,Y) for u,v in combinations(Y,2)]+[(H(*t),T) for t in tri]:
            if not E:return 0
            L=cols(E.transpose()).transpose()
            if L.nrows():
                for V in sources:
                    W=L*V
                    if W:cond.append(W)
            if len(cond)>=4:
                K=cols(rowstack(cond))
                if not K.ncols():return 0
                if K.ncols()<=r//2:break
        if not cond:return r
        K=cols(rowstack(cond))
        assert K.ncols()<r
        N=normalize(N*K)
    return 0
def main():
    t=time.monotonic()
    counts=Counter()
    n=6
    for j,line in enumerate(open('../tmp/six.txt')):
        if j>=int(sys.argv[1]):break
        p=tuple(map(int,line.strip()))
        N,tri=gram(p,n)
        counts[sat(N,max(p)+1,tri)]+=1
    print(counts,'seconds',time.monotonic()-t)
if __name__=="__main__":main()
