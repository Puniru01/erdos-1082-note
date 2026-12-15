"""Explore elimination quality for retained six-point seeds."""
from extend14 import A, Counter, ROOT, gzip,json,sys,time,combinations
sys.path.insert(0,str(ROOT.parent/"upstream7"))
from saturate import gram

def sat(N,q,tri):
    Z=A.Z
    x,X,M,_,idx2,idx1=A.init(q)
    while N.ncols():
        r=N.ncols(); vals=N.tolist()
        if not all(any(vals[i]) for i in range(q)):return Z(N.nrows(),0)
        Y=[Z([vals[t] for t in row]) for row in idx2]
        T=[Z([vals[t] for t in row]) for row in idx1]
        def H(i,j,k):
            pair=lambda a,b:T[M[2][tuple(sorted((a,b)))]]
            return 2*(pair(i,j)+pair(j,k)+pair(k,i))-pair(i,i)-pair(j,j)-pair(k,k)
        cond=[]
        for E,sources in [(T[0],T)]+[(v,Y) for v in Y]+[(u-v,Y) for u,v in combinations(Y,2)]+[(H(*t),T) for t in tri]:
            if not E:return Z(N.nrows(),0)
            L=A.kernel(E.transpose(),False).transpose()
            if L.nrows():
                for V in sources:
                    W=L*V
                    if W:cond.append(W)
        if not cond:return N
        K=A.kernel(A.rowstack(cond))
        assert K.ncols()<r
        N=A.normalize(N*K)
    return N

def inspect(p):
    q=max(p)+1
    N,tri=gram(p,6)
    N=sat(N,q,tri)
    r=N.ncols()
    if not r:return q,'zero',r
    F=A.cubic_lifts(p,N)
    if F is None:return q,'curve',r
    if F is False:return q,'failed',r
    return q,'finite',r

if __name__=="__main__":
    t=time.monotonic()
    H=Counter()
    stop=int(sys.argv[1])
    for j,w in enumerate(open('../tmp/survivors6.txt')):
        if j>=stop:break
        H[inspect(tuple(map(int,w.strip())))]+=1
    print(H,"seconds",time.monotonic()-t)
