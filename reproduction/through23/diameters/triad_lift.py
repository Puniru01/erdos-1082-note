"""Complete the nine-point 3-fold tables at nine distances.
No assumption on the order of new points or symmetries of the enlarged set.
"""
from fans9_elim import *
from itertools import product,combinations_with_replacement,permutations
from functools import lru_cache
Z=A.Z
def extra(i):
    n=9
    p=list(arrays(n,5))[i]
    q=max(p)+1
    assert q==9
    N,tri=gram(p,n)
    N=sat(N,q,tri)
    r=N.ncols()
    x,XX,M,I,idx2,idx1=A.init(q)
    y=table(n,p,x)
    assert all(y[j][k]==y[(j+3)%n][(k+3)%n] for j in range(n) for k in range(n))
    s=y[0][3]
    vals=N.tolist()
    def form(F):
        vals2=[[0]*N.nrows() for _ in x]
        for e,u in F.to_dict().items():
            ids=idx1[M[2][tuple(j for j,h in enumerate(e) for _ in range(h))]]
            for out,eid in zip(vals2,ids):
                out[eid]+=u
        return Z(vals2)
    C=Counter()
    start=time.monotonic()
    def verify(f,L):
        D=planar(n,p,f,L)
        if not D:return None
        return len(universe(D,L,f,9,False))
    def stop(D,tag):
        C[tag,D.ncols()]+=1
        if not D.ncols():return True
        T=A.cubic_lifts(p,D)
        if T is None or T is False:return False
        for f,L in T:
            w=verify(f,tuple(L))
            C['finite',w]+=1
            assert w is None or w<7,(i,L,w)
        return True
    def more(D,ig,h):
        if h>=len(ig):
            raise AssertionError(('residual',D.ncols()))
        for u in ig[h]:
            U=sat(A.normalize(D*A.kernel(u*D)),q,tri)
            if not stop(U,h+1):more(U,ig,h+1)
    dlist=[1,4,7,2,5,8]
    for ids in combinations_with_replacement(range(q),3):
        if ids[0]==ids[2]:continue  # at most one common centre
        a,b,c=(x[j] for j in ids)
        F=(a+b+c-s)*s-(a*a+b*b+c*c-a*b-b*c-c*a)
        D=sat(A.normalize(N*A.kernel(form(F)*N)),q,tri)
        if stop(D,0):continue
        for ii in sorted(set(permutations(ids))):
            if ii!=min(ii,ii[1:]+ii[:1],ii[2:]+ii[:2]):continue
            A1=[x[j] for j in ii]
            u=sum(A1)
            ig=[]
            for k in dlist:
                t=y[k][(k+3)%9]
                G=s*(u-s+t)+sum((u-3*a)*y[3*j][k] for j,a in enumerate(A1))
                ig.append([form(G-3*s*d) for d in x])
            more(D,ig,0)
    print(i,C,'seconds',round(time.monotonic()-start,3),flush=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit("Enable assertions")
    for i in map(int,sys.argv[1:] or (19,20,21,23)):extra(i)
