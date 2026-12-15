"""Exact endpoint analysis for seven- or eight-point diameter configurations."""
from fixed import ROOT,A,time,sys,Counter,combinations,product,json
from make_ends import BASE,table
from class6 import sat,gram
from fans7 import valid
from real import positive
from extension import unique,all_distances,cliques,universe,area
from math import comb

def read(n,k,what='filtered',fresh=False):
    path=BASE/f"end{n}_{k}.{what}"
    for line in path.read_text().splitlines():
        w,c=line.split()
        p=tuple(map(int,w));q=max(p)+1
        assert len(p)==comb(n,2) and set(p)==set(range(q)) and 7<=q<=k
        if not fresh or q==k:yield p,int(c)

def word(p):return ''.join(map(str,p))
def candidates(p,N):
    F=A.cubic_lifts(p,N)
    if F is None or F is False:return None
    return F
def diameter(n,p):
    d=p[n//2-1]
    T=table(n,p,list(range(max(p)+1)))
    assert all(T[i][(i+n//2)%n]==d for i in range(n))
    return d

def ground(n,p,f,L):
    D=valid(n,p,f,L)
    if D is None:return None
    d=diameter(n,p)
    if any(not positive(f,L[d]-r) for j,r in enumerate(L) if j!=d):return None
    return D

def extend(n,p,f,L,H):
    D=ground(n,p,f,L)
    if D is None:return False
    U=universe(D,L,f,9,False)
    H["E",len(U)]+=1
    if len(U)+n<16:return True
    M=all_distances(D,U,f)
    for S,B in cliques(M,n,16,f,9):
        V=universe(S,B,f,10,False)
        H["S",len(B),len(V)]+=1
        if len(V)+16<22:continue
        Q=all_distances(S,V,f)
        assert next(cliques(Q,16,22,f,10),None) is None
    return True

def shape(N,q):
    c=N.ncols()
    X=A.init(q)
    I=A.independent(A.Z(N.tolist()[:q]))
    J=A.independent(A.Z([N.tolist()[i] for i in X[4][0]]))
    return (len(I),len(J),c)

def inspect(n,p,H):
    q=max(p)+1
    D=table(n,p,list(range(q)))
    if any(sum(D[i][k]==D[j][k] for k in range(n) if k!=i and k!=j)>2 for i,j in combinations(range(n),2)):
        return "witness",None
    N,tri=gram(p,n)
    N=sat(N,q,tri)
    if not N.ncols():return "zero",None
    F=candidates(p,N)
    if F is None:return "flex",shape(N,q)
    real=0
    for f,L in F:real+=extend(n,p,f,L,H)
    return ("euclidean" if real else "invalid"),real

def run(n,k):
    gross=Counter();curves=[];H=Counter()
    start=time.monotonic()
    for j,(p,c) in enumerate(read(n,k,fresh=(k==9)),1):
        q=max(p)+1
        status,info=inspect(n,p,H)
        gross[q,status]+=1
        if status=="flex":
            curves.append((word(p),c,info))
            print("flex",n,k,q,word(p),c,*info,flush=True)
        if j%200==0:print("progress",n,k,j,dict(gross),dict(H),round(time.monotonic()-start,1),flush=True)
    print("summary",n,k,dict(gross),dict(H),round(time.monotonic()-start,1),flush=True)
    path=BASE/f"end{n}_{k}.flex"
    data=json.dumps(curves,separators=(',',':')).encode()
    if path.exists():assert path.read_bytes()==data
    else:path.write_bytes(data)

if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O")
    for arg in sys.argv[1:]:
        n,k=map(int,arg)
        run(n,k)
