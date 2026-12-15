"""Exact algebra for all remaining six-point <=6-distance seeds."""
from class6 import A,gram,sat,ROOT,Counter,gzip,json,sys,time,combinations
from real import euclidean
from extension import area
import hashlib
from pathlib import Path

def table(p,L):
    D=[[A.Poly([]) for i in range(6)] for j in range(6)]
    for (i,j),c in zip(combinations(range(6),2),p):D[i][j]=D[j][i]=L[c]
    return D

def valid(p,f,L):
    if not all(L) or any(a==b for a,b in combinations(L,2)):return False
    D=table(p,L)
    if not all(area(D[i][j],D[i][k],D[j][k])%f for i,j,k in combinations(range(6),3)):return False
    u,v=D[0][1],D[0][2]
    w=u+v-D[1][2]
    H=(4*u*v-w*w)%f
    P=[(D[0][i]+u-D[1][i],D[0][i]+v-D[2][i]) for i in range(6)]
    for i,j in combinations(range(6),2):
        x,y=P[i][0]-P[j][0],P[i][1]-P[j][1]
        if (v*x*x+u*y*y-w*x*y-H*D[i][j])%f:return False
    return euclidean(f,D)

def item(p):
    q=max(p)+1
    N,tri=gram(p,6)
    N=sat(N,q,tri)
    r=N.ncols()
    if not r:return r,[]
    candidates=A.cubic_lifts(p,N)
    if candidates is None or candidates is False:return r,None
    return r,[A.serialize(f,L) for f,L in candidates if valid(p,f,L)]

def run(path,out):
    h=hashlib.sha256(path.read_bytes()).hexdigest()
    assert h=="d611a9e165705558ffb99a839bd0bc53876d2c95074e75442e26dae1c4bba923"
    rows=path.read_text().splitlines()
    assert len(rows)==28633
    t=time.monotonic()
    H=Counter()
    records={}
    for j,w in enumerate(rows):
        if j and j%500==0:print(j,"time",round(time.monotonic()-t,1),"hist",dict(H),flush=True)
        p=tuple(map(int,w));q=max(p)+1
        if q<3:raise AssertionError((w,q))
        r,sol=item(p)
        k="zero" if r==0 else "flex" if sol is None else "finite" if sol else "excluded"
        H[q,k]+=1
        if sol is None or sol:records[w]=[r,sol]
    raw=json.dumps(records,sort_keys=True,separators=(",",":")).encode()
    print("Final",len(rows),len(records),dict(H),"time",round(time.monotonic()-t,1),flush=True)
    print("uncompressed SHA-256",hashlib.sha256(raw).hexdigest(),flush=True)
    if out.exists():
        assert gzip.decompress(out.read_bytes())==raw
    else:
        with out.open("xb") as f:f.write(gzip.compress(raw,compresslevel=9,mtime=0))
if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O")
    run(Path(sys.argv[1]),Path("six.json.gz"))
