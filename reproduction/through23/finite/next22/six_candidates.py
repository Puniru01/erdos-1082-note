"""Six points using six labels. Retain every possible extension to seven labels."""
from run_tight import *
import gzip
CACHE=BASE/"sixwords"
CATALOG=BASE.parent/"next20"/"six.json.gz"

@lru_cache(1)
def seeds():
    raw=gzip.decompress(CATALOG.read_bytes())
    assert sha256(raw).hexdigest()=="f0938ab9fc99e5a06731487849d8716c834d68996fb92907ae5218fd364bb2e2"
    U=[(tuple(map(int,w)),r) for w,(r,x) in sorted(json.loads(raw).items()) if x is None and max(w)=='5']
    assert len(U)==692
    return U

def matrix(j):
    p,r=seeds()[j]
    N,tri=gram(p,6)
    N=sat(N,6,tri)
    assert N.ncols()==r
    while N.ncols():
        U=project(6,p,N,False)
        if U.ncols()==N.ncols():break
        N=sat(U,6,tri)
    return p, A.cleanbasis(N) if N.ncols() else N

def prepare_six(j):
    p,N=matrix(j)
    if not N.ncols():return None,p,N
    if any(abs(a)>524288 for a in N.entries()):
        # A different integer basis of the same rational span. Take a
        # saturated lattice via HNF and reduce the size of its columns.
        _,U=N.hnf(transform=True)
        T=U.inv(integer=True)
        L=A.Z([row[:N.ncols()] for row in T.tolist()]).transpose().lll().transpose()
        joint=A.Z([a+b for a,b in zip(N.tolist(),L.tolist())])
        assert L.ncols()==L.rank()==N.ncols()==joint.rank()
        N=L
    f=word(p)
    raw=(' '.join(map(str,(6,6,0,N.ncols(),1)))+'\n'+
         ' '.join(map(str,p))+'\n'+
         ''.join(' '.join(str(int(a)) for a in row)+'\n' for row in N.tolist())).encode()
    assert all(abs(a)<=524288 for a in N.entries()),(j,max(abs(a) for a in N.entries()))
    dest=CACHE/f"{j:03d}.in"
    if dest.exists():assert dest.read_bytes()==raw
    else:dest.write_bytes(raw)
    return dest,p,N

def generate(j):
    dest,p,N=prepare_six(j)
    if dest is None:return N.ncols(),0,0
    result=execute([str(BASE/"six_spokes.exe"),str(dest),str(dest.with_suffix(".tmp"))],check=True,capture_output=True)
    data=dest.with_suffix(".tmp").read_bytes()
    out=dest.with_suffix(".out")
    if out.exists():assert out.read_bytes()==data
    else:out.write_bytes(data)
    W=[tuple(map(int,line.split()[0].decode())) for line in data.splitlines()]
    assert all(len(c)==6 and max(c)==6 for c in W)
    assert len(set(W))==len(W)
    return N.ncols(),len(W),len({c[:3] for c in W})

def main():
    CACHE.mkdir(exist_ok=True)
    t=time.monotonic()
    H=Counter()
    for j in (map(int,sys.argv[1:]) if len(sys.argv)>1 else range(len(seeds()))):
        p,r=seeds()[j]
        s,m,h=generate(j)
        H["words"]+=m
        H["remaining"]+=int(h>=3)
        print(j,word(p),r,s,m,h,round(time.monotonic()-t,1),flush=True)
    print(dict(H),flush=True)
if __name__=="__main__":main()
