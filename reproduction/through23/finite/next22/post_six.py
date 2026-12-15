"""Exact second pass for six-point six-distance seeds with one new color."""
from six_candidates import *

ARCH=BASE/"sixpost"
def name(j,ext):return ARCH/f"{j:03d}.{ext}"
def shrink_old(N,S,triples,hist):
    if not S.nrows():return N
    U,r=S.nullspace()
    assert r+S.nrows()==S.ncols()
    K=A.Z(S.ncols(),r,[U[i,j] for i in range(S.ncols()) for j in range(r)])
    # The printed rows are independent modulo P. Verify the right kernel
    # directly; its dimension is forced by the modular pivots.
    assert not S*K and K.rank()==r
    Z=N*K
    vals=[tuple(v) for v in Z.tolist()]
    if not all(any(v) for v in vals):
        hist["mono"]+=1;return None
    for e in A.init(6)[5]:
        if len({vals[i] for i in e})<6:
            hist["equal"]+=1;return None
    M=sat(A.normalize(Z),6,triples)
    if not M.ncols():
        hist["saturation"]+=1;return None
    hist["kept",M.ncols()]+=1
    return A.cleanbasis(M)

def run_one(j):
    dest,p,N=prepare_six(j)
    if dest is None:return [],Counter()
    saved=name(j,"txt")
    target=ARCH/"replay_words.tmp" if saved.exists() else saved
    result=execute([str(BASE/"exact_six.exe"),str(dest),str(target)],check=True,capture_output=True)
    raw=target.read_bytes()
    if saved!=target:assert raw==saved.read_bytes()
    W={}
    for line in raw.splitlines():
        s,a=line.split()
        assert s not in W and len(s)==6 and b"6" in s
        W[s]=N.ncols()-int(a)
    hist=Counter()
    hist["input"]=len(W)
    t=table(6,p,list(range(6)))
    tri=sorted({tuple(sorted((t[a][b],t[b][c],t[a][c]))) for a,b,c in combinations(range(6),3)})
    kept=[]
    for line in result.stdout.splitlines():
        if not line.startswith(b"R "):continue
        _,s,h,*nums=line.split()
        assert int(h)==W.pop(s)
        S=A.Z(int(h),N.ncols(),list(map(int,nums)))
        M=shrink_old(N,S,tri,hist)
        if M is not None:kept.append((s.decode(),[[int(v) for v in row] for row in M.tolist()]))
    assert not W
    return kept,hist

def write(j,B):
    data=json.dumps(B,separators=(',',':')).encode()
    f=name(j,"json.gz")
    if f.exists():assert gzip.decompress(f.read_bytes())==data
    else:
        with f.open("xb") as out:out.write(gzip.compress(data,compresslevel=6,mtime=0))

def main():
    start=time.monotonic()
    ARCH.mkdir(exist_ok=True)
    CACHE.mkdir(exist_ok=True)
    H=Counter()
    for j in (map(int,sys.argv[1:]) if len(sys.argv)>1 else range(len(seeds()))):
        kept,h=run_one(j)
        write(j,kept)
        C=len({s[:3] for s,M in kept})
        p,r=seeds()[j]
        H.update(h)
        if C>=3:H["possible"]+=1
        print(j,word(p),r,len(kept),C,dict(h),round(time.monotonic()-start,1),flush=True)
    print(dict(H),flush=True)
if __name__=="__main__":main()
