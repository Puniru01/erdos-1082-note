"""Complete the pending nine-point words by adding one arbitrary point of T."""
from last_triangles import *

def store(path,raw):
    if path.exists():assert path.read_bytes()==raw
    else:path.write_bytes(raw)

def compiled(cc):
    source=(BASE/"tight_spokes.c").read_text()
    a,b="#define NV 9","n<7||n>8"
    assert source.count(a)==source.count(b)==1
    source=source.replace(a,"#define NV 10").replace(b,"n!=9")
    assert "Q2[28][28]" in source
    store(BASE/"tight9.c",source.encode())
    execute(cc+["-DSTRONG",str(BASE/"tight9.c"),"-o",str(BASE/"tight9.exe")],check=True)

def complete(S,L,f,H):
    n=len(S)
    if n==22:raise AssertionError(("possible 22-point counterexample",S))
    H["entered",n]+=1
    if not every_seven(S):
        H["low seven",n]+=1
        return
    target,k={10:(12,8),12:(16,9),16:(22,10)}[n]
    W=universe(S,L,f,k,False)
    H["single",n,len(W)]+=1
    if len(W)+n<target:return
    Q=all_distances(S,W,f)
    for T,B in cliques(Q,n,target,f,k):
        H["cliques",target]+=1
        complete(T,B,f,H)

def attempt(tag,p,M,q):
    N=lift(M,q,7)
    assert max(map(abs,N.entries()))<=524288
    raw=(" ".join(map(str,(9,q,0,N.ncols(),1)))+"\n"+" ".join(map(str,p))+"\n"+
         "".join(" ".join(map(str,row))+"\n" for row in N.tolist())).encode()
    base=BASE/f"last{tag}_{q}"
    store(base.with_suffix(".in"),raw)
    dest=base.with_suffix(".out")
    temp=base.with_suffix(".tmp") if dest.exists() else dest
    res=execute([str(BASE/"tight9.exe"),str(base.with_suffix(".in")),str(temp)],check=True,capture_output=True)
    data=temp.read_bytes()
    assert dest.read_bytes()==data
    W=[]
    for line in data.splitlines():
        c=tuple(map(int,line.split()[0].decode()))
        assert len(c)==9 and max(c)<q
        if q==7 or max(c)==7:W.append(c)
    print(tag,q,"dim",N.ncols(),"words",len(W),res.stdout.decode().splitlines()[-1],flush=True)
    return W

def solve(tag,p,U):
    H=Counter();M=A.cleanbasis(U)
    W=attempt(tag,p,M,7)+attempt(tag,p,M,8)
    assert len(set(W))==len(W)
    H["total"]=len(W)
    flexible=[]
    for c in W:
        a,N=append_space(9,p,M,c)
        F=components(10,a,N)
        if F is None:
            flexible.append(c)
        else:
            H["candidates"]+=len(F)
            for f,L in F:
                S=valid(10,a,f,L)
                if S is not None:complete(S,L,f,H)
    print(tag,dict(H),"flexible",len(flexible),[word(c) for c in flexible[:12]],flush=True)
    return flexible

def main():
    compiled(sys.argv[1:] or ["clang","-O3"])
    R=list(rows9())
    assert [s[:3] for s,p,U in R]==["672","682","683","686"]
    for s,p,U in R:
        V=solve(s[:3],p,U)
        assert len({x[:3] for x in V})<3
    print("closed all four",flush=True)
if __name__=="__main__":main()
