"""Generate modular pivot obstructions with exact integer fallback certificates."""
from run_spokes import *
def path(n,k,j,q):
    return BASE/f"tight{n}_{k}_{j}_{q}"
def solve(n,k,j,q):
    t=time.monotonic()
    dest,p,N=prepare(n,k,j,q)
    name=path(n,k,j,q)
    out=name.with_suffix(".out")
    tmp=name.with_suffix(".tmp")
    result=execute([str(BASE/"tight_spokes.exe"),str(dest),str(tmp)],check=True,capture_output=True)
    data=tmp.read_bytes()
    if out.exists():assert out.read_bytes()==data
    else:out.write_bytes(data)
    W=[tuple(map(int,line.split()[0].decode())) for line in data.splitlines()]
    assert len(set(W))==len(W)
    if max(p)+1<q:W=[c for c in W if q-1 in c]
    assert all(len(c)==n and max(c)<q for c in W)
    print("spokes",n,k,j,q,word(p),N.ncols(),result.stdout.decode().splitlines()[-1],
          "words",len(W),len({c[:3] for c in W}),sha256(data).hexdigest(),round(time.monotonic()-t,1),flush=True)
def main():
    for a in sys.argv[1:]:
        h=a.split(',')
        n,k=map(int,h[0])
        for j in map(int,h[1:] or range(len(rows(n,k)))):
            p,c,info=rows(n,k)[j]
            q=max(p)+1
            assert q<=k<=q+1
            for u in range(q,k+1):solve(n,k,j,u)
if __name__=="__main__":main()
