"""Generate upper lists of spoke words by a modular rank obstruction."""
from projection import *
from subprocess import run as execute
from pathlib import Path
from hashlib import sha256
P=251

def old_matrix(n,p):
    N,tri=shrink(n,p)
    assert N.ncols()
    return A.cleanbasis(N)

def lift(N,k,q):
    """Lift a q-variable cubic space to k=q+1, omitting the pure new cube."""
    assert q<=k<=q+1
    if q==k:return N
    X=A.init(q)
    Y=A.init(k)
    L=N.tolist()
    blocks=[]
    for a in range(3):
        U=[]
        for v in Y[1][3]:
            if v.count(q)!=a:
                U.append([0]*N.ncols())
                continue
            e=tuple(sorted(j if j<q else 0 for j in v))
            U.append(L[X[2][3][e]])
        M=A.Z(U)
        idx=A.independent(M.transpose())
        blocks.append([[row[i] for i in idx] for row in U])
    B=A.Z([sum(v,[]) for v in zip(*blocks)])
    assert B.rank()==B.ncols() and not any(B.tolist()[-1])
    return B

def artifact(n,k,j,q,exact=True):
    return BASE/f'{"lift" if exact else "spoke"}{n}_{k}_{j}_{q}'

def prepare(n,k,j,q,perm=None,exact=True):
    p,c,info=rows(n,k)[j]
    d=diameter(n,p)
    nold=max(p)+1
    assert q in (nold,nold+1)
    if perm is not None:
        T=table(n,p,list(range(nold)))
        p=tuple(T[i][h] for i,h in combinations(perm,2))
        assert perm==list(range(n))
    N=lift(old_matrix(n,p),q,nold)
    raw=(' '.join(map(str,(n,q,d,N.ncols(),int(n==8))))+'\n'+
         ' '.join(map(str,p))+'\n'+
         ''.join(' '.join(str(int(a) if exact else int(a)%P) for a in row)+'\n' for row in N.tolist())).encode()
    if exact:assert all(abs(a)<=524288 for a in N.entries())
    dest=artifact(n,k,j,q,exact).with_suffix(".in")
    if dest.exists():assert dest.read_bytes()==raw
    else:dest.write_bytes(raw)
    return dest,p,N

def search(n,k,j,q):
    t=time.monotonic()
    dest,p,N=prepare(n,k,j,q)
    out=dest.with_suffix(".out")
    code=dest.with_suffix(".tmp")
    result=execute([str(BASE/"lift_spokes.exe"),str(dest),str(code)],check=True,capture_output=True)
    data=code.read_bytes()
    if out.exists():assert out.read_bytes()==data
    else:out.write_bytes(data)
    S={line.split()[0] for line in data.splitlines()}
    hist=Counter(int(line.split()[1]) for line in data.splitlines())
    print("spokes",n,k,j,q,word(p),N.ncols(),result.stdout.decode().splitlines(),
          "words",len(S),dict(hist),sha256(data).hexdigest(),round(time.monotonic()-t,1),flush=True)

if __name__=="__main__":
    n,k=map(int,sys.argv[1])
    for j in map(int,sys.argv[2:]):
        p,c,info=rows(n,k)[j]
        q=max(p)+1
        assert k<=q+1
        for h in range(q,k+1):search(n,k,j,h)
