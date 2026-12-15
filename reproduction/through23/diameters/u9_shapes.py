"""Refine the seven-colour seeds by adding a vertex (or two) over the reals.
Inputs use the verified integer filter compiled in finite/next22.
"""
from u9 import *
from itertools import permutations,product,groupby
from collections import defaultdict
from pathlib import Path

def canon(p,n):
    E=list(combinations(range(n),2))
    G=[[-1]*n for _ in range(n)]
    for (i,j),v in zip(E,p):G[i][j]=G[j][i]=v
    C=Counter(p)
    T=[Counter(r) for r in G]
    def sig(i):
        return sorted((C[v],T[i][v],T[j][v]) for j,v in enumerate(G[i]) if i!=j)
    classes=[list(Y) for s,Y in groupby(sorted(range(n),key=sig),sig)]
    def renamed(I):
        L={};I=sum(I,())
        return tuple(L.setdefault(G[I[i]][I[j]],len(L)) for i,j in E)
    return min(renamed(P) for P in product(*(permutations(Z) for Z in classes)))

def test(p,n,H):
    assert set(p)==set(range(7)) and len(p)==n*(n-1)//2
    N,tri=gram(p,n)
    N=sat(N,7,tri)
    if not N.ncols():H['zero']+=1;return False
    A0=A.cubic_lifts(p,N)
    if A0 is None or A0 is False:
        H['flex']+=1
        return True
    H['finite']+=1
    for f,L in A0:
        D=valid(n,p,f,L)
        if D is None:continue
        H['fields']+=1
        X=universe(D,L,f,7,False)
        if len(X)<9-n:continue
        H['extendable']+=1
        M=all_distances(D,X,f)
        for Q,R in cliques(M,n,9,f,7):
            H['nine']+=1
            lift(Q,R,f,H)
    return False

def split7(p):
    E={(i,j):v for (i,j),v in zip(combinations(range(7),2),p)}
    return ''.join(str(E[e]) for e in combinations(range(6),2)),''.join(str(E[i,6]) for i in range(6))

def main(n=7):
    skip=n<0
    n=abs(n)
    filename={7:'u9_kept.txt',8:'u9_pairs_kept.txt'}[n]
    t=time.monotonic()
    items=defaultdict(list)
    for l in Path(filename).read_text(encoding='ascii').splitlines():
        w,t0=l.split()
        assert t0=='0'
        p=tuple(map(int,w))
        items[canon(p,n)].append(p)
    print(n,sum(map(len,items.values())),len(items),'seconds',round(time.monotonic()-t,1),flush=True)
    H=Counter()
    ok=[]
    for j,(p,L) in enumerate(items.items()):
        if skip or test(p,n,H):
            ok.extend(L)
        if j%100==0:print(j,H,len(ok),round(time.monotonic()-t,1),flush=True)
    print('final',len(items),H,len(ok),round(time.monotonic()-t,1),flush=True)
    txt=lambda p:''.join(map(str,p))
    if n==7:
        words=Path('u9_seeds.txt').read_text('ascii').splitlines()
        out=defaultdict(list)
        for p in ok:
            w,r=split7(p)
            assert w in words
            out[w].append(r)
        V=[str(len(out[w]))+' '+' '.join(out[w]) for w in words]
        Path('u9_all.txt' if skip else 'u9_ok.txt').write_bytes(('\n'.join(V)+'\n').encode('ascii'))
        print([(w,len(out[w])) for w in words if out[w]])
    else:
        Path('u9_flex8.txt').write_bytes(''.join(txt(p)+'\n' for p in ok).encode('ascii'))
        print(Counter(txt(canon(p,n)) for p in ok).most_common(20))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    main(*map(int,sys.argv[1:]))
