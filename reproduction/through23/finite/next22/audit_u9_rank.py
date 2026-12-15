"""Cross-check discarded 7- and 8-site words by exact arithmetic per orbit."""
if not __debug__:raise SystemExit("Run without -O")
from audit_u9_low import *
from itertools import groupby

def reord(d,n):
    p=tuple(map(int,d));M=matrix(p,n)
    hist=Counter(p)
    X=[Counter(row) for row in M]
    def profile(i):
        return tuple(sorted((hist[k],X[i][k],X[j][k]) for j,k in enumerate(M[i]) if j!=i))
    sig=[profile(i) for i in range(n)]
    def key(i):
        return (sig[i],tuple(sorted((sig[j],hist[M[i][j]],X[i][M[i][j]]) for j in range(n) if j!=i)))
    C=[tuple(Y) for _,Y in groupby(sorted(range(n),key=key),key)]
    return min(norm(M[i][j] for i,j in pairs(sum(K,()),2)) for K in product(*(permutations(c) for c in C)))

def orbits(name,n):
    words={s.split()[0] for s in (U/("u9_"+name+".txt")).read_text("ascii").splitlines()}
    keep="kept" if n==7 else "pairs_kept"
    retained={s.split()[0] for s in (U/("u9_"+keep+".txt")).read_text("ascii").splitlines()}
    assert retained<=words
    Q=Counter()
    for d in words-retained:Q[reord(d,n)]+=1
    return Q

def main():
    T=time.monotonic()
    for n,name in ((7,"words"),(8,"pairs")):
        R=orbits(name,n)
        print("discarded",n,sum(R.values()),"distinct representatives",len(R),round(time.monotonic()-T,2),flush=True)
        if sys.argv[1:]==["count"]:continue
        H=Counter()
        for j,p in enumerate(sorted(R)):
            N,tr=gram(p,n)
            H[N.ncols()]+=1
            assert not sat(N,7,tr).ncols(), (n,p,N.ncols())
            if j%100==99:print("tested",n,j+1,"seconds",round(time.monotonic()-T,2),flush=True)
        print("verified",n,len(R),"initial dimensions",dict(sorted(H.items())),round(time.monotonic()-T,2),flush=True)
    print("all checked",flush=True)
if __name__=="__main__":main()
