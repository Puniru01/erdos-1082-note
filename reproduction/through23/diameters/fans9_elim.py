"""Analyze low-order diameter tables by cubic elimination and literal extensions."""
from pathlib import Path
from dihedral import arrays,view
import sys,time
from collections import Counter
from itertools import combinations
base=Path(__file__).resolve().parent.parent/'finite'
sys.path[:0]=[str(base/"tmp/python"),str(base/"next20")]
from fans7 import table,valid,gram,sat,A,universe,all_distances,cliques

def planar(n,p,f,L):
    if not all(L) or any(a==b for a,b in combinations(L,2)):return False
    D=table(n,p,L)
    # Ordered positive square labels in Euclidean cases (test separately by Sturm).
    from real import positive
    if any(not positive(f,v) for v in [L[0],*(b-a for a,b in zip(L,L[1:]))]):return False
    return valid(n,p,f,L)

def analyze(n,p,extend=True):
    q=max(p)+1
    N,tri=gram(p,n)
    N=sat(N,q,tri)
    r=N.ncols()
    if not r:return 'zero',r,[]
    F=A.cubic_lifts(p,N)
    if F is None or F is False:return 'curve',r,[]
    left=[]
    for f,L in F:
        D=planar(n,p,f,L)
        if not D:continue
        h=[]
        if extend:
            X=universe(D,L,f,9,True)
            h.append(len(X))
            if n+len(X)>=16:
                M=all_distances(D,X,f)
                h.append(sum(1 for _ in cliques(M,n,16,f,9)))
        left.append((f.degree(),h))
    return ('valid' if left else 'invalid'),r,left

if __name__=='__main__':
    if not __debug__:raise SystemExit()
    for n in map(int,sys.argv[1:] or (9,10)):
        t=time.monotonic();C=Counter()
        for i,(p,circ) in enumerate(arrays(n,5).items()):
            if circ:continue
            s,r,L=analyze(n,p)
            C[s,r]+=1
            print(n,i,view(n,p),s,r,L,round(time.monotonic()-t,2),flush=True)
        print(C)
