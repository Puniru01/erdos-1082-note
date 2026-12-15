"""A 7-point seed at palette 6 -> 16 points with 9 lengths -> 22 with 10.
This also supplies an independent geometric check for 5 -> 8 -> 9.
"""
from pathlib import Path
from collections import Counter
from itertools import combinations, product
from functools import lru_cache
import sys, time, json, gzip
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/"proof18"),str(ROOT/"next20")]
import algebra as A
from extension import all_distances,area,key,unique,inverse,good_point,universe,cliques
from line_extension import joinaxis,no_middle,line_groups
from real import euclidean
from audit_coordinates import descriptors
from extend14 import seed_records

def fixed(D,L,F,b=3,filter_swaps=False):
    """Take all placements by three old spokes, all circumcentres, and
    all intersections of two independent bisectors. Count every remaining
    shared axis with at least 5-b repeated new pairs, without assuming
    that a further old pair must be mirrored."""
    assert len(D)==7 and b in (3,4)
    q=len(L);V=range(7)
    U,W=D[0][1],D[0][2]
    Z=U+W-D[1][2]
    P=[D[0][j]+U-D[1][j] for j in V]
    Q=[D[0][j]+W-D[2][j] for j in V]
    C={}
    def insert(d):
        if not all(d) or len(unique(L+d))>q+b:return
        k=tuple(key(x) for x in d[:3])
        if k in C:assert C[k]==d;return
        if not good_point(d,D,F):return
        if filter_swaps and not no_middle(D,d,q):return
        C[k]=d
    @lru_cache(100)
    def inv(k):return inverse(A.Poly(list(k)),F)
    # Choose the descriptor threshold to include *every* old triple.
    # Do not reject any color count at this stage.
    for E,K,R in descriptors(D,L,q+2,F):
        v=inv(key(K%F))
        d=[t*v%F for t in R]
        insert(d)
    groups=line_groups(D,F)
    axes=[]
    for G in groups:
        if len(G)<5-b:continue
        i,j=G[0]
        cap=2-sum(D[i][v]==D[j][v] for v in V)
        if cap>0:axes.append((G,cap))
    def line(e):
        i,j=e
        return P[j]-P[i],Q[j]-Q[i],D[0][j]-D[0][i]
    for G,H in combinations(groups,2):
        e,h=G[0],H[0]
        if set(e)&set(h):continue
        a,b0,c=line(e);x,y,z=line(h)
        v=(a*y-b0*x)%F
        if not v:continue
        I=inv(key(v))
        r=((c*y-b0*z)*I)%F
        s=((a*z-c*x)*I)%F
        t=(U*r*r+W*s*s+Z*r*s)%F
        d=[(t+D[0][j]-r*P[j]-s*Q[j])%F for j in V]
        assert d[e[0]]==d[e[1]] and d[h[0]]==d[h[1]]
        insert(d)
    return list(C.values()),axes

def axis_placements(D,L,F,G,b,filter_swaps):
    q=len(L);z=A.Poly([])
    unmatched=[i for i in range(7) if all(i not in e for e in G)]
    for h in unmatched+[x for x,y in G]:
        for v in L:
            for f,B,E,d in joinaxis(D,L,F,*G[0],z,h,v):
                if not all(d) or not good_point(d,E,f):continue
                if sum(t in B for t in d)>2:continue
                assert all(d[i]==d[j] for i,j in G)
                R=unique(B+d)
                if len(R)>q+b or len(R)<q+3:continue
                if filter_swaps and not no_middle(E,d,q):continue
                yield f,all_distances(E,[d],f),R

def final_extension(S,B,F,k,n,H):
    V=universe(S,B,F,k,False)
    H["S",len(B),len(V)]+=1
    if len(V)+len(S)>=n:
        Q=all_distances(S,V,F)
        assert next(cliques(Q,len(S),n,F,k),None) is None

def solve(p,F,L,s=16,k=9,n=22,final=10,filter_swaps=False):
    D=A.table(p,L)
    H=Counter()
    if not euclidean(F,D):
        H["notreal"]+=1
        return H
    b=k-len(L)
    C,axes=fixed(D,L,F,b,filter_swaps)
    a=sum(cap for G,cap in axes)
    H["C",len(C)]+=1
    H["capacity",a]+=1
    if len(C)+7+a<s:return H
    M=all_distances(D,C,F)
    if len(C)+7>=s:
        for S,B in cliques(M,7,s,F,k):
            final_extension(S,B,F,final,n,H)
    if a==0:return H
    need=max(7,s-a)
    if next(cliques(M,7,need,F,k),None) is None:return H
    H["check axes"]+=1
    assert b==3
    for G,cap in axes:
        for f,E,R in axis_placements(D,L,F,G,b,filter_swaps):
            assert len(R)==k
            H["axis placements"]+=1
            V=universe(E,R,f,k,False)
            if len(V)+8<s:continue
            N=all_distances(E,V,f)
            for S,B in cliques(N,8,s,f,k):
                final_extension(S,B,f,final,n,H)
    return H

def report(H):
    return {k:v for k,v in H.items() if isinstance(k,str) or k[0]=="S"}

def main():
    if not __debug__:raise SystemExit("Run without -O")
    t=time.monotonic();H=Counter();n=0
    start=int(sys.argv[1]) if len(sys.argv)>1 else 0
    stop=int(sys.argv[2]) if len(sys.argv)>2 else 1827
    for j,(i,p,f,L) in enumerate(seed_records()):
        if j<start:continue
        if j>=stop:break
        n+=1
        h=solve(p,f,L)
        H.update(h)
        if "check axes" in h or any(isinstance(x,tuple) and x[0]=="S" for x in h):
            print("case",i,dict(h),flush=True)
        if n%50==0:print(n,report(H),round(time.monotonic()-t,1),flush=True)
    print("Final",n,dict(H),"seconds",round(time.monotonic()-t,1),flush=True)
if __name__=="__main__":main()
