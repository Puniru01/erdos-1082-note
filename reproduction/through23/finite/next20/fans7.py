"""Eliminate all 7...10 endpoint tables with D=7 and every 7-subset D>=7."""
from class6 import A,gram,sat,ROOT,Counter,gzip,json,sys,time,combinations
from extension import area,all_distances,cliques,universe
from real import euclidean
from pathlib import Path
from itertools import product
import hashlib

FANS=ROOT.parent.parent/"diameters"
def table(n,p,L):
    D=[[L[0]-L[0] for i in range(n)] for j in range(n)]
    for (i,j),c in zip(combinations(range(n),2),p):D[i][j]=D[j][i]=L[c]
    return D

def canon(n,p):
    V=range(n)
    D=table(n,p,list(range(7)))
    return min(tuple(D[(a+i*r)%n][(a+j*r)%n] for i,j in combinations(V,2)) for a in V for r in (1,-1))

def rows(n):
    w=4 if n<9 else 3
    f=FANS/("fans%d_%d.txt"%(n,w))
    seen={}
    count=0
    for line in f.read_text().splitlines():
        if not line.startswith("table "):continue
        _,c,p=line.split()
        p=tuple(int(x,16)-1 for x in p)
        assert len(p)*2==n*(n-1) and set(p)==set(range(7))
        k=canon(n,p)
        if k in seen:assert seen[k]==int(c)
        seen[k]=int(c)
        count+=1
    print("n",n,"rows",count,"orbits",len(seen),"forced circle",sum(seen.values()),flush=True)
    assert count=={7:77,8:332,9:0,10:66}[n]
    return seen

def valid(n,p,f,L):
    if not all(L) or any(a==b for a,b in combinations(L,2)):return None
    D=table(n,p,L)
    if not all(area(D[i][j],D[i][k],D[j][k])%f for i,j,k in combinations(range(n),3)):return None
    u,v=D[0][1],D[0][2]
    w=u+v-D[1][2]
    H=(4*u*v-w*w)%f
    P=[(D[0][i]+u-D[1][i],D[0][i]+v-D[2][i]) for i in range(n)]
    for i,j in combinations(range(n),2):
        x,y=P[i][0]-P[j][0],P[i][1]-P[j][1]
        if (v*x*x+u*y*y-w*x*y-H*D[i][j])%f:return None
    if not euclidean(f,D):return None
    return D

def extend(n,f,L,D):
    U=universe(D,L,f,7,False) if n<10 else []
    if n+len(U)<10:return Counter()
    M=all_distances(D,U,f)
    H=Counter()
    for T,B in cliques(M,n,10,f,7):
        V=universe(T,B,f,8,False)
        H["ten",len(V)]+=1
        if 10+len(V)<14:continue
        Q=all_distances(T,V,f)
        for S,J in cliques(Q,10,14,f,8):
            W=universe(S,J,f,9,False)
            H["fourteen",len(W)]+=1
            if 14+len(W)<20:continue
            R=all_distances(S,W,f)
            assert next(cliques(R,14,20,f,9),None) is None
    return H

def analyze(n,p,extender=None):
    if extender is None:extender=extend
    g=table(n,p,list(range(7)))
    if any(sum(g[i][k]==g[j][k] for k in range(n) if k!=i and k!=j)>2 for i,j in combinations(range(n),2)):
        return "witness",0,Counter()
    N,tri=gram(p,n)
    N=sat(N,7,tri)
    r=N.ncols()
    if not r:return "empty",r,Counter()
    F=A.cubic_lifts(p,N)
    if F is None or F is False:return "curve",r,Counter()
    H=Counter();t=0
    for f,L in F:
        D=valid(n,p,f,L)
        if D is None:continue
        t+=1
        H.update(extender(n,f,L,D))
    return "valid" if t else "invalid",r,H

def main():
    for n in range(7,11):
        H=Counter()
        t=time.monotonic()
        for p,circ in rows(n).items():
            s,r,h=analyze(n,p)
            H[circ,s,r]+=1
            if s=="curve" or h:print("".join(str(z+1) for z in p),circ,s,r,dict(h),flush=True)
        print(n,H,"seconds",round(time.monotonic()-t,1),flush=True)
if __name__=="__main__":main()
