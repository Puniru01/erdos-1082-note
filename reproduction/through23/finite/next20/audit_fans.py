"""Independent fan enumeration for a second check of the exact exports.
No packed comparisons. Check stress dominance only at completed prefixes.
"""
from itertools import combinations
from pathlib import Path
from functools import lru_cache
import time,sys
BASE=Path(__file__).resolve().parents[2]/"diameters"

def stress(Z,n,k):
    # Use a separate oriented list and a partial-order test by bitset intersections.
    G=set()
    for i,j,u,v in combinations(range(n),4):
        p=(Z[i][j],Z[j][u],Z[u][v],Z[v][i])
        x,y=k-Z[i][u],k-Z[j][v]
        for q in (p,p[::-1]):
            for a in range(4):
                G.add(q[a:]+q[:a]+((x,y) if a%2==0 else (y,x)))
    T=list(G)
    masks=[[0]*(k+1) for _ in range(6)]
    for i,z in enumerate(T):
        for j,x in enumerate(z):masks[j][x]|=1<<i
    for v in masks:
        for a in range(1,k+1):v[a]|=v[a-1]
    for z in T:
        p=-1
        for v,x in zip(masks,z):p&=v[x]
        if p.bit_count()!=1:return False
    return True

def forced(Z,n):
    # Merge any classes with three or more common points until no merge remains.
    circles=[]
    for a,b,c,d in combinations(range(n),4):
        if Z[a][c]!=Z[b][d]:continue
        if Z[a][b]!=Z[c][d] and Z[a][d]!=Z[b][c]:continue
        circles.append({a,b,c,d})
    while True:
        for i,C in enumerate(circles):
            j=next((j for j in range(i) if len(C&circles[j])>=3),None)
            if j is None:continue
            circles[j]|=C
            circles.pop(i)
            break
        else:break
    return int(any(len(C)==n for C in circles))

def independent(n,s):
    m=n//2;k=m-1+s+n%2
    V=range(n)
    Z=[[0]*n for _ in V]
    before={e:set() for e in combinations(V,2)}
    after={e:set() for e in combinations(V,2)}
    for i in V:
        for sign in (1,-1):
            a=[tuple(sorted((i,(i+h*sign)%n))) for h in range(1,m)]
            for x,y in combinations(a,2):
                before[y].add(x)
                after[x].add(y)
    @lru_cache(None)
    def quads(i,j):
        out=[]
        for a,b in combinations(range(i+1,j),2):
            A={a,b,i,j}
            for x,y in combinations(sorted(A),2):
                h,t=A-{x,y}
                out.append((x,y,h,t,(x<h<y)==(x<t<y)))
        return out
    @lru_cache(None)
    def shape(a,b,c,d):
        return min(tuple(sorted(((a,b),(c,d)))),tuple(sorted(((b,a),(d,c)))))
    def congruent(i,j,records):
        for x,y,a,b,same in quads(i,j):
            u,v,w,z=Z[x][a],Z[y][a],Z[x][b],Z[y][b]
            if same and u==w and v==z:return False
            key=(same,Z[x][y],shape(u,v,w,z))
            if records.setdefault(key,Z[a][b])!=Z[a][b]:return False
        return True
    @lru_cache(None)
    def seven(j):
        return [list(combinations(I+(j,),2)) for I in combinations(range(j),6)]
    result={}
    def visit(i,j,R):
        if i<0:
            if j>=6:
                if any(len({Z[a][b] for a,b in row})<7 for row in seven(j)):return
                if not stress(Z,j+1,k):return
            if j+1==n:
                w="".join(str(Z[a][b]) for a,b in combinations(V,2))
                assert w not in result
                result[w]=forced(Z,n)
            else:visit(j,j+1,R)
            return
        q=min(j-i,n+i-j)
        lo=q;hi=q+s
        if q==m:lo=hi=k
        if j==1:lo=hi=1
        for a,b in before[i,j]:lo=max(lo,Z[a][b]+1)
        for a,b in after[i,j]:
            if Z[a][b]:hi=min(hi,Z[a][b]-1)
        for r in range(lo,hi+1):
            Z[i][j]=Z[j][i]=r
            B=R.copy()
            if congruent(i,j,B):visit(i-1,j,B)
        Z[i][j]=Z[j][i]=0
    visit(0,1,{})
    return result

def check(n,s):
    t=time.monotonic()
    ref={}
    for line in (BASE/f"fans{n}_{s}.txt").read_text().splitlines():
        if line.startswith("table "):
            _,v,w=line.split()
            assert w not in ref
            ref[w]=int(v)
    U=independent(n,s)
    print("n",n,"s",s,"Python",len(U),"C",len(ref),"same",U==ref,"seconds",round(time.monotonic()-t,1),flush=True)
    assert U==ref
if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O")
    for n,s in [(7,4),(8,4),(9,3),(10,3),(9,4),(10,4)]:check(n,s)
