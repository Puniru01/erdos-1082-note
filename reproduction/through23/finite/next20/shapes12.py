"""Check the regular-polygon and six exceptional realizations of every 12-table."""
from extend12 import fields, A, Counter, combinations, time, universe
from classify12 import circle, inverse

def regular(D,f):
    best=[]
    for i,j,k in combinations(range(12),3):
        C,r=circle(D,f,i,j,k)
        if len(C)<11:continue
        other=[a for a in range(12) if a not in C]
        assert len(C)>=11
        assert all(D[y][x]==r for y in other for x in C)
        p=C[0]
        for m in range(len(C),16):
            for a in C[1:]:
                u=2-D[p][a]*inverse(r,f)%f
                x,y=A.Poly([2]),u
                for j in range(1,m):
                    x,y=y,(u*y-x)%f
                if y!=2:break
            else:
                return m,len(other)

poly={"A":[4,-8,1],"B":[12,-12,1],"C":[4,-7,1]}
def vertices(type_,x):
    """(2*horizontal, 2*sqrt(3)*vertical) for three pairs of conjugates."""
    h=x/2
    if type_=="B":
        return [(0,0),(2,0),(2,x),(-1,3),(0,x),(h,h),(h-2,h),(1,3),
                (1,x-3),(-1,x-3),(h-1,h+3),(h-1,h-3)]
    if type_=="C":
        return [(0,0),(x-2,x-2),(2,0),(1,3),(x-3,x-5),(x-2,2-x),
                (1,-3),(x-4,x-2),(x-3,5-x),(x-4,2-x),(x-1,x-5),(x-1,5-x)]
    return [(0,0),(2,0),(1,3),(2-h,h-2),(0,x+2),(1-h,h+1),
            (1,x-1),(2-h,2-h),(-h,h-2),(h-1,h+1),(-1,x-1),(1-h,3*h-3)]

def exotic(type_,f,x):
    pts=vertices(type_,x)
    def dist(p,q):
        X,Y=p[0]-q[0],p[1]-q[1]
        return (A.Poly([1])*(3*X*X+Y*Y)/12)%f
    E=[[dist(p,q) for p in pts] for q in pts]
    L=[]
    for i,j in combinations(range(12),2):
        t=E[i][j]
        assert t
        if t not in L:L.append(t)
    assert len(L)==7
    assert all(E[i][j] in L for i,j in combinations(range(12),2))
    for i,j,k in combinations(range(12),3):
        a,b,c=pts[i],pts[j],pts[k]
        assert A.Poly([1])*((c[0]-a[0])*(b[1]-a[1])-(b[0]-a[0])*(c[1]-a[1]))%f
    return E,L

def isometric(D,E):
    candidates=[[j for j in range(12) if all(D[i].count(x)==E[j].count(x) for x in D[i])] for i in range(12)]
    order=sorted(range(12),key=lambda i:len(candidates[i]))
    def dfs(perm):
        d=len(perm)
        if d==12:return perm
        i=order[d]
        for j in candidates[i]:
            if j not in perm and all(D[i][order[k]]==E[j][perm[k]] for k in range(d)):
                answer=dfs(perm+[j])
                if answer:return answer
    perm=dfs([])
    if not perm:return False
    assert set(perm)==set(range(12))
    assert all(D[i][j]==E[a][b] for i,a in zip(order,perm) for j,b in zip(order,perm))
    return True

def shape(f,D,L):
    r=regular(D,f)
    if r:return r
    if any(-x in L for x in L):return "impossible",0
    mult=[sum(D[i][j]==v for i,j in combinations(range(12),2)) for v in L]
    ty={(3,6,6,6,6,18,21):"A",(6,6,6,6,9,15,18):"B",(6,6,6,6,6,15,21):"C"}[tuple(sorted(mult))]
    scale=inverse(L[mult.index(18 if ty=="A" else 15)],f)
    for z in L:
        x=z*scale%f
        if A.Poly(poly[ty])(x)%f:continue
        E,B=exotic(ty,f,x)
        if isometric([[(v*scale)%f for v in row] for row in D],E):
            return ty,0
    raise AssertionError((ty,f,L))

def main():
    if not __debug__:raise SystemExit("Run without -O")
    for ty,g in poly.items():
        f=A.Poly(g);x=A.Poly([0,1])
        D,L=exotic(ty,f,x)
        print("Exceptional reference",shape(f,D,L),f,L)
        counts=[(b,len(universe(D,L,f,b,True))) for b in range(7,12)]
        print("Single-point candidates for",ty,counts,flush=True)
        assert not any(w for b,w in counts if b<=10)
    T=time.monotonic()
    H=Counter()
    for key,f,D,L in fields():
        s=shape(f,D,L)
        H[s]+=1
    print("Shapes",dict(H),"count",sum(H.values()),"seconds",round(time.monotonic()-T,1))
    assert sum(H.values())==647
if __name__=="__main__":main()
