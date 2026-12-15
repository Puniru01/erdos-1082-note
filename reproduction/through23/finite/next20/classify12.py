"""Probe shapes among all retained 12-point seven-distance tables."""
from extend12 import *
from extension import inverse,area,key
def circle(D,f,i,j,k):
    U,V,Z=D[i][j],D[i][k],D[j][k]
    H=area(U,V,Z)%f
    W=U+V-Z
    e=(2*V*U-W*V)
    z=(2*U*V-W*U)
    B=[h for h in range(len(D)) if not (D[i][h]*H-e*(U+D[i][h]-D[j][h])-z*(V+D[i][h]-D[k][h]))%f]
    return B,(U*V*Z*inverse(H,f))%f
def inspect(D,f):
    best=[];rad=None
    for i,j,k in combinations(range(12),3):
        C,r=circle(D,f,i,j,k)
        if len(C)>len(best):best=C;rad=r
        if len(best)>7:break
    center=any(all(D[h][t]==rad for t in best) for h in range(12))
    p=best[0]
    T=set()
    for i,j in combinations(best,2):
        a=2-D[i][j]*inverse(rad,f)%f
        z=A.Poly([2]);w=a
        for d in range(1,61):
            if w==2:T.add(d);break
            z,w=w,(a*w-z)%f
        else:T.add(0)
    return len(best),center,tuple(sorted(T))
if __name__=='__main__':
    t=time.monotonic();H=Counter()
    for key0,f,D,L in fields():
        r=inspect(D,f)
        if H[r]==0:print(key0,r,L,flush=True)
        H[r]+=1
    print("totals",H,time.monotonic()-t)
