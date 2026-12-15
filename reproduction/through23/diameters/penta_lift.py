"""Exact rank tests on the two-pentagon Fourier constraints."""
import double5 as D
from double5 import orderings,spectrum,compatible,rank4,modval,Counter,pgcd,strip,combinations
from functools import lru_cache

def dot(row,T):
    return sum(a*b for a,b in zip(row,T) if a) if any(row) else D.O

def line(E):
    # Kernel on the affine chart, using univariate polynomials
    # X[0]:X[1]:X[2]:X[3] = 1:z:zbar:z*zbar.
    B={}
    for row in E:
        for h in (1,2,3,0):
            k=row[h]
            if not k:continue
            if not h:return None
            if h not in B:
                B[h]=row
                break
            row=[B[h][h]*u-k*v for u,v in zip(row,B[h])]
    m=3-len(B)
    if m>=2:return m,B
    X=[D.w(0),D.O,D.O,D.O]
    for h in (1,2,3):
        if h not in B:X[h]=D.R.p(0,1)
    for h in sorted(B,reverse=True):
        v=-dot(B[h],X)
        X=[a*B[h][h] for a in X]
        X[h]=v
    assert X[0].deg==0 and all(not dot(row,X) for row in E)
    return m,X

def solve(F,G):
    out=line(compatible(F,G))
    if out is None:return 'inconsistent'
    m,X=out
    if m>=2:
        R=[D.w(0),D.O,D.O,-D.w(0)]
        if len(D.ech([*compatible(F,G),R]))==3-m:
            return 'same_radius'
        return ('residual',m)
    C,x,y,H=X
    a=x*y-C*H
    if a.deg==0:return ('norm',m)
    U,V,W=[dot(r,X) for r in F[:3]]
    a=pgcd(a,V*W-5*C*(U-5*C))
    if a.deg==0:return ('first',m)
    U2,V2,W2=[dot(r,X) for r in G[:3]]
    a=pgcd(a,V2*W2-5*H*(U2-5*H))
    if a.deg==0:return ('second',m)
    L=[dot(r,X) for r in D.L]
    for b in (x,y,H,U-5*C,*L,*(u-v for u,v in combinations(L,2))):
        if not b:return ('bad',m)
        if a:
            a=strip(a,b)
            if a.deg==0:return ('bad',m)
    # Rotation and reversal phases independent on the two pentagons.
    for P,Q in [(V,W),(W,V)]:
        for T,S in [(V2,W2),(W2,V2)]:
            for i in range(5):
                b=pgcd(a,C*T*D.w(i)-P*y)
                if b.deg==0:continue
                b=pgcd(b,C*S*D.w(-i)-Q*x)
                if b.deg!=0:return ('residual',m)
    return ('phase',m)

def go():
    D.setup()
    T={f:spectrum(f) for f in orderings()}
    assert len(T)==294
    M={f:[[modval(v) for v in row] for row in A] for f,A in T.items()}
    C=Counter()
    for f,F in T.items():
        for g,G in T.items():
            E=[*M[f][3:],*M[g][3:],[u-v-t for u,v,t in zip(M[f][0],M[g][0],[5,0,0,-5])]]
            if rank4(E):
                C['mod4']+=1
                continue
            cross={0,1,4,5,8}
            if any(set(a)==cross and b[0]!=b[1] and b[2]==b[3]
                   for a,b in ((f,g),(g,f))):
                # The sum on one pentagon forces the radius of the other.
                # Its unique closest and double farthest directions then
                # place the point exactly at an existing vertex.
                C['old_vertex']+=1
                continue
            h=solve(F,G)
            C[h]+=1
            if h[0]=='residual' and C[h]<=5:print(f,g,h,flush=True)
    print(C,flush=True)
    assert not any(h[0]=='residual' for h in C)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    go()
