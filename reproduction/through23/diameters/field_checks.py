"""Exact finite-field exclusions for circle chords and alternating radii."""
from itertools import product,combinations
from math import isqrt

def prime(p):
    return p>=2 and all(p%i for i in range(2,isqrt(p)+1))

def root(p,n):
    assert prime(p) and (p-1)%n==0
    for g in range(2,p):
        u=pow(g,(p-1)//n,p)
        if len({pow(u,i,p) for i in range(n)})==n:
            return u
    raise AssertionError

def chords(h,p,trace=False):
    # Regard 2cos(theta) and 2cos(phi) as elements mod p.
    g=root(p,2*h)
    x=[(pow(g,i,p)+pow(g,-i,p))%p for i in range(h+1)]
    assert len(set(x))==h+1
    y=set(x[2::2])
    best=0
    for e in (0,1):
        for r in range(2,p-1):
            hit=[i for i in range(e,h+1,2) if (1-r*r+r*x[i])%p in y]
            if len(hit)>best:
                best=len(hit)
                if trace:print(h,p,g,e,r,hit)
    return max(best,1)

def candidates(U,p,allow0=False):
    U=set(U)
    a,b,c=sorted(w for w in U if w[0]*w[1]%p==1)[:3]
    def norm(x):
        return x[0]*x[1]%p
    def diff(x,y):
        return ((x[0]-y[0])%p,(x[1]-y[1])%p)
    def det(x,y):
        return (x[0]*y[1]-x[1]*y[0])%p
    V,W=diff(b,a),diff(c,a)
    I=pow(det(V,W),-1,p)
    D={norm(diff(x,y)) for x,y in combinations(U,2)}
    assert 0 not in D
    if allow0:D.add(0)
    C=set()
    for s,t,f in product(D,repeat=3):
        B=(s-t+norm(V))%p
        F=(s-f+norm(W))%p
        x=((V[0]*F-W[0]*B)*I%p,(B*W[1]-F*V[1])*I%p)
        if norm(x)!=s:continue
        q=((a[0]+x[0])%p,(a[1]+x[1])%p)
        if all(norm(diff(q,w)) in D for w in U):
            C.add(q)
    return len(D),C

def alternating(m,p,verbose=True):
    g=root(p,4*m)
    r=(g+pow(g,-1,p)-1)%p
    U=[(a*pow(g,4*i,p)%p,a*pow(g,-4*i,p)%p)
        for i in range(m) for a in (1,-r)]
    assert len(set(U))==2*m
    k,C=candidates(U,p)
    if m==7 and p==29:
        assert (g,r,k)==(2,16,9)
        def normpair(a,b):return (a[0]-b[0])*(a[1]-b[1])%p
        D={normpair(a,b) for a,b in combinations(U,2)}
        allfield={q for q in product(range(p),repeat=2)
                     if all(normpair(q,v) in D for v in U)}
        assert not allfield and not C
    if verbose:print("alternating",m,p,g,r,k,len(C))
    return k,C

if __name__=='__main__':
    assert __debug__ and chords(12,193)==3
    assert alternating(7,29)==(9,set())
    for h in (11,12,13,14,15,16,17,18,19):
        for a in range(7,1000):
            p=2*h*a+1
            if prime(p):
                bound=chords(h,p)
                if bound<=(1 if h in (11,13,17,19) else 3):
                    print('chord bound',h,p,root(p,2*h),bound)
                    break
    for m in (5,7,9):
        for a in range(1,100):
            p=4*m*a+1
            if prime(p):
                k,C=alternating(m,p)
                if not C:break
