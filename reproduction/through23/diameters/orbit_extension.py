"""Exact extension test for the noncircular diameter tables, n=9 and n=10.
Pure Python, polynomial gcd by pseudo-division over Z[zeta_p] for p=3,5.
All equalities are necessary conditions. A nonzero constant gcd is conclusive.
"""
from itertools import product, combinations
from math import gcd
from collections import Counter
from functools import lru_cache
import sys

class Ring:
    def __init__(self,m):
        assert m in (3,5,7,11,13)
        self.m=m
        self.zero=(0,)*(m-1)
        self.one=(1,)+(0,)*(m-2)

    @lru_cache(20000)
    def mul(self,x,y):
        a=[0]*self.m
        for i,v in enumerate(x):
            if v:
                for j,w in enumerate(y):
                    a[(i+j)%self.m]+=v*w
        return tuple(t-a[-1] for t in a[:-1])

    def p(self,*a):
        return Poly(self,[tuple(v*k for k in self.one) if type(v)==int else v for v in a])

    def root(self,j):
        v=[0]*self.m
        v[j%self.m]=1
        return self.p(tuple(t-v[-1] for t in v[:-1]))

class Poly:
    def __init__(self,r,c):
        self.r=r
        while c and c[-1]==r.zero:
            c.pop()
        self.c=tuple(c)
    def __repr__(self):return str(self.c)
    def __hash__(self):return hash(self.c)
    def __eq__(self,b):return self.c==b.c
    def __bool__(self):return bool(self.c)
    @property
    def deg(self):return len(self.c)-1
    def __neg__(self):return Poly(self.r,[tuple(-x for x in a) for a in self.c])
    def __add__(self,b):
        if type(b)==int:b=self.r.p(b)
        if len(self.c)<len(b.c):return b+self
        c=list(self.c)
        for i,y in enumerate(b.c):
            c[i]=tuple(s+t for s,t in zip(c[i],y))
        return Poly(self.r,c)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return b+(-self)
    def __mul__(self,b):
        if type(b)==int:b=self.r.p(b)
        if not self or not b:return self.r.p()
        c=[self.r.zero]*(self.deg+b.deg+1)
        for i,x in enumerate(self.c):
            for j,y in enumerate(b.c):
                z=self.r.mul(x,y)
                c[i+j]=tuple(s+t for s,t in zip(c[i+j],z))
        return Poly(self.r,c)
    __rmul__=__mul__
    def prim(self):
        if not self:return self
        g=gcd(*(a for x in self.c for a in x))
        return self if g==1 else Poly(self.r,[tuple(t//g for t in x) for x in self.c])
    def shift(self,d):return Poly(self.r,[self.r.zero]*d+list(self.c))

def divrem(a,b):
    """Return Q,R with c*a=b*Q+R, some nonzero c in Q(zeta_m)."""
    assert b
    q=b.r.p()
    y=b.r.p(b.c[-1])
    while a.deg>=b.deg:
        x=a.r.p(a.c[-1]).shift(a.deg-b.deg)
        a,q=a*y-x*b,q*y+x
    return q,a

@lru_cache(50000)
def pgcd(a,b):
    if a.deg<b.deg:a,b=b,a
    while b:
        if b.deg==0:return b.r.p(1)
        a,b=b,divrem(a,b)[1].prim()
    return a.prim()

def strip(a,b):
    """Remove all roots of b from nonzero a."""
    assert a and b
    while a.deg>0:
        d=pgcd(a,b)
        if d.deg==0:break
        q,r=divrem(a,d)
        assert not r
        a=q.prim()
    return a

def setup(m):
    r=Ring(m)
    rho=r.root
    x=r.p(0,1)
    if m==5:
        # R=1 orbit, and orbit z with |z-1|^2=|1-rho^2|^2=D.
        # Variable x=z-1. Coordinates have common denominator W=x.
        W=x
        D=2-rho(2)-rho(-2)
        base=[(W,W),(x*(1+x),x+D)]
        # Generate all four internal distances and four cross distances.
        label=[(0,0,1),(0,0,2),(1,1,1),(1,1,2)]+[(1,0,j) for j in (1,2,3,4)]
    else:
        # X=(4x^2-2x-3)/(2-4x), Y=(-2x^2+2x+1)/6.
        # Orbits 1, X+Y(rho-rho^-1), -x/rho.
        W=6*(2-4*x)
        U=6*(4*x*x-2*x-3)
        V=(2-4*x)*(-2*x*x+2*x+1)*(rho(1)-rho(-1))
        base=[(W,W),(U+V,U-V),(-x*W*rho(-1),-x*W*rho(1))]
        # Labels by chord steps of the diameter table.
        label=[(0,1,0),(1,2,0),(2,0,1),(2,1,1),
               (2,2,1),(0,0,1),(1,1,1),(1,2,1)]
    def point(a,j):
        z,w=base[a]
        return z*rho(j),w*rho(-j)
    def d(i,j,k):
        z,w=point(i,0)
        v,u=point(j,k)
        return (z-v)*(w-u)
    L=[d(*args) for args in label]
    assert len(set(L))==8 and all(L)
    constraints=[]
    if m==3:
        rows=[[1,2,3],[3,5,4],[6,7,5],[8,8,8]]
        for step,row in enumerate(rows,1):
            for i,k in enumerate(row):
                constraints.append(d(i,(i+step)%3,(i+step)//3)-L[k-1])
    else:
        assert d(1,0,0)==L[1]
    start=r.p()
    for f in constraints:start=pgcd(start,f)
    assert (start.deg>0 if m==3 else not start)
    extra=[point(i,j) for i in range(1,len(base)) for j in range(m)]
    return r,W,L,start,extra

def exclude(m):
    r,W,L,start,extra=setup(m)
    impossible=[W,*L,*(a-b for a,b in combinations(L,2))]
    @lru_cache(30000)
    def clean(a):
        if not a:return a
        for b in impossible:
            if a.deg==0:break
            a=strip(a,b)
        return a
    start=clean(start)
    print("order",m,"initial equation degree",start.deg,"coefficients",start)
    ww=W*W
    mul=[[r.root(i)*v for v in L] for i in range(m)]
    stats=Counter()
    hits=[]
    for f in product(range(8),repeat=m):
        # Rotation of a putative new point preserves admissibility.
        if any(f[i:]+f[:i]<f for i in range(1,m)):continue
        stats['assignments']+=1
        def fourier(j):
            return sum(mul[(i*j)%m][f[i]] for i in range(m))
        a=start
        for j in range(2,m-1):
            a=pgcd(a,fourier(j))
            if a.deg==0:break
        if a.deg==0:continue
        stats['linear']+=1
        U=fourier(0)-m*ww
        F,G=-fourier(1),-fourier(-1)
        a=pgcd(a,F*G-m*ww*U)
        if a.deg==0:continue
        stats['norm']+=1
        a=clean(a)
        if a.deg==0:continue
        stats['valid']+=1
        pool={a}
        for i,(z,w) in enumerate(extra):
            p=m*W*z*w+W*U-F*w-G*z
            nxt=set()
            for b in pool:
                for target in L:
                    d=clean(pgcd(b,p-m*W*target))
                    if d.deg!=0:nxt.add(d)
            pool=nxt
            if not pool:break
            stats['extra'+str(i+1)]+=1
        if pool:
            hits.append((f,pool))
            if len(hits)<=10:print("possible",f,pool)
    print("counters",stats,"survivors",len(hits))
    return hits

if __name__=="__main__":
    if not __debug__:raise SystemExit('Enable assertions')
    for m in map(int,sys.argv[1:] or ['3','5']):
        assert not exclude(m)
