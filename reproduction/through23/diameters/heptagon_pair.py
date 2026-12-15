"""Cramer's rule for three anchors, exact over cyclotomic polynomial rings.
Used with D<=10 for a matching on 14 or a full 13-cycle.
Uses only pure Python.  -O is not allowed.
"""
from itertools import product,combinations
from functools import lru_cache
from collections import Counter
from orbit_extension import Ring,Poly,pgcd,strip
import sys

class Cyclotomic(Ring):
    # monic polynomial, low to high.
    def __init__(self,n,F):
        self.F=tuple(F)
        self.order=n
        self.m=len(F)
        self.one=(1,)+(0,)*(len(F)-2)
        self.zero=(0,)*(len(F)-1)
        assert F[-1]==1
        assert self.reduce([0]*n+[1])==self.one
        assert all(self.reduce([0]*i+[1])!=self.one for i in range(1,n))
    def reduce(self,a):
        d=len(self.zero)
        for j in range(len(a)-1,d-1,-1):
            if a[j]:
                for i,v in enumerate(self.F):
                    a[j-d+i]-=v*a[j]
        return tuple((a+[0]*d)[:d])
    @lru_cache(20000)
    def mul(self,x,y):
        a=[0]*(2*len(x)-1)
        for i,b in enumerate(x):
            if b:
                for j,c in enumerate(y):
                    a[i+j]+=b*c
        return self.reduce(a)
    def root(self,j):
        return self.p(self.reduce([0]*(j%self.order)+[1]))

def setup(case):
    m=7
    if case=='hexagon':
        m=6
        r=Cyclotomic(6,[1,-1,1])
        w=r.root
        case='circle'
    elif case=='fixed':
        r=Cyclotomic(28,[1,0,-1,0,1,0,-1,0,1,0,-1,0,1])
        w=lambda i:r.root(4*i)
    else:
        r=Ring(m)
        w=r.root
    one=r.p(1)
    x=r.p(0,1)
    if case=='circle':
        W=x
        z,y=x*x,one
    elif case=='variable':
        W=one
        z=y=-x
    elif case=='fixed':
        W=one
        z=y=one-r.root(1)-r.root(-1)
    else:raise ValueError(case)
    targets=[(W*w(j),W*w(-j)) for j in range(m)]
    targets+=[(z*w(j),y*w(-j)) for j in range(m)]
    palette=[]
    for ((p,q),(v,t)) in combinations(targets,2):
        d=(p-v)*(q-t)
        if d not in palette:palette.append(d)
    if case=='fixed':
        assert len(palette)==9
        palette.append(x)
    assert len(palette)==(9 if m==6 else 10)
    return m,r,w,W,targets,palette

def test(case):
    m,r,w,W,targets,L=setup(case)
    circle=(case in ('hexagon','circle'))
    ww=W*W
    A,B=1-w(-1),1-w(1)
    det=A*A-B*B
    assert det.deg==0
    bad=[W,*L,*(a-b for a,b in combinations(L,2))]
    assert all(bad)
    @lru_cache(50000)
    def valid(a):
        if not a:return a
        for b in bad:
            if a.deg==0:break
            a=strip(a,b)
        return a
    stats=Counter()
    survivors=[]
    alt=[det*W*t for t in L]
    Y=[targets[i] for i in [*range(m,2*m),*range(2,m-1)]]
    for f in product(range(len(L)),repeat=3):
        # The three chosen anchors are 1, rho, rho^-1.
        u,v,t=(L[j] for j in f)
        P=A*(v-u)-B*(t-u)
        Q=A*(t-u)-B*(v-u)
        E=det*(u-ww)+P+Q
        F=P*Q-det*ww*E
        a=valid(F.prim())
        stats['assignments']+=1
        if a.deg==0:continue
        stats['norm']+=1
        if circle:
            if not E or not E-det*ww:continue
            # When a is zero, enforce these exclusions again after splitting.
            if a:a=strip(strip(a,E),E-det*ww)
            if a.deg==0:continue
            stats['offcircle']+=1
        pool={a}
        for i,(z,y) in enumerate(Y):
            h=det*W*z*y+W*E-P*y-Q*z
            nxt=set()
            for b in pool:
                for v in alt:
                    d=valid(pgcd(b,h-v))
                    if circle and d:d=strip(strip(d,E),E-det*ww)
                    if d.deg!=0:nxt.add(d)
            pool=nxt
            if not pool:break
            stats['hit'+str(i+1)]+=1
        if pool:
            survivors.append((f,pool))
            if len(survivors)<=6:print('possible',f,[d.deg for d in pool])
    print(case,stats,'unresolved',len(survivors),flush=True)
    return survivors
if __name__=="__main__":
    if not __debug__:raise SystemExit("Enable assertions")
    for c in sys.argv[1:] or ['circle','variable','fixed']:
        assert not test(c)
