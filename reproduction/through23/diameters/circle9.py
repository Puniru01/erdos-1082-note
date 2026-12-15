"""Off-circle point test for circular tables of 10 vertices with 9 allowed labels.
Uses exact univariate gcd over Q after parametrizing the variable rotation.
"""
from angle_rank import reduced
from field_checks import chords
from fans9_elim import base
from flint import fmpq_poly as Poly
from itertools import combinations,product
from collections import Counter
from functools import lru_cache
from math import gcd
import sys

def offcircle(s,A):
    assert s in (2,4,6)
    d=3 if s==6 else 1
    gap=[tuple(int(a*s) for a in v) for v in A]
    assert all(a==b*s for g,v in zip(gap,A) for a,b in zip(g,v))
    def plus(x,y):return (x[0]+y[0])%s,x[1]+y[1]
    def diff(x,y):return (x[0]-y[0])%s,x[1]-y[1]
    X=[(0,0)]
    for v in gap:X.append(plus(X[-1],v))
    assert X.pop()==(0,0)
    assert X[5]==(s//2,0)
    m=max(abs(a[1]-b[1]) for a,b in combinations(X,2))
    one=Poly([1])
    w=Poly([1,0,d])
    W=w**m
    unit={2:(-one,0*one),4:(0*one,one),6:(one/2,one/2)}[s]
    def mul(a,b):
        return a[0]*b[0]-d*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
    @lru_cache(None)
    def trig(k,j):
        y=(w**(m-abs(j)),0*one)
        for h in range(k):y=mul(y,unit)
        top=(Poly([1,0,-d]),Poly([0,2 if j>0 else -2]))
        for h in range(abs(j)):y=mul(y,top)
        assert y[0]**2+d*y[1]**2==W**2
        return y
    C,B=zip(*(trig(*a) for a in X))
    L=[]
    for a,b in combinations(X,2):
        h=W-trig(*diff(a,b))[0]
        if h not in L:L.append(h)
    assert len(L)==9
    def strip(a,f):
        assert a and f
        while a.degree()>0:
            b=a.gcd(f)
            if not b.degree():break
            a,r=divmod(a,b)
            assert not r
        return a
    exc=[W,B[1],*L,*(a-b for a,b in combinations(L,2))]
    assert all(exc)
    ban=one
    for f in exc:ban*=f//f.gcd(ban)
    out=[];stats=Counter()
    for i,j,k in product(range(9),repeat=3):
        a,b,c=L[i],L[j],L[k]
        R=a+b-W
        if not R or R==W:continue
        U=b-a
        V=(a+b-2*c)*W-U*C[1]
        F=U**2*d*B[1]**2+V**2-4*R*W*d*B[1]**2
        def clean(f):
            if f:
                for g in (R,R-W,ban):f=strip(f,g)
            return f
        f=clean(F)
        if f.degree()==0:continue
        stats['norm']+=1
        pool=[f]
        for h in (6,2,7,3,8,4,9):
            base=(a+b)*W*B[1]-U*C[h]*B[1]-V*B[h]
            eq=[base-2*u*W*B[1] for u in L]
            nxt=[]
            for g in pool:
                for e in eq:
                    r=g.gcd(e) if g else clean(e)
                    if r.degree()!=0 and r not in nxt:nxt.append(r)
            pool=nxt
            if not pool:break
            stats[h]+=1
        if pool:out.append((i,j,k,pool))
    print(s,gap[:5],stats,'left',len(out),flush=True)
    if out:print(out[:3])
    return out

def main():
    C=Counter()
    done=set()
    for (q,f,s),A,i in reduced():
        C[q,f,s]+=1
        if not f:
            # A subset of a regular s-gon. At least 2 chord matches force
            # r into the trace field and the off-axis to be a half-grid ray.
            assert all((v[0]*s).denominator==1 for v in A)
            need=5-(9-q)
            assert need>=2
            b=next(b for b in range(2,s+1) if gcd(b,s)==1)
            if b>=need:
                p={14:197,18:37}[s]
                assert chords(s,p)<need
        elif q==7:
            assert i==86 and f==1 and A[::2]==(A[0],)*5 and A[1::2]==(A[1],)*5
            assert 5*(A[0][0]+A[1][0])==1
            assert A[0][1]+A[1][1]==0
        else:
            assert f==1 and q==9
            if A not in done:assert not offcircle(s,A)
            done.add(A)
    print(C,len(done),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit("Enable assertions")
    main()
