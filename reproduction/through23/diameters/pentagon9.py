"""Ten endpoints with two regular pentagons and 7 or 8 labels.
Test an off-centre extension within a total of nine, allowing new labels.
"""
from orbit_extension import Ring,pgcd,strip
from itertools import combinations,product
from functools import lru_cache
from collections import Counter
import sys

def test(q):
    R=Ring(5)
    w=R.root
    x=R.p(0,1)
    W=x
    if q==7:
        z,y=x*x,R.p(1)
    elif q==8:
        z,y=x*(1+x),x+(2-w(2)-w(-2))
    else:raise AssertionError(q)
    X=[(W*w(i),W*w(-i)) for i in range(5)]
    X+=[(z*w(i),y*w(-i)) for i in range(5)]
    L=[]
    for (a,b),(u,v) in combinations(X,2):
        d=(a-u)*(b-v)
        if d not in L:L.append(d)
    assert len(L)==q
    ban=[W,*L,*(a-b for a,b in combinations(L,2))]
    assert all(ban)
    @lru_cache(20000)
    def valid(a):
        if not a:return a
        for b in ban:
            if a.deg==0:break
            a=strip(a,b)
        return a
    stats=Counter()
    leftovers=[]
    for h in [1,2]:
        A,B=1-w(-h),1-w(h)
        det=A*A-B*B
        assert det.deg==0
        alt=[det*W*d for d in L]
        Y=[X[j] for j in [2*h%5,-2*h%5,*range(5,10)]]
        for ids in product(range(q),repeat=3):
            if q==7 and len(set(ids))!=3:continue
            if len(set(ids))==1:continue
            u,v,t=[L[j] for j in ids]
            P=A*(v-u)-B*(t-u)
            Q=A*(t-u)-B*(v-u)
            E=det*(u-W*W)+P+Q
            F=P*Q-det*W*W*E
            stats['assignments']+=1
            exc=[E]+([E-det*W*W] if q==7 else [])
            if not all(exc):continue
            def clean(a):
                a=valid(a)
                if a:
                    for b in exc:a=strip(a,b)
                return a
            a=clean(F.prim())
            if a.deg==0:continue
            stats['norm']+=1
            pool={(a,())}
            for i,(v,t) in enumerate(Y):
                G=det*W*v*t+W*E-P*t-Q*v
                if not G:pool=set();break
                nxt=set()
                for b,news in pool:
                    for d in (*alt,*news):
                        j=clean(pgcd(b,G-d))
                        if j.deg!=0:nxt.add((j,news))
                    if q+len(news)<9:nxt.add((b,news+(G,)))
                pool=nxt
                if not pool:break
                stats['hit'+str(i+1)]+=1
            if pool:
                leftovers.append((h,ids,pool))
                if len(leftovers)<=4:print(h,ids,[a.deg for a,L in pool],flush=True)
    print(q,stats,'unresolved',len(leftovers),flush=True)
    return leftovers

if __name__=='__main__':
    if not __debug__:raise SystemExit("Enable assertions")
    for q in map(int,sys.argv[1:] or (7,8)):
        assert not test(q)
