"""The U9 subset on a circle: Kneser cases h=3,5 and one new label."""
from orbit_extension import Ring,pgcd,strip
from itertools import combinations,product
from functools import lru_cache
from collections import Counter
import sys

def test(m,shift,eight=False):
    q=7
    R=Ring(m)
    w=R.root
    x=R.p(0,1)
    exps=[0,1] if m==5 else ([0,1,2] if shift==0 else [0,1,-1])
    t=max(map(abs,exps))
    W=x if t==1 else x*x
    assert t in (1,2)
    X=[(w(i).shift(t+a),w(-i).shift(t-a)) for a in exps for i in range(m)]
    assert all(a*b==W*W for a,b in X)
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
    for h in ([1,2] if m==5 else [1]):
        A,B=1-w(-h),1-w(h)
        det=A*A-B*B
        assert det.deg==0
        alt=[det*W*d for d in L]
        Y=(X[5:]+[X[2*h%5],X[-2*h%5]]) if m==5 else X[3:]
        if eight:
            assert m==5
            Y=X[5:9]+[X[3]]   # first pentagon missing index 2 and second index 4
            if h==2:continue
        for ids in product(range(q),repeat=3):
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
            pool={(a,(),0)}
            for i,(v,t) in enumerate(Y):
                G=det*W*v*t+W*E-P*t-Q*v
                nxt=set()
                for b,news,miss in pool:
                    if not eight and m==5 and i<5 and not miss:nxt.add((b,news,1))
                    if not G:continue
                    for d in (*alt,*news):
                        j=clean(pgcd(b,G-d))
                        if j.deg!=0:nxt.add((j,news,miss))
                    if not news and not eight:nxt.add((b,(G,),miss))
                pool=nxt
                if not pool:break
                stats['hit'+str(i+1)]+=1
            if pool:
                leftovers.append((h,ids,pool))
                if len(leftovers)<=4:print(h,ids,[a.deg for a,L,miss in pool],flush=True)
    print(m,shift,stats,'unresolved',len(leftovers),flush=True)
    return leftovers

if __name__=="__main__":
    if not __debug__:raise SystemExit("Enable assertions")
    for m,c in [(3,0),(3,1),(5,0)]:
        assert not test(m,c)
    assert not test(5,0,True)
