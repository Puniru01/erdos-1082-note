"""Two regular 5-gons on a common circle, 7 old and at most 1 new distance.
Check possible additional noncentral off-circle points over Q(zeta_5)[x].
"""
from orbit_extension import Ring, pgcd, strip, combinations, product, Counter, lru_cache
from math import gcd

def check():
    r=Ring(5)
    w=r.root
    x=r.p(0,1)
    # W=x. The second orbit has coordinates x^2/W, 1/W.
    W=x
    ww=W*W
    one=r.p(1)
    L=[ww*(2-w(i)-w(-i)) for i in (1,2)]+[(ww-x*w(i))*(one-x*w(-i)) for i in range(5)]
    assert all(L) and len(set(L))==7
    fixed=[W,*L,*(a-b for a,b in combinations(L,2))]
    @lru_cache(50000)
    def clean(a):
        if not a:return a
        for b in fixed:
            if a.deg==0:break
            a=strip(a,b)
        return a
    stats=Counter()
    hits=[]
    pre=[[w(i)*v for v in L+[r.p()]] for i in range(5)]
    for f in product(range(8),repeat=5):
        if any(f[i:]+f[:i]<f for i in range(1,5)):continue
        if len(set(f))==1:continue # centre
        stats["total"]+=1
        holes=[i for i in range(5) if f[i]==7]
        def row(k):return sum(pre[(j*k)%5][f[j]] for j in range(5))
        def coeff(k):return sum((w(j*k) for j in holes),r.p())
        A=coeff(2) if holes else one
        assert A.deg==0
        new=-row(2) if holes else r.p()
        def T(k): return A*row(k)+coeff(k)*new
        a=clean(pgcd(T(2),T(3)))
        if a.deg==0:continue
        stats['linear']+=1
        E=T(0)-5*A*ww
        F,G=-T(1),-T(-1)
        a=clean(pgcd(a,F*G-5*A*ww*E))
        if a.deg==0:continue
        stats['norm']+=1
        scaled=[A*v for v in L]
        more=[E,E-5*A*ww] # centre and on the unit circle
        if holes:
            more.extend([new,*(new-d for d in scaled)])
            scaled.append(new)
        if any(not b for b in more):continue
        def valid(u):
            u=clean(u)
            if u:
                for b in more:
                    if u.deg==0:break
                    u=strip(u,b)
            return u
        a=valid(a)
        if a.deg==0:continue
        stats['off-rings']+=1
        pool={a}
        for j in range(5):
            z,y=ww*w(j),w(-j)
            P=5*A*W*z*y+W*E-F*y-G*z
            nxt=set()
            for b in pool:
                for t in scaled:
                    g=valid(pgcd(b,P-5*W*t))
                    if g.deg!=0:nxt.add(g)
            pool=nxt
            if not pool:break
            stats['extra'+str(j+1)]+=1
        if pool:
            hits.append((f,pool))
            if len(hits)<10:print('survived',f,pool)
    print(stats,'survivors',len(hits))
    return hits
if __name__=="__main__":
    if not __debug__:raise SystemExit("Enable assertions")
    assert not check()
