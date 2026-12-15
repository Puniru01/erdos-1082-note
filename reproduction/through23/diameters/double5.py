"""Two regular pentagons centred at zero with nine exact distances.
Each sequence about an off-centre point is determined up to the dihedral
group by its increasing distinct labels and the kind of symmetry axis.
"""
from orbit_extension import Ring,Poly,pgcd,strip
from itertools import combinations,product
from functools import lru_cache
from collections import Counter
from dihedral import arrays

def orderings():
    # Distances to rho^j along a direction with argument in [0,pi/5].
    for f in combinations(range(9),5):
        yield tuple(f[j] for j in (0,1,3,4,2))
    for a,b,c in combinations(range(9),3):
        yield a,b,c,c,b
        yield a,a,b,c,b

def spectrum(f):
    return [[sum(w(i*j)*L[d][t] for i,d in enumerate(f)) for t in range(4)]
            for j in (0,1,-1,2,-2)]
def compatible(F,G):
    return [*F[3:],*G[3:],[u-v-t for u,v,t in zip(F[0],G[0],
                                                [R.p(5),O,O,R.p(-5)])]]

def modval(a):
    return sum(k*pow(root,i,p) for i,k in enumerate(a.c[0]))%p if a else 0

def rank4(E):
    B={}
    for row in E:
        for h in range(4):
            k=row[h]%p
            if not k:continue
            if h not in B:
                if len(B)==3:return True
                v=pow(k,-1,p)
                B[h]=[u*v%p for u in row]
                break
            row=[u-k*v for u,v in zip(row,B[h])]
    return False

def ech(E):
    B={}
    for row in E:
        for h in range(4):
            k=row[h]
            if not k:continue
            if h not in B:
                B[h]=row
                break
            row=[B[h][h]*u-k*v for u,v in zip(row,B[h])]
    return B

def setup():
    global R,w,O,L,p,root
    R=Ring(5)
    w=R.root
    O=R.p()
    L=[None]*9
    a=list(arrays(10,5))[103]
    assert max(a)==8
    for (i,j),h in zip(combinations(range(10),2),a):
        r,t=i//2,j//2
        q=2-w(r-t)-w(t-r)
        if i%2==j%2:
            u=[q,O,O,O] if i%2==0 else [O,O,O,q]
        else:
            if i%2==1:r,t=t,r
            u=[w(0),-w(t-r),-w(r-t),w(0)]
        if L[h] is not None:assert L[h]==u
        L[h]=u
    assert all(L)
    p=101
    root=pow(2,20,p)
    assert root!=1 and pow(root,5,p)==1 and all(p%b for b in range(2,11))

def go():
    setup()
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
            B=ech(compatible(F,G))
            C['rank',len(B)]+=1
            if len(B)<3 and C['rank',len(B)]<=5:print(f,g)
    print(C,flush=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    go()
