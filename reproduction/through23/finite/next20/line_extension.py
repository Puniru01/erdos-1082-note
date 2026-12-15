"""Given one linear constraint and a fixed old spoke, extend the coefficient
field by at most two, recovering all possibilities; exact without ordering roots."""
from extend14 import A
from extension import inverse, area, key, good_point, unique, universe, all_distances, cliques
from itertools import combinations, product
from functools import lru_cache
from collections import Counter,defaultdict

def quadratic(F,a,b,seq):
    """All values u+t*v mod F and t^2+a*t+b. Factor once using t+k*z."""
    z=A.Poly([0,1]);zero=A.Poly([]);one=A.Poly([1])
    if not (a*a-4*b)%F:
        yield F,[(u-a*v/2)%F for u,v in seq]
        return
    d=F.degree()
    def cat(u,v):return [u[i] for i in range(d)]+[v[i] for i in range(d)]
    for k in range(1,4*d*d+2):
        u,v=one,zero
        M=[]
        for _ in range(2*d):
            M.append(cat(u,v))
            u,v=((k*z*u-b*v)%F,(u+(k*z-a)*v)%F)
        B=A.Q(M)
        if B.rank()!=2*d:continue
        T=A.Q([cat(u,v),cat(z%F,zero),cat(zero,one)])
        X=T*B.inv()
        assert X*B==T
        R,Z,Y=[A.Poly(x) for x in X.tolist()]
        G=z**(2*d)-R
        assert G.gcd(G.derivative())==1
        assert not (Y+k*Z-z)%G and not F(Z)%G and not (Y*Y+a(Z)*Y+b(Z))%G
        C,P=G.factor()
        Q=A.Poly([C])
        for g,e in P:Q*=g**e
        assert Q==G
        for g,e in P:
            Z0=Z%g
            Y0=Y%g
            @lru_cache(None)
            def evaluate(k):return A.Poly(list(k))(Z0)%g
            yield g,[(evaluate(key(x))+Y0*evaluate(key(y)))%g for x,y in seq]
        return
    raise AssertionError("No primitive element")

def joinaxis(D,L,F,i,j,diff,h,old):
    """Place x subject to d(x,i)^2-d(x,j)^2=diff, d(x,h)^2=old."""
    n=len(D)
    U,V=D[0][1],D[0][2]
    W=U+V-D[1][2]
    P=[D[0][k]+U-D[1][k] for k in range(n)]
    Q=[D[0][k]+V-D[2][k] for k in range(n)]
    A0,B,C=P[j]-P[i],Q[j]-Q[i],D[0][j]-D[0][i]+diff
    z=A.Poly([]);one=A.Poly([1])
    if A0:
        y=inverse(A0,F)
        u,v=(C*y%F,-B*y%F),(z,one)
    else:
        y=inverse(B,F)
        u,v=(z,one),(C*y%F,z)
    R=[]
    for k in range(n):
        a=P[k]-P[h];b=Q[k]-Q[h]
        R.append(((old+D[0][k]-D[0][h]-u[0]*a-v[0]*b)%F,(-u[1]*a-v[1]*b)%F))
    assert R[h]==(old,z) and R[i][1]==R[j][1] and R[i][0]-R[j][0]==diff
    t2=(U*u[1]**2+V*v[1]**2+W*u[1]*v[1])%F
    t1=(2*U*u[0]*u[1]+2*V*v[0]*v[1]+W*(u[0]*v[1]+u[1]*v[0])-R[0][1])%F
    t0=(U*u[0]**2+V*v[0]**2+W*u[0]*v[0]-R[0][0])%F
    w=inverse(t2,F)
    for g,H in quadratic(F,t1*w%F,t0*w%F,[(v,z) for v in L]+R):
        M,d=H[:len(L)],H[len(L):]
        E=[[z if not a else M[L.index(a)] for a in row] for row in D]
        assert d[h]==M[L.index(old)]
        yield g,M,E,d

def line_groups(D,F):
    n=len(D)
    def bis(i,j):
        u=[D[0][j]-D[0][i]-D[1][j]+D[1][i],
           D[0][j]-D[0][i]-D[2][j]+D[2][i],D[0][j]-D[0][i]]
        w=inverse(next(t for t in u if t),F)
        return tuple(key(t*w%F) for t in u)
    H=defaultdict(list)
    for i,j in combinations(range(n),2):H[bis(i,j)].append((i,j))
    return list(H.values())

def residual_axis(D,F,P,q):
    """At most two old spokes. The only case with as few as q-3
    repeated new pairs uses two old spokes. If their difference
    fails to determine the point on this axis, the old segment must
    be parallel to the repeated-new segments. It need not be mirrored.
    """
    if len(P)>=q-2:return True
    if len(P)<q-3:return False
    i,j=P[0]
    R=[h for h in range(7) if all(h not in e for e in P)]
    def normal(i,j):
        return (D[0][j]-D[0][i]-D[1][j]+D[1][i],
                D[0][j]-D[0][i]-D[2][j]+D[2][i])
    a,b=normal(i,j)
    for k,l in combinations(R,2):
        u,v=normal(k,l)
        if not (a*v-b*u)%F:return True
    return False

def no_middle(D,d,q):
    for h in range(7):
        L=unique([D[i][j] for i,j in combinations(range(7),2) if i!=h and j!=h]+[d[i] for i in range(7) if i!=h])
        if q<len(L)<7:return False
    return True

def follow(F,D,L,d):
    q=len(L)
    H=unique(L+d)
    if len(H)>8 or not good_point(d,D,F) or not no_middle(D,d,q):return -1
    assert len(H)>=7
    E=all_distances(D,[d],F)
    W=universe(E,H,F,8,False)
    if len(W)<6:return len(W)
    Q=all_distances(E,W,F)
    for S,B in cliques(Q,8,14,F,8):
        Z=universe(S,B,F,9,False)
        print("14-table",len(B),"extra",len(Z),flush=True)
        if len(Z)>=6:
            M=all_distances(S,Z,F)
            assert next(cliques(M,14,20,F,9),None) is None
    # Code 6 means that every possible 14-table was tested directly
    # against the final budget. Codes 0..5 are single-point counts.
    return 6

def check_axes(D,L,F):
    """If <=2 old spokes, no triple, and all repeated-new pairs share an axis."""
    q=len(L);H=Counter()
    z=A.Poly([])
    if q==3:
        # All seven old vertices form a regular heptagon, all spokes distinct.
        for i,j in combinations(range(7),2):
            for a,b in product(L,repeat=2):
                if a==b:continue
                for g,M,E,d in joinaxis(D,L,F,i,j,a-b,i,a):
                    if len(unique(d))<7:continue
                    H[follow(g,E,M,d)]+=1
        return H
    for P in line_groups(D,F):
        if not residual_axis(D,F,P,q):continue
        i,j=P[0]
        if sum(D[i][a]==D[j][a] for a in range(7))>=2:continue
        unmatched=[k for k in range(7) if all(k not in e for e in P)]
        for h in unmatched+[x for x,y in P]:
            for c in L:
                for g,M,E,d in joinaxis(D,L,F,i,j,z,h,c):
                    if sum(x in M for x in d)>2:continue
                    if not all(d[x]==d[y] for x,y in P):raise AssertionError
                    H[follow(g,E,M,d)]+=1
    return H

if __name__=="__main__":
    from small14 import groups
    for (i,j),p,f,L in groups():
        if len(L)==5 and i not in (1261,2021,2214,3394,3895,4004):continue
        D=A.table(p,L)
        print(i,check_axes(D,L,f),flush=True)
