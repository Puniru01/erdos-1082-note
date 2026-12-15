"""Parametrization and complete root sieve for the seven-point curves."""
from itertools import product, combinations, combinations_with_replacement, chain
from functools import lru_cache
from math import gcd, prod
from algebra import Poly, Q, Z, independent, kernel, init, table, triangles
from extension import area
def equations(p,N):
    q=max(p)+1
    _,X,M,_,_,_=init(q)
    n=N.tolist()
    I=independent(Z(n[:q]))
    assert len(I)==3 and I[0]==0
    A=Z([n[i] for i in I])
    J=independent(A.transpose())
    R=Q([[n[i][j] for j in J] for i in I])
    L=Q([[n[i][j] for j in J] for i in range(q)])*R.inv()
    assert L*Q(A)==Q(n[:q])
    B=Z([n[M[3][0,i,j]] for i,j in combinations_with_replacement(I,2)])
    W=kernel(B.transpose())
    assert W.ncols()==1
    a,b,c,d,e,f=W.entries()
    H=Z([[2*a,b,c],[b,2*d,e],[c,e,2*f]])
    assert H.det()!=0
    G=tuple(int(x)//gcd(*map(int,W.entries())) for x in W.entries())
    return I,L,G

def quad(G,P):
    x,y,z=P
    a,b,c,d,e,f=G
    return a*x*x+b*x*y+c*x*z+d*y*y+e*y*z+f*z*z
def solve_conic(G):
    for r in range(1,20):
        for p in product(range(r+1),range(-r,r+1),range(-r,r+1)):
            if max(map(abs,p))==r and quad(G,p)==0:return p
    raise ValueError(G)

def conic(p,N):
    I,L,G=equations(p,N)
    P=solve_conic(G)
    k=next(i for i,z in enumerate(P) if z)
    a,b=[i for i in range(3) if i!=k]
    Y=[Poly([])]*3
    Y[a]=Poly([1])
    Y[b]=Poly([0,1])
    C=quad(G,Y)
    M=quad(G,[x+y for x,y in zip(P,Y)])-C
    W=[C*x-M*y for x,y in zip(P,Y)]
    assert not quad(G,W)
    X=[sum((y*c for y,c in zip(W,a)),Poly([])) for a in L.tolist()]
    return X

def rational(i,p,N):
    """Return vector of homogeneous squared lengths and, when needed, its value at infinity."""
    t=Poly([0,1]);one=Poly([1])
    if N.ncols()==7:
        X=conic(p,N)
        return X,[Poly([v[2]]) for v in X]
    if i in (502,567):
        # a is free, b=1-a (502) or 1+a (567), s^2=... from 3*s^2=C^2.
        z=1 if i==567 else -1
        # s=1+t*a. 3*(1+t*a)^2=4*a^2+d*a+3.
        d=8 if i==567 else -4
        a=d-6*t
        h=3*t*t-4
        s=h+t*a
        b=h+z*a
        X=[3*(s+b)**2+a*a,3*(s+z*a)**2+b*b,4*b*b if i==567 else 4*(h*h-a*h+a*a),4*a*a,4*h*h,4*(h*h+a*h+a*a) if i==567 else 4*b*b]
        # a=0 would merge vertices. The parameter chart misses no eligible point.
        return X,None
    if i==4408:
        a=1-t*t;h=2-t
        x=4*(t-1)**2
        return [4*a*a*h,x,4*t*t*h,4*h,x+4*t*h,x+4*t*h+4*a*t*h],None
    if i==4516:
        z=[2*one,t]
        for j in range(4):
            z.append(t*z[-1]-z[-2])
        return [2-z[j] for j in (5,3,2,4,1)]+[one],None
    raise ValueError(i)

def polykey(x):
    return tuple(x.coeffs())
def monic(f):
    return f/f.leading_coefficient() if f else f
def compact(R,H):
    def clean(x):
        g=x.gcd(H)
        a=x//g;b=H//g
        d=b.leading_coefficient()
        return polykey(a/d),polykey(b/d)
    return tuple(clean(x) for x in R[:3])

def partitions(entries):
    """An exact partition of the finite parameter roots by valid descriptions."""
    bins={}
    for f,a in entries:
        f=monic(f)
        if f.degree()<1:continue
        for k,S in list(bins.items()):
            h=type(f)(list(k))
            g=h.gcd(f)
            if g.degree()<1:continue
            del bins[k]
            if g.degree()<h.degree():bins[polykey(h//g)]=S
            bins[polykey(g)]=S|{a}
            f=f//g
            if f.degree()<1:break
        if f.degree()>=1:bins[polykey(f)]={a}
    # No two bins overlap. For every record the product of all bins
    # carrying that description vanishes on the record's full root set.
    if bins:
        rows=[(type(entries[0][0])(list(k)),v) for k,v in bins.items()]
        assert all(u.gcd(v).degree()==0 for (u,_),(v,_) in combinations(rows,2))
        for f,desc in entries:
            for h,S in rows:
                if desc in S:f=f//f.gcd(h)
            assert f.degree()==0
    return bins

def split(f,R,old,limit):
    """Split the square-free f exactly according to each spoke's old/new colour."""
    def rec(f,codes,L):
        if len(codes)==len(R):
            yield f,codes
            return
        x=R[len(codes)]
        for j,v in enumerate(L):
            g=f.gcd(x-v)
            if g.degree()>0:
                yield from rec(g,codes+[j],L)
                f=f//g
                if f.degree()<=0:return
        if len(L)<limit:
            yield from rec(f,codes+[len(L)],L+[x])
    yield from rec(f,[],old)

def roots(E,R,old,b):
    """If a generic assignment exceeds the budget, any valid specialization
    merges two among b+1 new values or merges one of them with an old value."""
    if E:
        if E.degree()>0:yield E
        return
    V=[]
    for x in R:
        if x not in old and x not in V:V.append(x)
        if len(V)>b:
            for a,v in chain(product(V,old),combinations(V,2)):
                g=a-v
                assert g
                if g.degree()>0:yield g
            return
    yield None

def prep(p,L):
    D=table(p,L)
    bad=L+[x-y for x,y in combinations(L,2)]+[area(L[i],L[j],L[k]) for i,j,k in triangles(p)]
    assert all(bad)
    extra=prod(bad)
    return D,monic(extra//extra.gcd(extra.derivative()))

def descriptions(D,L,limit=7,exhaustive=True):
    q=len(L)
    b=limit-q
    n=len(D)
    V=range(n)
    assert n>=2*b+3
    for i,j,k in combinations(V,3):
        U,V0,Z=D[i][j],D[i][k],D[j][k]
        W=U+V0-Z
        H=area(U,V0,Z)
        old=[H*x for x in L]
        u=[U+D[i][a]-D[j][a] for a in V]
        v=[V0+D[i][a]-D[k][a] for a in V]
        T=[H*x for x in D[i]]
        for spec in chain([None],product(range(q),repeat=3) if exhaustive or k<2*b+3 else []):
            if spec is None:
                A=U;B=V0;C=U*V0*Z;E=H-H
            else:
                a,y,z=spec
                A=U+L[a]-L[y];B=V0+L[a]-L[z];C=old[a]
                E=V0*A*A+U*B*B-W*A*B-C
                if E and E.degree()==0:continue
            e=2*V0*A-W*B
            f=2*U*B-W*A
            R=[C+T[a]-e*u[a]-f*v[a] for a in V]
            if all(R):yield (i,j,k,spec),E,H,old,R

def sieve(p,L,limit=7,exhaustive=True):
    q=len(L);b=limit-q
    D,bad=prep(p,L)
    V=range(len(D))
    generic={}
    records=[]
    @lru_cache(4096)
    def clean(k):
        f=type(L[0])(list(k))
        f=f//f.gcd(f.derivative())
        return f//f.gcd(bad)
    for desc,E,H,old,R in descriptions(D,L,limit,exhaustive):
        i,j,k,spec=desc
        for u in roots(E,R,old,b):
            if u is None:
                if all(area(R[a],R[c],H*D[a][c]) for a,c in combinations(V,2)):
                    generic.setdefault(compact(R,H),(H,R,desc))
                continue
            f=clean(polykey(monic(u)))
            if f.degree()<1:continue
            for v,codes in split(f,R,old,limit):
                A=[a for a,z in enumerate(codes) if z<q]
                if len(A)>=3 and (exhaustive or A[2]<2*b+3):
                    if spec is None or A[:3]!=[i,j,k]:continue
                else:
                    if spec is not None:continue
                    first=next(T for T in combinations(V,3) if len({codes[a] for a in T})==1)
                    if first!=(i,j,k):continue
                for a,c in combinations(V,2):
                    v=v//v.gcd(area(R[a],R[c],H*D[a][c]))
                    if v.degree()<=0:break
                if v.degree()>0:
                    records.append((v,desc))
    return list(generic.values()),partitions(records)

def gram_check(p,L):
    D=table(p,L)
    u,v,w=D[0][1],D[0][2],D[0][1]+D[0][2]-D[1][2]
    H=u*4*v-w*w
    a=[D[i][0]+u-D[i][1] for i in range(7)]
    b=[D[i][0]+v-D[i][2] for i in range(7)]
    for i,j in combinations(range(7),2):
        A=a[i]-a[j]
        B=b[i]-b[j]
        assert not v*A*A+u*B*B-w*A*B-H*D[i][j],(i,j)

def lcm(x,y):
    return monic((x//x.gcd(y))*y)

def gcd_many(term):
    r=term[0]
    for x in term[1:]:r=r.gcd(x)
    return r
def merge_generic(p,L,G):
    D=table(p,L)
    H=L[0]*0+1
    for d,R,_ in G:
        g=gcd_many([d]+R)
        H=lcm(H,d//g)
    C=[[x*H//d for x in R] for d,R,_ in G]
    U,V,W=D[0][1],D[0][2],D[0][1]+D[0][2]-D[1][2]
    h=4*U*V-W*W
    q=len(D);n=q+len(C)
    T=[[L[0]*0]*n for _ in range(n)]
    for i in range(q):
        for j in range(q):
            T[i][j]=D[i][j]*H*H*h
        for j,R in enumerate(C):
            T[i][j+q]=T[j+q][i]=R[i]*H*h
    P=[(R[0]-R[1],R[0]-R[2]) for R in C]
    for i,j in combinations(range(len(C)),2):
        A=P[i][0]-P[j][0]
        B=P[i][1]-P[j][1]
        Z=V*A*A+U*B*B-W*A*B
        T[i+q][j+q]=T[j+q][i+q]=Z
    g=gcd_many([T[i][j] for i,j in combinations(range(n),2)])
    Q=[[v//g for v in row] for row in T]
    old=[x*H*H*h//g for x in L]
    return Q,old

def generic_branches(p,L,G):
    """Enumerate sets of five candidates defined over the rational function
    field. Keep exceptional polynomial equalities at every palette cut."""
    if len(G)<5:return [],[]
    Q,old=merge_generic(p,L,G)
    n=len(Q)
    b=7-len(L)
    exc={}
    survivors=[]
    def visit(P,Y,U):
        if len(P)==12:
            survivors.append((P,[[Q[i][j] for i in P] for j in P],old+U))
            return
        for j,x in enumerate(Y):
            if len(Y)-j+len(P)<12:return
            if any(not Q[x][i] for i in P):continue
            if any(not area(Q[x][i],Q[x][k],Q[i][k]) for i,k in combinations(P,2)):continue
            V=U[:]
            for i in P:
                z=Q[x][i]
                if z not in old and z not in V:
                    V.append(z)
                    if len(V)>b:break
            if len(V)>b:
                for u,v in chain(product(V,old),combinations(V,2)):
                    f=monic(u-v)
                    assert f
                    if f.degree()>0:exc[polykey(f)]=f
                continue
            visit(P+[x],Y[j+1:],V)
    visit(list(range(7)),list(range(7,n)),[])
    return survivors,list(exc.values())
