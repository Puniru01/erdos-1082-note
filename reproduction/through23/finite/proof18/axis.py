"""Small cores under the condition that no seven vertices have 5 or 6 distances."""
from extension import Poly, inverse, universe, good_point, key, unique
from itertools import chain
from collections import Counter, defaultdict
from itertools import combinations, product

def sums_k(D,L,f):
    V=range(7)
    q=len(L)
    U,V0,W=D[0][1],D[0][2],D[0][1]+D[0][2]-D[1][2]
    def bis(i,j):
        return (D[0][j]-D[0][i]-D[1][j]+D[1][i],
                D[0][j]-D[0][i]-D[2][j]+D[2][i],
                D[0][j]-D[0][i])
    lines={e:bis(*e) for e in combinations(V,2)}
    def normalize3(v):
        t=inverse(next(z for z in v if z),f)
        return tuple(key((u*t)%f) for u in v)
    classes=defaultdict(list)
    for e,line in lines.items():
        classes[normalize3(line)].append(e)
    def admissible(d):
        for h in V:
            C=unique([D[i][j] for i,j in combinations(V,2) if i!=h and j!=h]+[d[i] for i in V if i!=h])
            if q<len(C)<7:return False
        return True
    fixed={}
    for e,g in combinations([P[0] for P in classes.values()],2):
        a,b,c=lines[e]
        A,B,C=lines[g]
        h=(a*B-A*b)%f
        if not h:continue
        E=inverse(h,f)
        u=((c*B-b*C)*E)%f
        v=((a*C-c*A)*E)%f
        r=(U*u*u+V0*v*v+W*u*v)%f
        d=[(D[0][i]+r-u*(D[0][i]+U-D[1][i])-v*(D[0][i]+V0-D[2][i]))%f for i in V]
        if not good_point(d,D,f) or not admissible(d):continue
        if len(unique(L+d))>7:continue
        fixed[key(u),key(v)]=d
    A=universe(D,L,f,q)
    B=[d for d in fixed.values() if len(unique(L+d))>q]
    for d in B:
        news=[x for x in unique(d) if x not in L]
        assert len(news)==3 and all(d.count(x)>=2 for x in news)
    axes=[P for P in classes.values() if len(P)>=3]
    return A,B,axes


def placement(D,L,f,E,c):
    """Let s be the sum of the three repeated squared lengths. Each x on an axis
    a*u+b*v=e and at old distance c from the unmatched vertex j obeys
    r_i = c+D0i-D0j-u*(A_i-A_j)-v*(B_i-B_j).
    """
    V=range(7)
    j,=set(V)-set(k for pair in E for k in pair)
    U,V0,W=D[0][1],D[0][2],D[0][1]+D[0][2]-D[1][2]
    A=[D[0][h]+U-D[1][h] for h in V]
    B=[D[0][h]+V0-D[2][h] for h in V]
    x,y=E[0]
    a,b,e=A[x]-A[y],B[x]-B[y],D[0][x]-D[0][y]
    if a:
        u=(e*inverse(a,f)%f,(-b)*inverse(a,f)%f)
        v=(Poly([]),Poly([1]))
    else:
        assert b
        u=(Poly([]),Poly([1]))
        v=(e*inverse(b,f)%f,Poly([]))
    R=[((c+D[0][h]-D[0][j]-u[0]*(A[h]-A[j])-v[0]*(B[h]-B[j]))%f,(-u[1]*(A[h]-A[j])-v[1]*(B[h]-B[j]))%f) for h in V]
    assert all(R[i]==R[k] for i,k in E)
    R0=[R[i] for i,k in E]
    s0=sum((r[0] for r in R0),Poly([]))%f
    s1=sum((r[1] for r in R0),Poly([]))%f
    t2=(U*u[1]**2+V0*v[1]**2+W*u[1]*v[1])%f
    t1=(2*U*u[0]*u[1]+2*V0*v[0]*v[1]+W*(u[0]*v[1]+u[1]*v[0])-R[0][1])%f
    t0=(U*u[0]**2+V0*v[0]**2+W*u[0]*v[0]-R[0][0])%f
    z=inverse(t2,f)
    t1=t1*z%f
    t0=t0*z%f
    return t0,t1,s0,s1,R,j

def sieve(D,L,f,axes):
    roots={}
    qd=Counter()
    def collect(x,n=1):
        roots[key(x)]=roots.get(key(x),0)+n
    for g,E in enumerate(axes):
        for c in L:
            t0,t1,s0,s1,R,j=placement(D,L,f,E,c)
            old=[(v,Poly([])) for v in L+[Poly([])]]
            M=[R[i] for i,k in E]
            diffs=[((a-x)%f,(b-y)%f) for (a,b),(x,y) in chain(product(M,old),combinations(M,2))]
            if any(not a and not b for a,b in diffs):
                continue
            excluded={}
            for a,b in diffs:
                if not b:continue
                t=(-a*inverse(b,f))%f
                if not (t*t+t*t1+t0)%f:excluded[key(t)]=t
            if len(excluded)>1:continue
            if excluded:
                r=(-t1-next(iter(excluded.values())))%f
                if key(r) not in excluded:collect((s0+s1*r)%f)
                continue
            a=(t1*s1-2*s0)%f
            b=(s0*s0-t1*s0*s1+t0*s1*s1)%f
            qd[key(a),key(b)]+=1
    pairs=[(Poly(list(a)),Poly(list(b)),m) for (a,b),m in qd.items()]
    tasks=set(roots)
    for a,b,m in pairs:
        t=-(a/2)
        if not (t*t+t*a+b)%f:tasks.add(key(t))
    for (a,b,m),(u,v,n) in combinations(pairs,2):
        if a==u:continue
        t=((v-b)*inverse(a-u,f))%f
        if not (t*t+t*a+b)%f:tasks.add(key(t))
    def rcount(t):
        r=Poly(list(t))
        return roots.get(t,0)+sum(m*(1+int(not (2*r+a)%f)) for a,b,m in pairs if not (r*r+r*a+b)%f)
    b=max([0]+[rcount(t) for t in tasks]+list(qd.values()))
    return b
