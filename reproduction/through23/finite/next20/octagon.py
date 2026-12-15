"""Resolve the small seven-point seeds in the absence of five- or six-colour seeds."""
from small14 import A,groups,universe,combinations,all_distances,Counter
from line_extension import quadratic, line_groups, inverse, unique, key
from classify12 import circle

def regular(i,n,f,D):
    C,r=circle(D,f,0,1,2)
    assert len(C)==n==len(D)
    s=inverse(r,f)
    for h in range(1,n):
        u=2-D[0][h]*s%f
        x,y=A.Poly([2]),u
        for _ in range(1,n):x,y=y,(u*y-x)%f
        assert y==2
    print("pattern",i,"full regular",n,"radius squared",r)

def check_polygon_seeds():
    seen=[]
    for (i,j),p,f,L in groups():
        if i not in (363,758,761,880):continue
        D=A.table(p,L)
        W=universe(D,L,f,len(L))
        M=all_distances(D,W,f)
        n={363:8,758:7,761:9,880:9}[i]
        regular(i,n,f,M)
        assert all(len(unique(M[x][y] for x,y in combinations(V,2)))==len(L)
                   for V in combinations(range(n),7))
        seen.append(i)
    assert sorted(seen)==[363,758,761,880]

def midpoint_octagons():
    # h=2cos(pi/8), c=2cos(3*pi/8), s=2cos(pi/4)
    H=A.Poly([2,0,-4,0,1])
    assert H.factor()[1]==[(H,1)]
    h=A.Poly([0,1])
    c=h**3-3*h
    s=h*h-2
    z=A.Poly([]);one=A.Poly([1])
    L=[2-s,2*one,2+s,4*one]
    R=[h,c,-h,-c]
    choices=[(z,-u/4) for u in L]+[(-u/3,-one/3) for u in R]
    seen=Counter()
    for a,b in choices:
        seq=[(z,one)]+[(x,z) for x in L+R]
        for f,Y in quadratic(H,a,b,seq):
            t=Y[0]
            v=t*t%f
            old=Y[1:5]
            news=[(1+v+t*x)%f for x in Y[5:]]
            if all(x*v%f in old+news for x in old):
                seen[str(v)]+=1
                assert v==1,(f,t,old,news)
    print("Midpoint octagon radius-squared possibilities",seen)

def progressions():
    # At least 7+6=13 points of the same regular 16-gon.
    P=[{(a+i*d)%16 for i in range(7)} for a in range(16) for d in range(1,16,2)]
    P=[v for v in P if len(v)==7]
    count=0
    for A in combinations(range(16),13):
        assert any(T.issubset(A) for T in P)
        count+=1
    print("13-subsets of a regular 16-gon containing a 7-term progression",count)

if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O")
    check_polygon_seeds()
    midpoint_octagons()
    progressions()
