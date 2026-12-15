"""If U9 with every seven spanning all seven colours has no six-colour
six-subset, test all rigid five-colour six-subsets using a seventh point.
"""
from u9 import *
from extension import inverse,area,good_point
from line_extension import joinaxis,line_groups
from itertools import product
from collections import defaultdict

def incoming(D,L,F,H):
    """At least three old spokes, or a triple of equal spokes.
    This is the first part of finite/proof18/extension.py, with all triples used.
    """
    for i,j,k in combinations(range(6),3):
        U,V,T=D[i][j],D[i][k],D[j][k]
        W=U+V-T
        M=area(U,V,T)%F
        I=inverse(M,F)
        sols=[(U,V,(I*U*V*T)%F)]
        for a in L:
            for b in L:
                h=U+a-b
                u=V*h*h-M*a
                w=-W*h
                for c in L:
                    l=V+a-c
                    if not (u+(w+U*l)*l)%F:sols.append((h,l,a))
        for h,l,a in sols:
            u=((2*V*h-W*l)*I)%F
            v=((2*U*l-W*h)*I)%F
            yield [(a+D[i][r]-u*(U+D[i][r]-D[j][r])-v*(V+D[i][r]-D[k][r]))%F
                   for r in range(6)]

def inter(D,F,s,t):
    """The intersection of two different perpendicular bisectors, or None."""
    def line(i,j):
        return D[0][j]-D[0][i]+D[1][i]-D[1][j],D[0][j]-D[0][i]+D[2][i]-D[2][j],D[0][j]-D[0][i]
    a,b,c=line(*s)
    d,e,f=line(*t)
    h=(a*e-d*b)%F
    if not h:return None
    I=inverse(h,F)
    u=((c*e-b*f)*I)%F
    v=((a*f-d*c)*I)%F
    U,V=D[0][1],D[0][2]
    r=(U*u*u+V*v*v+(U+V-D[1][2])*u*v)%F
    return [(r+D[0][i]-u*(U+D[0][i]-D[1][i])-v*(V+D[0][i]-D[2][i]))%F for i in range(6)]

def low(D,d,q):
    for i in range(6):
        a=[j for j in range(6) if j!=i]
        C={key(D[j][k]) for j,k in combinations(a,2)}|{key(d[j]) for j in a}
        if q<len(C)<7:return False
    return True

def follow(D,L,f,d,H,q=5):
    if d is None or not all(d):return
    B=unique(L+d)
    if len(B)!=7 or not low(D,d,q) or not good_point(d,D,f):return
    H['seven']+=1
    T=all_distances(D,[d],f)
    X=universe(T,B,f,7,False)
    if len(X)<2:return
    H['two_more']+=1
    M=all_distances(T,X,f)
    for Q,R in cliques(M,7,9,f,7):
        H['nine']+=1
        lift(Q,R,f,H)

def case(p,F,L,H):
    q=len(L)
    assert q==5 and six_valid(p,F,L)
    D=six_table(p,L)
    found=set()
    for d in incoming(D,L,F,H):
        k=tuple(map(key,d[:3]))
        if k in found:continue
        found.add(k)
        follow(D,L,F,d,H)
    # Remaining x has exactly two old spokes and two new-colour pairs.
    P=line_groups(D,F)
    for s,t in combinations(P,2):
        if not any(len(set([*u,*v]))==4 for u in s for v in t):continue
        d=inter(D,F,s[0],t[0])
        follow(D,L,F,d,H)
    for g in P:
        if len(g)<2:continue
        i,j=g[0]
        if sum(D[i][h]==D[j][h] for h in range(6))>=2:continue
        # The two old spokes may themselves be reflected by this axis.
        for h in range(6):
            if any(h==v for u,v in g):continue
            if len(g)==2 and any(h in e for e in g):continue
            for a in L:
                for f,M,E,d in joinaxis(D,L,F,i,j,A.Poly([]),h,a):
                    H['quadratic']+=1
                    follow(E,M,f,d,H)
def main():
    H=Counter()
    t=time.monotonic()
    for w,p,R in six():
        if not R or max(p)!=4:continue
        H['patterns']+=1
        for data in R:
            H['fields']+=1
            F,L=A.deserialize(data)
            case(p,F,L,H)
        if H['patterns']%100==0:print(H,round(time.monotonic()-t,2),flush=True)
    print('final',H,round(time.monotonic()-t,2),flush=True)
    assert H['patterns']==925
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    main()
