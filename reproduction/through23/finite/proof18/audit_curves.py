"""Alternative verification of the 45 families.

Use the orthogonal descriptor equations, with every circumcentre and an
initial segment for the other triples. Do not choose a canonical triple.
A feasible exceptional parameter for even ONE candidate is retained.
The number of distinct new spokes is bounded by polynomial products,
instead of partitioning roots by the exact spoke equalities.
"""
from itertools import combinations, chain, product
from math import prod
from collections import Counter
from time import monotonic
import json
from algebra import (Poly, table, pats, reduce_space, minor_space, cleanbasis,
                     is_valid, serialize)
from audit_coordinates import descriptors, orth, audit
from curves import monic, polykey, rational
from cyclo import cyclo, primitive

FLEX=[1,74,104,135,149,417,502,527,551,567,570,583,693,715,738,750,757,867,917,
      930,981,982,1242,1280,1308,1460,1565,1641,1672,1910,2141,2210,2258,2675,
      2928,3052,3119,3133,3702,3746,3753,4049,4408,4516,4608]

def discriminant(a,b,c):
    return 2*(a*b+b*c+a*c)-a*a-b*b-c*c

def exceptional(p,L):
    D=table(p,L)
    b=7-len(L)
    V=range(7)
    bad=[*L,*[x-y for x,y in combinations(L,2)]]
    bad.extend(discriminant(D[i][j],D[i][k],D[j][k]) for i,j,k in combinations(V,3))
    assert all(bad)
    extra={}
    generic={}
    def add(g):
        if g and g.degree()>0:extra[polykey(monic(g))]=monic(g)
    def distinct(z,old):
        out=[]
        for x in z:
            if x not in old and x not in out:out.append(x)
        return out
    def trim(g):
        if not g:return g
        g=g//g.gcd(g.derivative())
        for w in bad:
            g=g//g.gcd(w)
            if g.degree()<=0:break
        return monic(g)
    def exceptional_one(E,K,R):
        if not all(R):return
        old=[x*K for x in L]
        g=trim(E)
        if g and g.degree()==0:return
        new=distinct(R,old)
        for Y in combinations(new,b+1):
            diffs=[a-c for a,c in chain(product(Y,old),combinations(Y,2))]
            if not g:
                g=trim(prod(diffs))
            else:
                # Keep a root if any equality from this tuple holds.
                h=g
                for v in diffs:
                    h=h//h.gcd(v)
                    if h.degree()==0:break
                g=g//h
            if g.degree()==0:return
        for i,j in combinations(V,2):
            h=discriminant(R[i],R[j],D[i][j]*K)
            if not h:return
            if g:
                g=g//g.gcd(h)
                if g.degree()==0:return
        if g:
            add(g)
            return
        # Generic. A single common denominator and a normalized whole vector.
        h=K
        for r in R:h=h.gcd(r)
        c=(K//h).leading_coefficient()
        T=[(r//h)/c for r in R]
        Z=(K//h)/c
        generic[tuple(polykey(v) for v in [Z]+T)]=(Z,T)
    for E,K,R in descriptors(D,L,7):
        exceptional_one(E,K,R)
    U,H,xy=orth(D)
    G=list(generic.values())
    if len(G)<5:return G,list(extra.values())
    # Clear denominators, retain every conflicting equality in each five-set.
    M=prod(x for x,_ in G)
    P=[[r*(M//k) for r in R] for k,R in G]
    W=U+D[0][2]-D[1][2]
    def coords(t):
        A=U*M+t[0]-t[1]
        B=2*U*(D[0][2]*M+t[0]-t[2])-A*W
        return A,B
    positions=[coords(t) for t in P]
    def diff(i,j):
        a,c=positions[i];x,y=positions[j]
        return H*(a-x)**2+(c-y)**2
    prefix=4*U*H*M
    old=[x*prefix*M for x in L]
    fixed=[[x*prefix for x in d] for d in P]
    mutual={(i,j):diff(i,j) for i,j in combinations(range(len(P)),2)}
    for I in combinations(range(len(P)),5):
        values=[x for i in I for x in fixed[i]]+[mutual[e] for e in combinations(I,2)]
        if not all(values):continue
        R=distinct(values,old)
        if len(R)<=b:
            Q=[[x*prefix*M for x in t]+[fixed[i][j] for i in I] for j,t in enumerate(D)]
            Q.extend([*fixed[i],*[mutual[tuple(sorted((i,j)))] if j!=i else L[0]*0 for j in I]] for i in I)
            assert any(not discriminant(Q[i][j],Q[i][k],Q[j][k]) for i,j,k in combinations(range(12),3))
            continue
        for x,y in chain(product(R[:b+1],old),combinations(R[:b+1],2)):
            add(x-y)
    return G,list(extra.values())

def check_curve(i,p):
    if i in (417,715):L=cyclo(i)
    else:
        N=cleanbasis(reduce_space(p,minor_space(p)))
        L,I=rational(i,p,N)
        if I:assert not is_valid(p,Poly([0,1]),I)
    G,exc=exceptional(p,L)
    seen=set()
    hist=Counter()
    for g in exc:
        if i in (417,715):fields=primitive(g,L)
        else:
            fields=[(f,[x%f for x in L]) for f,_ in g.factor()[1]]
        for f,X in fields:
            h=(polykey(f),tuple(polykey(x) for x in X))
            if h in seen or not is_valid(p,f,X):continue
            seen.add(h)
            a,b,c=audit(p,f,X)
            assert c<=4
            hist['sets']+=b
            hist['maxextra']=max(hist['maxextra'],c)
    return (len(G),len(exc),len(seen),hist['sets'],hist['maxextra'])

def main():
    if not __debug__:raise SystemExit('Run without -O')
    P=pats()
    t=monotonic()
    totals=[]
    for i in FLEX:
        summary=check_curve(i,P[i])
        totals.append(summary)
        print(i,*summary,"%.1fs"%(monotonic()-t),flush=True)
    print("components",sum(t[2] for t in totals),"12-sets",sum(t[3] for t in totals),
          "max extra",max(t[4] for t in totals),flush=True)
if __name__=="__main__":main()
