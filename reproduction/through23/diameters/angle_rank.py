"""Exact angular constraints on the ten-vertex circular tables."""
from fractions import Fraction as Q
from itertools import combinations,product
from math import gcd, lcm
from collections import Counter
from dihedral import arrays, view

def affine(n,p):
    q=max(p)+1
    z=[[0]*n for i in range(n)]
    for (i,j),v in zip(combinations(range(n),2),p):
        z[i][j]=z[j][i]=v
    side=[z[i][(i+1)%n] for i in range(n)]
    m=n//2
    def eq(i,a,s=0):
        # Sum of a consecutive side angles is r or 1-r.
        w=[0]*(q+1)
        for j in range(i,i+a):w[side[j%n]]+=1
        if a<n:w[z[i][(i+a)%n]]+=2*s-1
        w[-1]=s if a<n else 1
        return list(map(Q,w))
    def insert(L,w):
        w=w[:]
        for j,r in L:
            u=w[j]
            if u:w=[x-u*y for x,y in zip(w,r)]
        j=next((i for i in range(q) if w[i]),None)
        if j is None:return None if w[-1] else L
        w=[x/w[j] for x in w]
        return [(a,[x-r[j]*y for x,y in zip(r,w)] if r[j] else r) for a,r in L]+[(j,w)]
    L=insert([],eq(0,n))
    for a in range(2,m):
        for i in range(n):
            L=insert(L,eq(i,a))
            if L is None:return
    for signs in product(range(2),repeat=m):
        M=L
        for i,s in enumerate(signs):
            M=insert(M,eq(i,m,s))
            if M is None:break
        if M is None:continue
        dic=dict(M)
        free=[i for i in range(q) if i not in dic]
        V=[([dic[i][-1]]+[-dic[i][j] for j in free]) if i in dic else
           [Q(0)]+[Q(i==j) for j in free] for i in range(q)]
        if not free:
            r=[v[0] for v in V]
            if not all(x<y for x,y in zip([0]+r,r)) or r[-1]>Q(1,2):continue
        elif len(free)==1:
            lo=Q(0);hi=Q(1,2)
            for (a,b),(u,v) in zip([[Q(0),Q(0)]]+V,V+[[Q(1,2),Q(0)]]):
                if b<v:lo=max(lo,(a-u)/(v-b))
                if b>v:hi=min(hi,(u-a)/(b-v))
            if lo>hi:continue
            t=(lo+hi)/2
            r=[u+v*t for u,v in V]
            if not all(x<y for x,y in zip([0]+r,r)) or r[-1]>Q(1,2):continue
            if lo==hi:V=[[a] for a in r]
        yield tuple(tuple(V[i]) for i in side)

def reduced(n=10,s=5):
    T=Counter()
    for i,(p,c) in enumerate(arrays(n,s).items()):
        if not c:continue
        settings=set(affine(n,p))
        q=len(set(p))
        if not settings:T[q,'empty']+=1
        for A in sorted(settings):
            scale=lcm(*(x.denominator for v in A for x in v))
            typ=(q,len(A[0])-1,scale)
            T[typ]+=1
            yield typ,A,i

if __name__=='__main__':
    C=Counter()
    for typ,A,i in reduced():
        C[typ]+=1
        if typ[1]>0:
            print(i,typ,['/'.join(str(int(x*typ[2])) for x in v) for v in A])
    print(C)
