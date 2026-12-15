"""Generic seven-point six-distance seeds in a 16-point nine-distance set.

Use 'python -B six_families.py [indices]' with python-flint installed. Every
specialization is computed over an exact number field. All retained exceptional
seeds are solved from scratch by fixed.solve after the necessary clique test.
"""
from moments import *
from curves import gcd_many
from extension import good_point, unique, all_distances, cliques, inverse, universe
from fixed import euclidean,no_middle
from math import prod

def canonical(codes,groups,q,b):
    old=tuple(j for j,c in enumerate(codes) if c<q)
    if len(old)>=3:
        a=old[:3]
        return ("tri",*a,tuple(codes[j] for j in a))
    for a in combinations(range(7),3):
        if len({codes[j] for j in a})==1:return ("tri",*a,None)
    match=[j for j,G in enumerate(groups) if codes[G[0][0]]==codes[G[0][1]]]
    assert match
    if len(match)>=2:return ("inter",*match[:2])
    j=match[0]
    if len(groups[j])==5-b:
        assert len(old)==2
        return ("line",j,old,*(codes[h] for h in old))
    assert len(groups[j])>5-b
    return None

def collect(p,L,D,bad,groups,limit):
    q=len(L);b=limit-q
    V=range(7)
    generic={}
    special=[]
    lookup={}
    @lru_cache(8192)
    def clean(k):
        f=type(L[0])(list(k))
        f=f//f.gcd(f.derivative())
        return f//f.gcd(bad)
    for desc,E,H,B,R in describe(D,L,groups,b,True):
        for u in roots(E,R,B,b):
            if u is None:
                if all(area(R[a],R[c],H*D[a][c]) for a,c in combinations(V,2)):
                    # All denominators that occur in this dictionary are
                    # handled by the unconditional exceptional-seed routine.
                    generic.setdefault(compact(R,H),(H,R,desc))
                continue
            f=clean(polykey(monic(u)))
            if f.degree()<1:continue
            f=f//f.gcd(H)
            if f.degree()<1:continue
            for v,codes in split(f,R,B,limit):
                if canonical(codes,groups,q,b)!=desc:continue
                for a,c in combinations(V,2):
                    v=v//v.gcd(area(R[a],R[c],H*D[a][c]))
                    if v.degree()<=0:break
                if v.degree()>0:
                    special.append((v,desc))
                    lookup[desc]=(H,R)
    return list(generic.values()),special,lookup

def full_palette(Q,L,target,exceptions):
    """Any valid specialization must get at least target-len(Q) further
    points with all spokes in the already full palette. Outside collisions,
    enumerate the first three spokes. Retain every non-generic possibility."""
    h=gcd_many(L)
    if h.degree()>0:
        exceptions.append(h)
        L=[x//h for x in L]
        Q=[[x//h for x in row] for row in Q]
    exceptions.extend(L+[x-y for x,y in combinations(L,2)])
    generic={}
    for (a,b,c,s),E,H,B,R in descriptions(Q,L,len(L),False):
        if s is None:continue
        assert (a,b,c)==(0,1,2)
        if not E and all(r in B for r in R):
            if all(area(R[a],R[b],H*Q[a][b]) for a,b in combinations(range(len(Q)),2)):
                generic.setdefault(compact(R,H),R)
            continue
        v=E
        for r in R:
            if r in B:continue
            w=prod(r-x for x in B)
            assert w
            v=w if not v else v.gcd(w)
            if v.degree()==0:break
        assert v
        if v.degree()>0:exceptions.append(v)
    assert len(generic)+len(Q)<target
    return len(generic)

def factors(g):
    c,fac=g.factor()
    assert prod((f**e for f,e in fac),start=A.Poly([c]))==g
    return [f for f,e in fac]

def eligible(i,p,L,need,limit,G,records,lookup,extra,exc,hist,direct=False):
    # Partition first, so every point that may matter at the same parameter
    # value is included simultaneously, even on a root already seen.
    exception=0
    conflict=1
    extra=trim_all(extra,p,L)
    exc=trim_all(exc,p,L)
    hist["exception-polys"]=len(exc);hist["clash-polys"]=len(extra)
    allrows=records+[(u,exception) for u in exc]+[(u,conflict) for u in extra]
    bins={}
    if i in (417,715):
        for k,S in partitions(allrows).items():bins[k]=(type(L[0])(list(k)),S)
    else:
        @lru_cache(8192)
        def factored(k):return factors(A.Poly(list(k)))
        for g,d in allrows:
            for f in factored(polykey(monic(g))):
                bins.setdefault(polykey(f),(f,set()))[1].add(d)
    hist["bins"]=len(bins)
    for g,S in bins.values():
        forced=exception in S
        finite=[lookup[d] for d in S if isinstance(d,tuple)]
        if not forced and len(finite)+len(G)<need:continue
        points=[] if forced else [(H,R) for H,R,d in G]+finite
        P=L+[x for H,R in points for x in [H]+R]
        if i in (417,715):possibilities=primitive(g,P)
        else:possibilities=[(g,[x%g for x in P])]
        for f,B in possibilities:
            X=B[:len(L)]
            if not A.is_valid(p,f,X):continue
            D=A.table(p,X)
            if not euclidean(f,D):continue
            hist["real"]+=1
            if forced:hist["unconditional"]+=1
            else:
                C=[]
                for j in range(len(L),len(B),8):
                    J=inverse(B[j],f)
                    d=[x*J%f for x in B[j+1:j+8]]
                    if good_point(d,D,f) and len(unique(X+d))<=limit and d not in C:
                        if len(X)==5 and not no_middle(D,d,5):continue
                        C.append(d)
                if len(C)<need:continue
                hist["size"]+=1
                Q=all_distances(D,C,f)
                target=16 if limit==9 else 14
                for P,Y in cliques(Q,7,need+7,f,limit):
                    hist["clique"]+=1
                    if len(X)==5 and any(len(unique(P[a][b] for a,b in combinations(T,2)))==6
                                         for T in combinations(range(len(P)),7)):continue
                    if direct and limit==9 and len(P)>=2*(10-len(Y))+3:
                        V=universe(P,Y,f,10,False)
                        if len(P)+len(V)>=22:
                            M=all_distances(P,V,f)
                            assert next(cliques(M,len(P),22,f,10),None) is None
                        hist["direct"]+=1
                        continue
                    if len(P)==target:break
                    if len(P)<2*(limit-len(Y))+3:break
                    V=universe(P,Y,f,limit,False)
                    if len(P)+len(V)<target:continue
                    M=all_distances(P,V,f)
                    if next(cliques(M,len(P),target,f,limit),None) is not None:break
                else:continue
                hist["clique-possible"]+=1
            yield f,X

def inspect(i,p,L,target=16,limit=9,direct=False):
    q=len(L);b=limit-q
    assert b==3
    D,bad=prep(p,L)
    a,exc,h,groups=generic_axes(D,L,b,True)
    if i==4608:
        assert a==8 and all(s==3 for s,c in h)
        a,ex=axis_moments(D,L,groups,a)
        exc.extend(ex)
        assert a==4
    need=target-7-a
    assert need>0
    now=time.monotonic()
    G,records,lookup=collect(p,L,D,bad,groups,limit)
    exc.extend(H for H,R,d in G)
    S,extra=branches(p,L,G,7+need,limit)
    print("pattern",i,"generic",len(G),"fixed needed",need,
          "records",len(records),"survive",len(S),"seconds",round(time.monotonic()-now,1),flush=True)
    if S:
        assert i==551 and len(S)==5
        for _,Q,B in S:
            assert len(B)==limit
            n=full_palette(Q,B,target,extra)
            print("full-palette",len(Q),"generic adds",n,flush=True)
    hist=Counter()
    H=Counter()
    for f,X in eligible(i,p,L,need,limit,G,records,lookup,extra,exc,hist,direct):
        if hist["full"]%20==0:print("checking",i,dict(hist),"degree",f.degree(),round(time.monotonic()-now,1),flush=True)
        h=solve(p,f,X) if target==16 else solve(p,f,X,14,8,20,9)
        H.update(h)
        hist["full"]+=1
    print("done",i,dict(hist),report(H),"seconds",round(time.monotonic()-now,1),flush=True)
    return hist,H

def main():
    if not __debug__:raise SystemExit("Run without -O")
    start=time.monotonic()
    selected=list(map(int,sys.argv[1:]))
    U=Counter();W=Counter();n=0
    for i,p,L in families(6):
        if selected and i not in selected:continue
        u,w=inspect(i,p,L,direct=(i==4408));n+=1
        U.update(u);W.update(w)
    assert n==len(selected or range(37))
    print("Finished",n,dict(U),dict(W),"seconds",round(time.monotonic()-start,1),flush=True)

if __name__=="__main__":main()
