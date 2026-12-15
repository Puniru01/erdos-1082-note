"""Seven-point curves with five distances under exclusion of all exact-six 7-sets."""
from small14 import A,ROOT,gzip,json,Counter,calc,check_axes,combinations,product,time,sys
from curves14 import branches, area, monic, polykey, rational, gram_check
from curves import compact, split, prep, descriptions, roots, partitions
from real import euclidean
from itertools import chain
from functools import lru_cache

def pairings(V):
    if not V:yield ();return
    a,*R=V
    for b in R:
        for T in pairings([x for x in R if x!=b]):
            yield ((a,b),)+T

def axis_bound(D):
    bounds=0
    for v in range(7):
        for P in pairings([x for x in range(7) if x!=v]):
            if all(D[i][a]==D[j][b] and D[i][b]==D[j][a] for (i,j),(a,b) in combinations(P,2)):
                bounds+=2-int(any(D[i][v]==D[j][v] for i,j in P))
    return bounds

def shifted_axis_bound(D,L,exceptional):
    """Two mirrored new pairs plus two old hits of different colors.
    The difference equation can coincide with the new-pair axis.
    """
    V=range(7)
    def line(i,j,t=0):
        return (D[0][j]-D[0][i]-D[1][j]+D[1][i],
                D[0][j]-D[0][i]-D[2][j]+D[2][i],D[0][j]-D[0][i]+t)
    def minors(a,b):
        return [a[i]*b[j]-a[j]*b[i] for i,j in combinations(range(3),2)]
    cap=0
    for e,g in combinations(combinations(V,2),2):
        i,j=e;a,b=g
        if len({i,j,a,b})<4:continue
        if not (D[i][a]==D[j][b] and D[i][b]==D[j][a]):continue
        E=line(i,j)
        first=minors(E,line(a,b))
        active=False
        for k,l in combinations([v for v in V if v not in (i,j,a,b)],2):
            for x,y in product(L,repeat=2):
                if x==y:continue
                terms=[t for t in first+minors(E,line(k,l,x-y)) if t]
                if not terms:
                    active=True
                    continue
                f=terms[0]
                for t in terms[1:]:f=f.gcd(t)
                if f.degree()>0:exceptional.append(f)
        if active:
            cap+=2-sum(D[i][k]==D[j][k] for k in V)
    return cap

def specs(D,L):
    V=range(7)
    # All triples, independently of the budget used by descriptions().
    yield from descriptions(D,L,7,True)
    U,W=D[0][1],D[0][2]
    Z=U+W-D[1][2]
    P=[D[0][k]+U-D[1][k] for k in V]
    Q=[D[0][k]+W-D[2][k] for k in V]
    def solve(e,h,diff=0):
        i,j=e;a,b=h
        A,B,C=P[j]-P[i],Q[j]-Q[i],D[0][j]-D[0][i]
        x,y,z=P[b]-P[a],Q[b]-Q[a],D[0][b]-D[0][a]+diff
        det=A*y-B*x
        if not det:return None
        m,n=C*y-B*z,A*z-C*x
        H=det*det
        r=U*m*m+W*n*n+Z*m*n
        R=[r+H*D[0][k]-det*(m*P[k]+n*Q[k]) for k in V]
        if not all(R):return None
        assert R[i]==R[j] and R[a]-R[b]==diff*H
        return H,[w*H for w in L],R
    for e,g in combinations(combinations(V,2),2):
        i,j=e;a,b=g
        if len({i,j,a,b})<4:continue # A triple is already represented by its circumcentre.
        spec=solve(e,g)
        if spec:yield ("two",e,g),A.Poly([]),*spec
        if not (D[i][a]==D[j][b] and D[i][b]==D[j][a]):continue
        for h in combinations([v for v in V if v not in (i,j,a,b)],2):
            for s,t in product(range(5),repeat=2):
                spec=solve(e,h,L[s]-L[t])
                if not spec:continue
                H,old,R=spec
                E=R[h[0]]-old[s]
                J=R[a]-R[b]
                E=E.gcd(J) if E and J else E+J
                if E and E.degree()==0:continue
                yield ("one",e,g,h,s,t),E,H,old,R

def single(p,L):
    V=range(7)
    D,bad=prep(p,L)
    old_rem=[{c for e,c in zip(combinations(V,2),p) if h not in e} for h in V]
    def eligible(codes):
        return all(len(S|{c for j,c in enumerate(codes) if j!=h})!=6 for h,S in enumerate(old_rem))
    records=[]
    generic={}
    exceptions=[]
    @lru_cache(8192)
    def clean(k):
        f=A.Poly(list(k))
        f=f//f.gcd(f.derivative())
        return f//f.gcd(bad)
    for desc,E,H,old,R in specs(D,L):
        for u in roots(E,R,old,3):
            if u is None:
                vals=old[:]
                for x in R:
                    if x not in vals:vals.append(x)
                if not all(area(R[a],R[c],H*D[a][c]) for a,c in combinations(V,2)):continue
                if eligible([vals.index(x) for x in R]):
                    generic.setdefault(compact(R,H),(H,R,desc))
                    if H.degree()>0:exceptions.append(H)
                else:
                    for r,s in combinations(vals,2):
                        f=r-s
                        if f.degree()>0:exceptions.append(f)
                continue
            f=clean(polykey(monic(u)))
            f=f//f.gcd(H)
            if f.degree()<1:continue
            for v,codes in split(f,R,old,8):
                if not eligible(codes):continue
                for a,c in combinations(V,2):
                    v=v//v.gcd(area(R[a],R[c],H*D[a][c]))
                    if v.degree()<=0:break
                if v.degree()>0:records.append((v,desc))
    G=list(generic.values())
    bins=partitions(records)
    cap=axis_bound(D)+shifted_axis_bound(D,L,exceptions)
    need=7-cap
    assert need>=1
    selected=[A.Poly(list(f)) for f,S in bins.items() if len(S)+len(G)>=need]
    success,others=branches(p,L,G,target=7+need,limit=8)
    print("axis bound",cap,"generic",len(G),"bins",len(bins),"selected",len(selected),
          "special",len(exceptions),"extra",len(others),"generic successes",len(success),flush=True)
    assert not success
    seen=set()
    for f in selected+exceptions+others:
        f=clean(polykey(monic(f)))
        if f.degree()<1:continue
        c,terms=f.factor()
        g=A.Poly([c])
        for h,e in terms:g*=h**e
        assert g==f
        for h,e in terms:
            h=monic(h)
            if polykey(h) in seen:continue
            seen.add(polykey(h))
            seed=[x%h for x in L]
            if A.is_valid(p,h,seed) and euclidean(h,A.table(p,seed)):yield h,seed

def main():
    if not __debug__:raise SystemExit("Run without -O")
    P=A.pats()
    cert=json.loads(gzip.decompress((ROOT/"cases.json.gz").read_bytes()))
    five=sorted(int(i) for i in cert["curves"] if max(P[int(i)])==4)
    assert five==[1,104,583,693,750,1672,3702,3746]
    if len(sys.argv)>1:five=list(map(int,sys.argv[1:]))
    for i in five:
        p=P[i]
        N=A.cleanbasis(A.reduce_space(p,A.minor_space(p)))
        L,I=rational(i,p,N)
        assert I is not None and not A.is_valid(p,A.Poly([0,1]),I)
        gram_check(p,L)
        print(i,flush=True)
        t=time.monotonic();Z=Counter()
        for f,B in single(p,L):
            hist,e,a=calc(p,f,B,5)
            if e+a>=7:
                M=check_axes(A.table(p,B),B,f)
                assert not M or max(M)<=6
            Z[e,a]+=1
        print(i,sum(Z.values()),dict(Z),round(time.monotonic()-t,1),"seconds",flush=True)
        assert sum(Z.values())=={1:88,104:98,583:103,693:257,750:58,1672:59,3702:61,3746:148}[i]
if __name__=="__main__":main()
