"""Generic coincident-bisector capacities and all exceptional parameters."""
from fixed import A,sys,ROOT,json,gzip,time,Counter,combinations,product
from curves import monic,polykey,gram_check,rational
from cyclo import cyclo,primitive

def families(q):
    P=A.pats()
    table=json.loads(gzip.decompress((ROOT/'proof18'/'cases.json.gz').read_bytes()))
    for i in sorted(int(n) for n in table['curves'] if max(P[int(n)])+1==q):
        p=P[i]
        if i in (417,715):L=cyclo(i)
        else:
            N=A.cleanbasis(A.reduce_space(p,A.minor_space(p)))
            L,I=rational(i,p,N)
            if I is not None:assert not A.is_valid(p,A.Poly([0,1]),I)
        gram_check(p,L)
        yield i,p,L

def normal(D,e,diff=0):
    i,j=e
    return D[0][j]-D[0][i]-D[1][j]+D[1][i],D[0][j]-D[0][i]-D[2][j]+D[2][i],D[0][j]-D[0][i]+diff

def minors(u,v):
    return [u[i]*v[j]-u[j]*v[i] for i,j in combinations(range(3),2)]

def common(conditions,exceptions):
    M=[f for f in conditions if f]
    if not M:return True
    g=M[0]
    for f in M[1:]:
        if g.degree()==0:return False
        g=g.gcd(f)
    if g.degree()>0:
        w=monic(g)
        exceptions[polykey(w)]=w
    return False

def generic_axes(D,L,b,sharp):
    V=range(7)
    E=list(combinations(V,2))
    lines={e:normal(D,e) for e in E}
    exceptions={}
    groups=[]
    for e in E:
        for G in groups:
            if not any(minors(lines[e],lines[G[0]])):
                G.append(e);break
        else:groups.append([e])
    # Every change of the equivalence relation between distinct lines is exceptional.
    for (e,*_),(g,*_) in combinations(groups,2):
        assert not common(minors(lines[e],lines[g]),exceptions)
    capacity=0;hist=Counter()
    for G in groups:
        if len(G)<5-b:continue
        i,j=G[0]
        cap=2-sum(D[i][v]==D[j][v] for v in V)
        if cap<=0:continue
        if sharp and len(G)==5-b:
            # Exactly two old spokes at unmatched anchors. If their difference
            # fixes a point on the line, that is a fixed descriptor already.
            available=False
            left=[h for h in V if all(h not in e for e in G)]
            for e in combinations(left,2):
                for a,c in product(L,repeat=2):
                    if common(minors(lines[G[0]],normal(D,e,a-c)),exceptions):available=True
            if not available:continue
        capacity+=cap
        hist[len(G),cap]+=1
    return capacity,list(exceptions.values()),hist,groups

if __name__=="__main__":
    for q in (5,6):
        for i,p,L in families(q):
            D=A.table(p,L)
            a,x,h,G=generic_axes(D,L,3,False)
            b,y,k,_=generic_axes(D,L,3,True)
            print(i,q,a,b,len(x),len(y),dict(h),dict(k),flush=True)
