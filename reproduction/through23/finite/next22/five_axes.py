"""A common four-label palette on residual axes with exactly one mirrored pair."""
from six_families import *
from axes import minors
from line_extension import no_middle

def quadruples(D,L,G,bad):
    assert len(G)==1
    z=A.Poly([])
    V=range(7)
    e=G[0]
    left=[i for i in V if i not in e]
    U,W=D[0][1],D[0][2]
    Z=U+W-D[1][2]
    P=[D[0][j]+U-D[1][j] for j in V]
    Q=[D[0][j]+W-D[2][j] for j in V]
    a,b,c=normal(D,e)
    if a:delta=a;m,u=c,-b;n,v=z,a
    else:
        assert b
        delta=b;m,u=z,b;n,v=c,z
    A0=U*u*u+W*v*v+Z*u*v
    B0=2*U*m*u+2*W*n*v+Z*(m*v+n*u)
    C0=U*m*m+W*n*n+Z*m*n
    for h,k in combinations(left,2):
        for i,j in product(range(5),repeat=2):
            if any(minors(normal(D,e),normal(D,(h,k),L[i]-L[j]))):continue
            assert i!=j and A0
            bad.extend([delta,A0])
            old=L[i]
            B=B0-delta*(P[h]*u+Q[h]*v)
            C=C0+delta**2*(D[0][h]-old)-delta*(P[h]*m+Q[h]*n)
            def wire(t):
                return (delta*(old+D[0][t]-D[0][h])-m*(P[t]-P[h])-n*(Q[t]-Q[h]),
                        -u*(P[t]-P[h])-v*(Q[t]-Q[h]))
            assert wire(k)==(delta*L[j],z)
            reps=[e[0]]+[t for t in left if t not in (h,k)]
            linear=[wire(t) for t in reps]
            if any(not y and x in [v*delta for v in L] for x,y in linear):continue
            if len(set((polykey(x),polykey(y)) for x,y in linear))<4:continue
            X,Y=map(list,zip(*linear))
            den=delta
            eq=[]
            for p in range(4):
                s=sum(X);w=sum(Y)
                eq.append((A0*den*den,(B*w-2*A0*s)*den,A0*s*s-B*s*w+C*w*w,w))
                X,Y=([A0*S*x-C*T*y for S,T,(x,y) in zip(X,Y,linear)],
                     [A0*(S*y+T*x)-B*T*y for S,T,(x,y) in zip(X,Y,linear)])
                den*=A0*delta
            yield (h,k,i,j),eq,(A0,B,C,delta,linear)

def sharpen(D,L,groups,a,exceptions):
    active=[];other=0;before=0
    for G in groups:
        i,j=G[0]
        cap=2-sum(D[i][t]==D[j][t] for t in range(7))
        if cap<=0:continue
        if len(G)>=2:
            other+=cap
            continue
        placements=list(quadruples(D,L,G,exceptions))
        e=G[0];left=[h for h in range(7) if h not in e]
        if any(not any(minors(normal(D,e),normal(D,p,x-y))) for p in combinations(left,2) for x,y in product(L,repeat=2)):
            before+=cap
        if placements:active.append((G,cap,placements))
    assert other+before==a
    pairs=set()
    for i,(G,c,S) in enumerate(active):
        for j,(T,d,U) in enumerate(active):
            if i>j or (i==j and c==1):continue
            for p,E,_ in S:
                for q,F,_ in U:
                    if i==j and p>q:continue
                    z=None
                    for (a0,b,x,m),(r,s,y,n) in zip(E,F):
                        w=m if i==j and p==q else (a0*y-x*r)**2-(a0*s-b*r)*(b*y-x*s)
                        if w:z=w if z is None else z.gcd(w)
                        if z is not None and z.degree()==0:break
                    if z is None:pairs.add((i,j))
                    elif z.degree()>0:exceptions.append(z)
    slots=[i for i,(_,c,_) in enumerate(active) for _ in range(c)]
    bound=0
    for h in range(1,len(slots)+1):
        if not any(all(p in pairs for p in combinations(S,2)) for S in combinations(slots,h)):break
        bound=h
    return other+bound,other,active,pairs

def classify_generic(D,L,G,extra):
    result=[]
    for H,R,desc in G:
        B=[v*H for v in L]
        X=unique(B+R)
        codes=[X.index(r) for r in R]
        old=[[0 if i==j else L.index(D[i][j]) for j in range(7)] for i in range(7)]
        if not no_middle(old,codes,5):
            # Any valid specialization must remove some generic equality
            # class to avoid creating a seven-point six-label subset.
            extra.extend(x-y for x,y in combinations(X,2))
        else:result.append((H,R,desc))
    return result

def probe(i,p,L):
    D,bad=prep(p,L)
    a,exc,h,G=generic_axes(D,L,4,True)
    bound,other,active,pairs=sharpen(D,L,G,a,exc)
    print("axes",i,"before",a,"after",bound,"other",other,"types",[len(w) for G,c,w in active],
          "pairs",sorted(pairs),"exceptional",len(trim_all(exc,p,L)),flush=True)
    generic={}
    for desc,E,H,B,R in describe(D,L,G,4,True):
        if E or len(unique(B+R))>9:continue
        if any(not area(R[a],R[c],H*D[a][c]) for a,c in combinations(range(7),2)):continue
        generic.setdefault(compact(R,H),(H,R,desc))
    extra=[]
    F=classify_generic(D,L,list(generic.values()),extra)
    S,E=branches(p,L,F,16-bound,9)
    print("generic",i,len(generic),len(F),len(S),Counter((len(Q),len(B)) for _,Q,B in S),len(E),flush=True)

if __name__=="__main__":
    for i,p,L in families(5):probe(i,p,L)
