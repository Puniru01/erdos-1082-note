"""Coincidence of the three new distances on residual axes of patterns 551 and 4608."""
from generic import *

def placements(D,L,G,exclude):
    assert len(G)==3
    V=range(7)
    rep=[i for i,j in G]+[i for i in V if all(i not in e for e in G)]
    assert len(rep)==4
    U,W=D[0][1],D[0][2]
    Z=U+W-D[1][2]
    P=[D[0][j]+U-D[1][j] for j in V]
    Q=[D[0][j]+W-D[2][j] for j in V]
    a,b,c=normal(D,G[0])
    zero=A.Poly([])
    if a:
        delta=a;m,u=c,-b;n,v=zero,a
    else:
        assert b
        delta=b;m,u=zero,b;n,v=c,zero
    A0=U*u*u+W*v*v+Z*u*v
    B0=2*U*m*u+2*W*n*v+Z*(m*v+n*u)
    C0=U*m*m+W*n*n+Z*m*n
    assert A0
    exclude.extend([delta,A0])
    for h in rep:
        B=B0-delta*(P[h]*u+Q[h]*v)
        for color,old in enumerate(L):
            C=C0+delta**2*(D[0][h]-old)-delta*(P[h]*m+Q[h]*n)
            # d_j=(x_j+y_j*r)/delta  modulo A0*r^2+B*r+C
            linear=[(delta*(old+D[0][j]-D[0][h])-m*(P[j]-P[h])-n*(Q[j]-Q[h]),
                     -u*(P[j]-P[h])-v*(Q[j]-Q[h])) for j in rep if j!=h]
            if any(not y and x in [t*delta for t in L] for x,y in linear):continue
            if len(set((polykey(x),polykey(y)) for x,y in linear))!=3:continue
            X,Y=list(zip(*linear))
            X=list(X);Y=list(Y)
            den=delta
            desc=[]
            for k in range(1,4):
                s=sum(X);w=sum(Y)
                # Image of (s+w*r)/den under the quadratic.
                desc.append((A0*den*den,(B*w-2*A0*s)*den,A0*s*s-B*s*w+C*w*w,w))
                # Multiply by x+y*r and reduce r^2.
                X,Y=([A0*S*x-C*T*y for S,T,(x,y) in zip(X,Y,linear)],
                     [A0*(S*y+T*x)-B*T*y for S,T,(x,y) in zip(X,Y,linear)])
                den*=A0*delta
            yield (h,color),desc

def axis_moments(D,L,groups,need):
    exclude=[]
    active=[]
    for G in groups:
        if len(G)!=3:continue
        i,j=G[0];cap=2-sum(D[i][k]==D[j][k] for k in range(7))
        if cap:active.append((G,cap,list(placements(D,L,G,exclude))))
    bad=list(exclude)
    compatible=set()
    hist=Counter()
    for i,(G,c,T) in enumerate(active):
        for j,(H,d,U) in enumerate(active):
            if i>j or (i==j and c<2):continue
            for p,eq1 in T:
                for q,eq2 in U:
                    if i==j and p>q:continue
                    z=None
                    for (a,b,x,m),(r,s,y,n) in zip(eq1,eq2):
                        w=(a*y-x*r)**2-(a*s-b*r)*(b*y-x*s) if i!=j or p!=q else m
                        if w:z=w if z is None else z.gcd(w)
                        if z is not None and z.degree()==0:break
                    if z is None:
                        compatible.add((i,j))
                        hist[i,j]+=1
                    elif z.degree()>0:bad.append(z)
    slots=[i for i,(_,c,_) in enumerate(active) for _ in range(c)]
    bound=0
    for k in range(1,len(slots)+1):
        if not any(all((i,j) in compatible for i,j in combinations(S,2)) for S in combinations(slots,k)):break
        bound=k
    print("moments",len(slots),"generic compatible",hist,"capacity",bound,"required",need,flush=True)
    return bound,bad

def trim_all(polys,p,L):
    _,bad=prep(p,L)
    ans={}
    for f in polys:
        if f.degree()<=0:continue
        f=f//f.gcd(f.derivative())
        g=f//f.gcd(bad)
        if g.degree()>0:ans[polykey(monic(g))]=monic(g)
    return list(ans.values())
if __name__=="__main__":
    for i,p,L in families(6):
        if i not in (551,4608):continue
        D=A.table(p,L)
        a,_,_,G=generic_axes(D,L,3,True)
        t=time.monotonic()
        b,E=axis_moments(D,L,G,4 if i==551 else 8)
        R=trim_all(E,p,L)
        print(i,"exceptional",len(E),len(R),round(time.monotonic()-t,2),flush=True)
