"""Small seven-point seeds. Classify determined placements and residual axes."""
from fixed import *
from extension import area
from small14 import groups
from axes import normal,families,generic_axes
from generic import simple_probe
from line_extension import quadratic

def probes():
    for (i,j),p,F,L in groups():
        q=len(L)
        D=A.table(p,L)
        axes=line_groups(D,F)
        a=Counter()
        for G in axes:
            x,y=G[0]
            c=2-sum(D[x][v]==D[y][v] for v in range(7))
            if c:a[len(G)]+=c
        C=[d for d in universe(D,L,F,q,False)]
        free=sum(a[h] for h in range(q-2,4))
        if q<5 or free+len(C)>=9:print("rigid",i,j,q,dict(a),"old",len(C),flush=True)
    for i,p,L in families(5):
        D=A.table(p,L)
        a,exc,h,G=generic_axes(D,L,4,True)
        print("generic",i,a,dict(h),len(exc),flush=True)
        simple_probe(i,p,L)

def core(Q,B,f,H):
    n=len(Q)
    k=10 if n>=2*(10-len(B))+3 else 9
    target=22 if k==10 else 16
    assert n>=2*(k-len(B))+3
    V=universe(Q,B,f,k,False)
    H["from",n,len(B),len(V)]+=1
    if len(V)+n<target:return
    M=all_distances(Q,V,f)
    if k==10:
        assert next(cliques(M,n,22,f,10),None) is None
        return
    # It suffices to add any one of the remaining vertices. With nine
    # anchors and at least seven colors, a direct test at ten is valid.
    for d in V:
        N=all_distances(Q,[d],f)
        Y=unique(B+d)
        assert len(N)>=2*(10-len(Y))+3
        core(N,Y,f,H)

def check_one(D,L,F,d,H):
    B=unique(L+d)
    if len(B)>9 or not good_point(d,D,F) or not no_middle(D,d,len(L)):return False
    if len(B)==len(L):return True
    assert len(B)>=7
    Q=all_distances(D,[d],F)
    core(Q,B,F,H)
    return False

def intersect(D,L,F,e,h,delta):
    a,b,c=normal(D,e)
    x,y,z=normal(D,h,delta)
    det=(a*y-b*x)%F
    if not det:
        if (a*z-c*x)%F or (b*z-c*y)%F:return False
        return None
    j=inverse(det,F)
    r=(c*y-b*z)*j%F
    s=(a*z-c*x)*j%F
    U,V=D[0][1],D[0][2]
    W=U+V-D[1][2]
    t=(U*r*r+V*s*s+W*r*s)%F
    d=[(t+D[0][k]-r*(U+D[0][k]-D[1][k])-s*(V+D[0][k]-D[2][k]))%F for k in range(7)]
    assert d[e[0]]==d[e[1]] and d[h[0]]-d[h[1]]==delta
    return d

def ordinary(D,L,F):
    # Budget 9. Enumerate any old triple, any circumcenter, and
    # intersections of independent bisectors of old pairs.
    q=len(L);C=[];z=A.Poly([])
    def add(d):
        if d is False or d is None:return
        if not all(d) or not good_point(d,D,F) or len(unique(L+d))>9:return
        if not no_middle(D,d,q):return
        if d not in C:C.append(d)
    for E,K,R in descriptors(D,L,q+2,F):
        v=inverse(K%F,F)
        add([x*v%F for x in R])
    M=line_groups(D,F)
    for G,T in combinations(M,2):add(intersect(D,L,F,G[0],T[0],z))
    axes=[];free=[]
    for G in M:
        i,j=G[0]
        cap=2-sum(D[i][h]==D[j][h] for h in range(7))
        if cap<1:continue
        if len(G)>=q-2:free.append((G,cap))
        left=[h for h in range(7) if all(h not in e for e in G)]
        if len(G)==q-4:
            # Exactly two unmatched old spokes and the minimum number
            # of repeated new pairs. Solve the difference if independent.
            degenerate=[]
            for h in combinations(left,2):
                for a,b in product(L,repeat=2):
                    d=intersect(D,L,F,G[0],h,a-b)
                    if d is None:degenerate.append((h[0],a))
                    elif d is not False and d[h[0]]==a:add(d)
            if degenerate:axes.append((G,cap,degenerate))
        else:
            choices=[(h,a) for h in left+[x for x,y in G] for a in L]
            axes.append((G,cap,choices))
    return C,axes,free

def handle_old(D,L,F,C,axes,H):
    q=len(L);z=A.Poly([])
    old=[]
    for d in C:
        if check_one(D,L,F,d,H):old.append(d)
    for G,cap,choices in axes:
        i,j=G[0]
        seen=set()
        for h,a in choices:
            if (h,key(a)) in seen:continue
            seen.add((h,key(a)))
            for f,X,E,d in joinaxis(D,L,F,i,j,z,h,a):
                if sum(t in X for t in d)>2:continue
                assert all(d[u]==d[v] for u,v in G)
                assert not check_one(E,X,f,d,H)
    if q==4:
        for i,j in combinations(range(7),2):
            for a,b in product(L,repeat=2):
                for f,X,E,d in joinaxis(D,L,F,i,j,a-b,i,a):
                    if sum(t in X for t in d)!=2:continue
                    assert not check_one(E,X,f,d,H)
    return old

def solve_small(p,F,L):
    q=len(L)
    assert q in (4,5)
    D=A.table(p,L);H=Counter()
    if not euclidean(F,D):return H,[],[]
    C,axes,free=ordinary(D,L,F)
    H["fixed",len(C)]+=1
    if q==5:
        a=sum(t for G,t,I in axes)
        assert all(any(G==T for T,u,I in axes) for G,c in free)
        need=max(0,9-a)
        if need>len(C):return H,[],[]
        if need:
            M=all_distances(D,C,F)
            if next(cliques(M,7,7+need,F,9),None) is None:return H,[],[]
    H["full"]+=1
    old=handle_old(D,L,F,C,axes,H)
    if len(old)>=9:
        M=all_distances(D,old,F)
        for S,B in cliques(M,7,16,F,9):core(S,B,F,H)
    if len(old)+sum(c for G,c in free)<9:return H,[],[]
    return H,old,free

def main():
    t=time.monotonic()
    U=Counter()
    for (i,j),p,F,L in groups():
        if len(L)==3:continue
        h,old,V=solve_small(p,F,L)
        U.update(h)
        if old or V:
            print("free",i,j,len(L),len(old),[(len(G),c) for G,c in V],flush=True)
        if "full" in h:print("checked",i,j,sum(y for x,y in h.items() if isinstance(x,tuple) and x[0]=="from"),round(time.monotonic()-t,1),flush=True)
    print("Done",dict(U),round(time.monotonic()-t,1),flush=True)
if __name__=="__main__":
    if sys.argv[1:]:probes()
    else:main()
