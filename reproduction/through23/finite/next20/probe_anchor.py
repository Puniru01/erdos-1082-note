"""Cut a chord-pattern family by assigning the spokes of an extra vertex."""
from anchor7 import *
from real import positive
from extension import unique
from itertools import chain

def gram_circle(D,idx,c):
    i,j,k=idx[:3]
    x,X,M,I,e2,e1=A.init(7)
    U,V,Z=x[D[i][j]],x[D[i][k]],x[D[j][k]]
    W=U+V-Z
    a,b,d=[x[t] for t in c[:3]]
    R=U+a-b;S=V+a-d
    H=4*U*V-W*W
    E=a*H-U*(2*V*R-W*S)-V*(2*U*S-W*R)
    f=A.Z(1,len(X[3]))
    for e,m in E.to_dict().items():f[0,I[e]]=m
    return f

def satfast(B,tri):
    q=7;Z=A.Z
    _,X,M,_,idx2,idx1=A.init(q)
    while B.ncols():
        r=B.ncols()
        vals=B.tolist()
        if not all(any(vals[i]) for i in range(q)):return Z(B.nrows(),0)
        Y=[Z([vals[t] for t in row]) for row in idx2]
        T=[Z([vals[t] for t in row]) for row in idx1]
        def H(i,j,k):
            pair=lambda a,b:T[M[2][tuple(sorted((a,b)))]]
            return 2*(pair(i,j)+pair(j,k)+pair(k,i))-pair(i,i)-pair(j,j)-pair(k,k)
        cond=[]
        sources=chain(((v,Y) for v in Y),((u-v,Y) for u,v in combinations(Y,2)),
                      ((H(*t),T) for t in tri),[(T[0],T)])
        for E,S in sources:
            if not E:return Z(B.nrows(),0)
            L=A.kernel(E.transpose(),False).transpose()
            if not L.nrows():continue
            for V in S:
                W=L*V
                if W:cond.append(W)
            if len(cond)>=4:
                C=A.rowstack(cond)
                if C.rank()*2>=r:break
        if not cond:return B
        K=A.kernel(A.rowstack(cond))
        assert K.ncols()<r
        B=A.normalize(B*K)
    return B

def multi_assign(n,p,circ,idx,stop=0):
    import itertools
    D=table(n,p,list(range(7)))
    diameter=D[0][n//2]
    N,tri=gram(p,n)
    N=A.cleanbasis(sat(N,7,tri))
    H=Counter()
    hits=set()
    flex=[]
    start=time.monotonic()
    cols=colors(n,p)
    def verify(f,L):
        k=json.dumps(A.serialize(f,L))
        if k in hits:return
        hits.add(k)
        E=valid(n,p,f,L)
        if E is None:return
        if any(not positive(f,L[diameter]-t) for i,t in enumerate(L) if i!=diameter):return
        H["Euclidean"]+=1
        U=universe(E,L,f,7,False)
        H["same",len(U)]+=1
        if len(U)+n<10:return
        V=universe(E,L,f,9,False)
        H["larger",len(V)]+=1
        if len(V)+n<20:return
        Q=all_distances(E,V,f)
        assert next(cliques(Q,n,20,f,9),None) is None
    def check(c,B):
        h=len(c)
        V=idx[:h]
        if not allowed(D,V,c):return
        H[h,"visit"]+=1
        E=block(D,V,c)
        K=A.kernel(E*B)
        if not K.ncols():
            H[h,"zero"]+=1;return
        U=A.normalize(B*K)
        circle=gram_circle(D,V,c) if circ else None
        if circ and not circle*U:
            H[h,"on"]+=1;return
        tris=sorted(set(tri)|{tuple(sorted((D[i][j],a,b))) for (i,a),(j,b) in combinations(zip(V,c),2)})
        U=satfast(U,tris)
        if not U.ncols():
            H[h,"zero"]+=1;return
        if circ and not circle*U:
            H[h,"on"]+=1;return
        F=A.cubic_lifts(p,U)
        if F is None or F is False:
            H[h,"flex"]+=1
            if h==n:
                flex.append(c)
            else:
                for z in cols:check(c+(z,),U)
            return
        H[h,"finite"]+=1
        for f,L in F:verify(f,L)
    for j,c in enumerate(product(cols,repeat=3),1):
        if j%50==0:print("step",j,"elapsed",round(time.monotonic()-start,1),"H",dict(H),flush=True)
        if stop and j>stop:break
        check(c,N)
    print("finished",word(p),"seconds",round(time.monotonic()-start,1),"H",dict(H),"unresolved",flex,flush=True)
    return flex

def main():
    if not __debug__:raise SystemExit("Run without -O")
    patterns=list(from_log())
    indices=list(map(int,sys.argv[1:])) if len(sys.argv)>1 else range(8)
    for i in indices:
        n,c,r,p=patterns[i]
        print("index",i,"pattern",n,c,r,word(p),flush=True)
        multi_assign(n,p,c,tuple(range(n)))
if __name__=="__main__":main()
