"""Compatibility of still flexible x,y,z with the same seventh color."""
from continue_six import *

def load_flex(j):
    raw=gzip.decompress((LEFT/f"{j:03d}.json.gz").read_bytes())
    return [(tuple(map(int,s)),A.cleanbasis(A.Z(M))) for s,M in json.loads(raw)]

def meet(M,N):
    if M==N:return M
    A0=M.ncols()
    T=A.Z([a+b for a,b in zip(M.tolist(),N.tolist())])
    C=A.kernel(T)
    if not C.ncols():return None
    K=A.Z(C.tolist()[:A0])
    X=M*K
    assert X.rank()==X.ncols()
    return A.cleanbasis(X)

def usable(n,p):
    D=table(n,p,list(range(7)))
    for i,j in combinations(range(n),2):
        if sum(D[i][k]==D[j][k] for k in range(n) if k!=i and k!=j)>2:return False
    for T in combinations(range(n),7):
        if len({D[a][b] for a,b in combinations(T,2)})<7:return False
    return True

def testleft(j):
    H=Counter()
    W=load_flex(j)
    if not W:return H,[]
    p,_=seeds()[j]
    H["candidates"]=len(W)
    D=table(6,p,list(range(6)))
    for i,k in combinations(range(6),2):
        u=sum(D[i][v]==D[k][v] for v in range(6) if v!=i and v!=k)
        outside=sum(c[i]!=c[k] for c,M in W)
        if outside+2-u<3:
            H["axis bound"]+=1
            return H,[]
    P=[code_table(6,p,c) for c,M in W]
    assert all(usable(7,s) for s in P)
    keys={}
    K=[keys.setdefault(tuple(M.entries()),len(keys)) for c,M in W]
    cache={}
    edges={}
    options={}
    for a,b in combinations(range(len(W)),2):
        x,M=W[a];y,N=W[b]
        if sum(i==j for i,j in zip(x,y))>=3:continue
        labels=[i for i in range(7) if usable(8,code_table(7,P[a],y+(i,)))]
        if not labels:continue
        options[a,b]=labels
    todo=set()
    for a,b in options:
        for t in range(b+1,len(W)):
            if (a,t) not in options or (b,t) not in options:continue
            if any(all(W[v][0][i]==W[v][0][k] for v in (a,b,t)) for i,k in combinations(range(6),2)):continue
            todo.update(((a,b),(a,t),(b,t)))
    for a,b in sorted(todo):
        x,M=W[a];y,N=W[b]
        labels=options[a,b]
        H["pairs"]+=1
        key=tuple(sorted((K[a],K[b])))
        if key not in cache:
            U=meet(M,N)
            # A finite algebraic solution of this common subspace is
            # independent of the choice of a particular word in it.
            F=A.cubic_lifts(P[a],U) if U is not None else []
            cache[key]=U,None if F is False else F
        U,F=cache[key]
        if F is not None:
            H["intersection finite"]+=1
            for f,L in F:
                Q=valid(7,P[a],f,L)
                if Q is None:continue
                d=one_spoke([row[:6] for row in Q[:6]],L,f,y)
                if d is None:continue
                # A second point is distinct by the prefix-agreement test.
                R=all_distances([row[:6] for row in Q[:6]],[Q[6][:6],d],f)
                if R[6][7] not in [L[i] for i in labels] or not good_point(R[7][:7],Q,f):continue
                full_chain(R,L,f,H)
            continue
        H["common flexible"]+=1
        for i in labels:
            v=y+(i,)
            p8,V=append_space(7,P[a],U,v)
            F=components(8,p8,V)
            if F is None:
                edges.setdefault((a,b),[]).append((i,p8,A.cleanbasis(V)))
                H["edge"]+=1
            else:
                for f,L in F:verify_table(8,p8,f,L,H)
    unresolved=[]
    for (a,b),E in edges.items():
        for c in range(b+1,len(W)):
            if (a,c) not in edges or (b,c) not in edges:continue
            H["triangles"]+=1
            for (i,p8,U),(j0,_,V),(k,_,R) in product(E,edges[a,c],edges[b,c]):
                z=W[c][0]+(j0,k)
                if not usable(9,code_table(8,p8,z)):continue
                M=meet(U,V)
                if M is None:continue
                M=meet(M,R)
                if M is None:continue
                p9,N=append_space(8,p8,M,z)
                F=components(9,p9,N)
                if F is None:
                    unresolved.append((p9,A.cleanbasis(N)))
                else:
                    for f,L in F:verify_table(9,p9,f,L,H)
    return H,unresolved

def main():
    t=time.monotonic();H=Counter()
    args=list(map(int,sys.argv[1:]))
    for j in args or range(len(seeds())):
        if not (LEFT/f"{j:03d}.json.gz").exists():
            print("pending",j,flush=True)
            break
        h,V=testleft(j)
        if h:
            print(j,len(V),dict(h),round(time.monotonic()-t,1),flush=True)
            H.update(h)
        if V:
            output=LEFT/f"{j:03d}.pending.gz"
            raw=json.dumps([[word(p),[[int(u) for u in row] for row in M.tolist()]] for p,M in V],
                           separators=(',',':')).encode()
            if output.exists():assert gzip.decompress(output.read_bytes())==raw
            else:
                with output.open("xb") as f:f.write(gzip.compress(raw,compresslevel=6,mtime=0))
    print("total",dict(H),flush=True)
if __name__=="__main__":main()
