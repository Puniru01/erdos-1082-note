from run_spokes import *
def extra_rows(n,p,c,q):
    v=table(n,p,list(range(q)))
    x,X,M,I,idx2,idx1=A.init(q)
    G=[[x[v[0][i]]+x[v[0][j]]-(x[v[i][j]] if i!=j else 0) for i in range(1,n)] for j in range(1,n)]
    z=[x[c[0]]+x[v[0][i]]-x[c[i]] for i in range(1,n)]
    for w,b in zip(G,z):w.append(b)
    G.append(z+[2*x[c[0]]])
    T=list(combinations(range(n),3))
    U=[]
    for (a,b,d),(i,j,k) in combinations_with_replacement(T,2):
        if max(k,d)!=n-1:continue
        B,C,D=G[a],G[b],G[d]
        f=B[i]*(C[j]*D[k]-C[k]*D[j])+B[j]*(C[k]*D[i]-C[i]*D[k])+B[k]*(C[i]*D[j]-C[j]*D[i])
        if not f:continue
        w=[0]*len(X[3])
        for e,t in f.to_dict().items():w[I[e]]=t
        U.append(w)
    return A.Z(U)

def test(n,k,j,q,words):
    _,p,N=prepare(n,k,j,q)
    X=A.init(q)[1][3]
    for s in words:
        c=tuple(map(int,s));h=len(c)
        t=table(n,p,list(range(q)))
        w=tuple(t[a][b] for a,b in combinations(range(h),2))
        B=extra_rows(h,w,c,q)
        K=A.kernel(B*N)
        C=N*K
        if not C.ncols():print(s,0);continue
        U=A.cleanbasis(C)
        print("word",s,"dimension",U.ncols(),"nulls",K.ncols(),flush=True)
        print("rows",[(i,''.join(map(str,X[i])),w) for i,w in enumerate(U.tolist()) if any(w)][:12])
        print("scaled",K.transpose().tolist()[:5],flush=True)
        print("sizes",[(sum(bool(v) for v in row),max(map(abs,row))) for row in U.transpose().tolist()])
        print("vanish",[''.join(map(str,X[i])) for i,w in enumerate(U.tolist()) if not any(w)][:20],flush=True)
if __name__=="__main__":
    test(7,8,0,8,sys.argv[1:])
