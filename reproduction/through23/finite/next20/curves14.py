"""Transfer the complete specialization sieve of proof18 to threshold 14 and budget 8."""
from extend14 import A, Counter, ROOT, gzip,json,sys,time,combinations, row
from curves import (sieve, rational, gram_check, merge_generic, monic, polykey, area)
from cyclo import cyclo, primitive
from itertools import chain, product

def branches(p,L,G,target=14,limit=8):
    n0=7
    if len(G)+n0<target:return [],[]
    Q,old=merge_generic(p,L,G)
    n=len(Q)
    b=limit-len(L)
    exc={}
    survivors=[]
    def visit(P,Y,U):
        if len(P)==target:
            survivors.append((P,[[Q[i][j] for i in P] for j in P],old+U))
            return
        for j,x in enumerate(Y):
            if len(Y)-j+len(P)<target:return
            if any(not Q[x][i] for i in P):continue
            if any(not area(Q[x][i],Q[x][k],Q[i][k]) for i,k in combinations(P,2)):continue
            V=U[:]
            for i in P:
                z=Q[x][i]
                if z not in old and z not in V:
                    V.append(z)
                    if len(V)>b:break
            if len(V)>b:
                for u,v in chain(product(V,old),combinations(V,2)):
                    f=monic(u-v)
                    assert f
                    if f.degree()>0:exc[polykey(f)]=f
                continue
            visit(P+[x],Y[j+1:],V)
    visit(list(range(n0)),list(range(n0,n)),[])
    return survivors,list(exc.values())

def roots(i,p):
    N=A.cleanbasis(A.reduce_space(p,A.minor_space(p)))
    if i in (417,715):
        L=cyclo(i)
    else:
        L,I=rational(i,p,N)
        if I is not None:assert not A.is_valid(p,A.Poly([0,1]),I)
    gram_check(p,L)
    G,V=sieve(p,L,8,True)
    kept=[type(L[0])(list(a)) for a,S in V.items() if len(G)+len(S)>=7]
    survivors,extra=branches(p,L,G)
    print(i,"generic",len(G),"bins",len(V),"kept",len(kept),"extra",len(extra),"survive",len(survivors),flush=True)
    if survivors:raise AssertionError(i)
    seen=set()
    for g in kept+extra:
        if i in (417,715):
            possibilities=primitive(g,L)
        else:
            c,fac=g.factor()
            X=A.Poly([c])
            for f,e in fac:X*=f**e
            assert X==g
            possibilities=[(f,[x%f for x in L]) for f,e in fac]
        for f,X in possibilities:
            key=polykey(f),tuple(map(polykey,X))
            if key in seen:continue
            seen.add(key)
            if A.is_valid(p,f,X):yield f,X

def main():
    if not __debug__:raise SystemExit("Run without -O")
    P=A.pats()
    r=json.loads(gzip.decompress((ROOT/"cases.json.gz").read_bytes()))
    chosen=sorted(int(i) for i in r["curves"] if max(P[int(i)])==5)
    assert len(chosen)==37
    if len(sys.argv)>1:chosen=list(map(int,sys.argv[1:]))
    H=Counter()
    T=time.monotonic()
    total=0
    for i in chosen:
        t=time.monotonic()
        m=0
        hist=Counter()
        for j,(f,X) in enumerate(roots(i,P[i]),1):
            c,h=row(P[i],f,X)
            m+=1
            total+=1
            H.update(h)
            hist.update(h)
        print(i,"valid",m,"hist",dict(hist),"seconds",round(time.monotonic()-t,1),flush=True)
    print("Summary",len(chosen),dict(H),"tables",sum(H.values()),"seconds",round(time.monotonic()-T,1))
    if len(sys.argv)==1:
        assert total==1581 and H=={(7,0):4,(8,2):172,(7,2):8,(8,4):120}
if __name__=="__main__":main()
