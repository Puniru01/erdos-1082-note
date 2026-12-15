"""Probe seven-point seeds with <=5 distances when exactly 6 is unavailable."""
from extend14 import A, Counter, ROOT, gzip,json,sys,time,combinations,universe, all_distances,cliques
from extension import key, good_point, unique, inverse, area
from collections import defaultdict
from itertools import chain,product
from line_extension import check_axes, follow, residual_axis

def groups():
    P=A.pats()
    r=json.loads(gzip.decompress((ROOT/"cases.json.gz").read_bytes()))
    for n,V in r['rigid'].items():
        i=int(n)
        for j,(data,_) in enumerate(V):
            f,L=A.deserialize(data)
            if len(L)<=5:yield (i,j),P[i],f,L

def calc(p,f,L,maxq=5):
    n=7
    D=A.table(p,L)
    V=range(n)
    q=len(L)
    z=A.Poly([])
    U,V0,W=D[0][1],D[0][2],D[0][1]+D[0][2]-D[1][2]
    def bis(i,j):
        return (D[0][j]-D[0][i]-D[1][j]+D[1][i],
                D[0][j]-D[0][i]-D[2][j]+D[2][i],
                D[0][j]-D[0][i])
    lines={e:bis(*e) for e in combinations(V,2)}
    def normalize3(v):
        t=inverse(next(z for z in v if z),f)
        return tuple(key((u*t)%f) for u in v)
    classes=defaultdict(list)
    for e,line in lines.items():
        classes[normalize3(line)].append(e)
    def admissible(d):
        for h in V:
            C=unique([D[i][j] for i,j in combinations(V,2) if i!=h and j!=h]+[d[i] for i in V if i!=h])
            if maxq<len(C)<7:return False
        return True
    fixed={}
    def consider(d):
        if not good_point(d,D,f) or len(unique(L+d))>8 or not admissible(d):return
        fixed[tuple(key(h) for h in d[:3])]=d
    def solve(line1,line2):
        a,b,c=line1
        A1,B,C=line2
        h=(a*B-A1*b)%f
        if not h:return
        E=inverse(h,f)
        u=((c*B-b*C)*E)%f
        v=((a*C-c*A1)*E)%f
        r=(U*u*u+V0*v*v+W*u*v)%f
        d=[(D[0][i]+r-u*(D[0][i]+U-D[1][i])-v*(D[0][i]+V0-D[2][i]))%f for i in V]
        consider(d)
    for e,g in combinations([P[0] for P in classes.values()],2):solve(lines[e],lines[g])
    for i,j,k in combinations(V,3):
        U1,V1,Z=D[i][j],D[i][k],D[j][k]
        W1=U1+V1-Z
        H=area(U1,V1,Z)%f
        E=inverse(H,f)
        for a,y,w in product(L,repeat=3):
            t=U1+a-y
            h=V1+a-w
            if (V1*t*t+U1*h*h-W1*t*h-H*a)%f:continue
            u=((2*V1*t-W1*h)*E)%f
            v=((2*U1*h-W1*t)*E)%f
            d=[(a+D[i][s]-u*(U1+D[i][s]-D[j][s])-v*(V1+D[i][s]-D[k][s]))%f for s in V]
            consider(d)
    axes=0
    for P in classes.values():
        if len(P)<q-3:continue
        R=[j for j in V if all(j not in e for e in P)]
        poles=[i for i in V if D[P[0][0]][i]==D[P[0][1]][i]]
        if len(P)==3 or (q==5 and residual_axis(D,f,P,q)):axes+=2-len(poles)
        for i,j in combinations(R,2):
            a,b,c=lines[i,j]
            for m,t in product(L,repeat=2):
                solve(lines[P[0]],(a,b,c+m-t))
    C=list(fixed.values())
    hist=Counter(len(unique(L+d))-q for d in C)
    M=all_distances(D,C,f)
    extra=min(7,len(C))
    while extra and next(cliques(M,7,7+extra,f,8),None) is None:extra-=1
    if extra==7:
        for S,B in cliques(M,7,14,f,8):
            Z=universe(S,B,f,9,False)
            print("fixed 14-table",len(B),"extra",len(Z),flush=True)
            if len(Z)>=6:
                Q0=all_distances(S,Z,f)
                assert next(cliques(Q0,14,20,f,9),None) is None
    if q<5:
        M=[follow(f,D,L,d) for d in C if any(x not in L for x in d)]
        assert not M or max(M)<=6
        extra=hist[0]
    return hist,extra,axes

def main():
    if not __debug__:raise SystemExit("Run without -O")
    Z=Counter()
    for (i,j),p,f,L in groups():
        q=len(L)
        D=A.table(p,L)
        if q==3:
            assert not universe(D,L,f,3)
            M=check_axes(D,L,f)
            assert max(M)<=6
            print(i,j,"q",q,"two old hits",dict(M),flush=True)
            continue
        h,e,a=calc(p,f,L,q)
        if q==4 or e+a>=7:
            M=check_axes(D,L,f)
            assert not M or max(M)<=6
            assert e<7 and (q==5 or e+a<7 or i in (363,761,880))
            print(i,j,"q",q,dict(h),"fixed",e,"axes",a,"quadratics",dict(M),flush=True)
        Z[q,e,a]+=1
    print("Total",Z)
    assert sum(Z.values())==120
if __name__=="__main__":main()
