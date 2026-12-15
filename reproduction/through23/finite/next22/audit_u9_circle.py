"""Independent Gram audit of the nine-point circle branch.
Use Q(omega)[z] from FLINT, no complex-coordinate triple reconstruction,
and a pairwise product obstruction instead of branching on new labels.
"""
if not __debug__:raise SystemExit("Run without -O")
from fixed import *
from cyclo import field,t,u
from math import prod
from curves import polykey,monic

def run_case(m,kind):
    P=field([1]*m)
    z=P(t);w=P(u)
    assert w**m==1
    phases=(0,1,2) if kind=="end" else ((0,1,-1) if kind=="middle" else (0,1))
    d=max(phases)-min(phases)
    unit=z**d
    sites=[(a,i) for a in phases for i in range(m)]
    def length(a,b):
        s=a[0]-b[0];j=a[1]-b[1]
        return 2*unit-z**(d+s)*w**(j%m)-z**(d-s)*w**((-j)%m)
    L=unique(length(x,y) for x,y in combinations(sites,2))
    assert len(L)==7
    bad=z*prod(L)*prod(a-b for a,b in combinations(L,2))
    assert bad
    C=Counter()
    for step in ((1,2) if kind=="five" else (1,)):
        i,j,k=(0,0),(0,step),(0,(-step)%m)
        U,V,Z=length(i,j),length(i,k),length(j,k)
        W=U+V-Z;H=4*U*V-W**2
        assert H
        targets=[p for p in sites if p not in (i,j,k)]
        if kind=="eight":targets=[p for p in targets if p not in ((0,2),(1,4))]
        alternatives=[[p for p in targets if p!=(1,h)] for h in range(5)] if kind=="five" else [targets]
        for group in alternatives:
            R=unique(length(a,b) for a,b in combinations(group+[i,j,k],2))
            assert len(R)==7 and all(a in L for a in R)
        atoms={p:(length(i,p),length(i,p)+U-length(j,p),length(i,p)+V-length(k,p)) for p in targets}
        for a,b,c in product(L,repeat=3):
            if a==b==c:continue
            C["assignments"]+=1
            r=U+a-b;s=V+a-c
            h=2*V*r-W*s;g=2*U*s-W*r
            f=V*r*r+U*s*s-W*r*s-H*a
            circle=H*a-U*h-V*g
            if not circle:continue
            def clean(f):
                if not f:return f
                f=f//f.gcd(f.derivative())
                f=f//f.gcd(circle)
                if f.degree()>0:f=f//f.gcd(bad)
                return monic(f)
            f=clean(f)
            if f and f.degree()==0:continue
            C["norm"]+=1
            def rem(x):return x%f if f else x
            D={p:rem(H*(a+B)-h*X-g*Y) for p,(B,X,Y) in atoms.items()}
            B={}
            for p,v in D.items():
                b0=P(1)
                for x in L:b0=rem(b0*rem(v-H*x))
                B[p]=b0
            for group in alternatives:
                C["cases"]+=1
                v=f
                if kind=="eight":
                    obstructions=(B[p] for p in group)
                else:
                    # Two targets may not represent different fresh values.
                    obstructions=(rem(B[p]*B[q]*(D[p]-D[q])) for p,q in combinations(group,2))
                for eq in obstructions:
                    if not eq:continue
                    v=v.gcd(eq) if v else clean(eq)
                    if v and v.degree()==0:break
                assert v and v.degree()==0,(m,kind,step,group,a,b,c,v)
    print(kind,dict(C),flush=True)
    return C

def main():
    start=time.monotonic()
    for m,k,n in ((3,"end",234),(3,"middle",234),(5,"five",560),(5,"eight",280)):
        H=run_case(m,k)
        assert H["norm"]==n
    print("passed",round(time.monotonic()-start,1),flush=True)
if __name__=="__main__":main()
