"""Coincidence of profiles on regular eight- and nine-gons."""
from small import *

def data(n):
    a=A.Poly([0,1]);one=A.Poly([1]);two=2*one
    if n==8:
        f=A.Poly([2,0,-4,0,1])
        u=a*a-2
        b=a**3-3*a
        return f,[2-u,two,2+u,2*two],[a,b,-b,-a]
    assert n in (7,9)
    f=A.Poly([-1,-2,1,1]) if n==7 else A.Poly([1,-3,0,1])
    vals=[two,a]
    for j in range(2,n//2+1):vals.append((a*vals[-1]-vals[-2])%f)
    return f,[2-x for x in vals[1:]],vals

def profiles(n):
    f,L,A0=data(n)
    assert f.factor()[1]==[(f,1)]
    seen={}
    for I in combinations(range(len(A0)),3 if n==8 else 4):
        for J in ([I] if n==8 else [I,I[::-1]]):
            u=A0[J[0]]
            v=inverse(A0[J[1]]-u,f)
            w=tuple(key((A0[i]-u)*v%f) for i in J)
            assert w not in seen,(n,seen.get(w),J)
            seen[w]=J
    print(n,"normalized profiles",len(seen),flush=True)

def radius(n):
    f,L,A0=data(n);z=A.Poly([])
    total=0;ok=Counter()
    for d in L:
        for a,b in [(-z,-u*inverse(d,f)%f) for u in L]+[(x*inverse(d-1,f)%f,-inverse(d-1,f)%f) for x in A0]:
            # t^2+a*t+b=0 came from d*t^2 in L or
            # d*t^2=1+t^2-x*t.
            seq=[(y,z) for y in L+A0]+[(z,A.Poly([1]))]
            for g,Z in quadratic(f,a,b,seq):
                total+=1
                r=Z[-1]
                X=Z[:len(L)]
                Y=Z[len(L):-1]
                M=[(1+r*r-x*r)%g for x in Y]
                if any(not a for a in M) or len(unique(X+M))!=len(X+M):continue
                A1=[d*r*r%g for d in X]
                if len(unique(X+M+A1))>9:continue
                if (r*r-1)%g:
                    print("other radius",n,g,r,flush=True)
                assert not (r*r-1)%g
                ok[1 if r==1 else -1]+=1
    print(n,"field branches",total,"unit-radius",dict(ok),flush=True)

def forbidden(n):
    m=2*n;V=range(m)
    words=[]
    for I in combinations(V,7):
        levels={min((u-v)%m,(v-u)%m) for u,v in combinations(I,2)}
        if len(levels) in (5,6):words.append(sum(1<<i for i in I))
    count=0
    for b in ([7] if n==8 else [7,8,9]):
        for A0 in combinations(range(0,m,2),b):
            for Y in combinations(range(1,m,2),8 if n==8 else 16-b):
                mask=sum(1<<i for i in A0+Y)
                assert any(mask&w==w for w in words),(n,A0,Y)
                count+=1
    print(n,"forbidden seven-subsets",len(words),"covered",count,flush=True)

if __name__=="__main__":
    for n in (8,9):
        profiles(n)
        radius(n)
        forbidden(n)
