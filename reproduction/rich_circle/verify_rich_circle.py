"""Finite verification for AnyRichCircle.tex.

Use Python 3.10+, assertions enabled, and a C11 compiler.  With no
options, compile all_progressions.c and run all cases in sequence.
With --replay, skip the C computation and test only the archived
residual table and the regular grids.
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations,combinations_with_replacement,permutations
from math import gcd,isqrt
import os
from pathlib import Path
import re
from subprocess import run


def regular(h):
    """Choose a characteristic and a primitive root for the trace tests."""
    p=2*h*(1000000//(2*h))+1
    while not all(p%d for d in range(2,isqrt(p)+1)):
        p+=2*h
    for i in range(2,p):
        z=pow(i,(p-1)//(2*h),p)
        if all(pow(z,k,p)!=1 for k in range(1,2*h)):
            break
    assert pow(z,2*h,p)==1
    assert all(pow(z,k,p)!=1 for k in range(1,2*h))
    R=[(pow(z,i,p)+pow(z,-i,p))%p for i in range(2*h)]
    assert len(set(R[:h+1]))==h+1
    return p,z,R


def caps(h):
    p,z,R=regular(h)
    units=[d for d in range(1,2*h) if gcd(d,2*h)==1]
    inputs=[range(e,h+1,2) for e in (0,1)]
    A=[[1,1],[1,1]]
    B=[1,1]
    C=1
    models=[{},{}]
    for e in (0,1):
        X=inputs[e]
        for f in (0,1):
            Y=inputs[f]
            out={R[j] for j in Y}
            for i,j in combinations(X,2):
                inv=pow(R[j]-R[i],-1,p)
                for u,v in permutations(Y,2):
                    d=(R[v]-R[u])*inv%p
                    c=(R[u]-d*R[i])%p
                    if not c:
                        # Certify that the numerator of the intercept vanishes
                        # under every primitive embedding in the residue field.
                        for q in units:
                            val=lambda a:R[a*q%(2*h)]
                            assert (val(u)*val(j)-val(v)*val(i))%p==0
                        continue
                    image={(d*R[a]+c)%p for a in X}
                    common=image&out
                    A[e][f]=max(A[e][f],len(common))
                    if f:
                        continue
                    count=len(common-{2})
                    if (c+d*d-1)%p==0:
                        B[e]=max(B[e],count)
                        if count>=2:
                            models[e][d]={k for k in range(1,h//2+1)
                                          if R[2*k] in common}
                    if not e and (c+2*d-2)%p==0:
                        C=max(C,count)
    return p,z,R,A,B,C,models


def evaluate(h):
    # Prime p == 1 mod 2h, root z of order 2h and a nonsquare u.
    p=2*h*(10000//(2*h))+1
    while not all(p%d for d in range(2,isqrt(p)+1)):
        p+=2*h
    z=next(x for x in range(2,p) if pow(x,2*h,p)==1
           and all(pow(x,i,p)!=1 for i in range(1,2*h)))
    roots={x*x%p:x for x in range(p)}
    u=next(i for i in range(1,p) if i not in roots)
    R=[(pow(z,j,p)+pow(z,-j,p))%p for j in range(2*h)]
    assert len(set(R[:h+1]))==h+1
    # T_j=2*cos(pi*j/h).  Values 0,1 remain distinct from every
    # different trace, allowing reduction of the excluded radii 0,+1,-1.
    assert all((x==0)==(2*j==h) and (x==1)==(3*j==h)
               for j,x in enumerate(R[:h+1]))

    def plus(x,y):
        return (x[0]+y[0])%p,(x[1]+y[1])%p

    def scale(x,a):
        return x[0]*a%p,x[1]*a%p

    def mul(x,y):
        return (x[0]*y[0]+u*x[1]*y[1])%p,(x[0]*y[1]+x[1]*y[0])%p

    def radii(x,d):
        # Signed radii r with 1+r^2-r*x=d in F_p[sqrt(u)].
        det=(x*x+4*d-4)%p
        if det in roots:
            y=(roots[det],0)
        else:
            y=(0,roots[det*pow(u,-1,p)%p])
        assert mul(y,y)==(det,0)
        for sign in (-1,1):
            r=scale(plus((x,0),scale(y,sign)),(p+1)//2)
            if r not in ((0,0),(1,0),(p-1,0)):
                yield r

    J=h//2
    chords={(2-R[2*j])%p for j in range(1,J+1)}
    base={(d,0) for d in chords}
    radial={x:set().union(*(set(radii(x,d)) for d in chords)) for x in R}
    best=0
    gap=1000
    tested=0
    one=(1,0)
    zero=(0,0)
    center=(0,zero,zero,frozenset({one}))

    def search(A,k):
        nonlocal best,gap,tested
        tested+=1
        rows=[]
        slots=[]
        for j in range(h):
            X={R[(2*i-j)%(2*h)] for i in A}
            slots.append(2-sum((2*i-j)%h==0 for i in A))
            row=[]
            for r in sorted(set().union(*(radial[x] for x in X))):
                sq=mul(r,r)
                S=frozenset(plus(plus(one,sq),scale(r,-x)) for x in X)
                if len(S|base)<=k:
                    row.append((j,r,sq,S))
            rows.append(row)

        def visit(j,points,D,c):
            nonlocal best,gap
            if len(D)>k:
                return
            size=len(points)
            best=max(best,size)
            gap=min(gap,2*k+2-len(A)-size)
            assert len(A)+size<2*k+2
            if j>=h:
                return
            for count in range(slots[j]-c+1):
                for row in combinations_with_replacement(rows[j],count):
                    pts=list(points)
                    colors=set(D)
                    for pin in row:
                        _,r,sq,S=pin
                        colors.update(S)
                        if len(colors)>k:
                            break
                        for i,s,ss,_ in pts:
                            colors.add(plus(plus(sq,ss),scale(mul(r,s),-R[j-i])))
                        pts.append(pin)
                    if len(colors)<=k:
                        visit(j+1,pts,colors,c)

        visit(0,[],base,0)
        if min(slots)>0:
            visit(0,[center],base|{one},1)

    for t in range(J+1,h+1):
        for B in combinations(range(1,h),t-1):
            A=(0,)+B
            if any(tuple(sorted((a-b)%h for a in A))<A for b in A):
                continue
            for k in range(J,t):
                search(A,k)
    print(h,p,z,u,tested,best,gap)


class Field:
    """Elements (u,v) represent u+vT, where T^2=a+bT."""
    def __init__(self,p,a=0,b=0):
        self.p,self.a,self.b = p,a,b
    def add(self,x,y):
        return ((x[0]+y[0])%self.p,(x[1]+y[1])%self.p)
    def sub(self,x,y):
        return ((x[0]-y[0])%self.p,(x[1]-y[1])%self.p)
    def scale(self,r,x):
        return ((r*x[0])%self.p,(r*x[1])%self.p)
    def mul(self,x,y):
        u,v=x
        r,s=y
        return ((u*r+self.a*v*s)%self.p,
                (u*s+v*r+self.b*v*s)%self.p)
    def inv(self,x):
        u,v=x
        norm=(u*u+self.b*u*v-self.a*v*v)%self.p
        assert norm
        return self.scale(pow(norm,-1,self.p),(u+self.b*v,-v))


def root_cases(p,coeff):
    """For an even polynomial f(z), list z^2 up to conjugacy over F_p."""
    assert all(a==0 for a in coeff[1::2])
    g=coeff[0::2]
    assert len(g) in (2,3) and g[-1] and g[0]
    g=[a*pow(g[-1],-1,p)%p for a in g]
    if len(g)==2:
        yield Field(p),((-g[0])%p,0)
        return
    c,b,_=g
    disc=(b*b-4*c)%p
    assert disc
    if pow(disc,(p-1)//2,p)==p-1:
        yield Field(p,(-c)%p,(-b)%p),(0,1)
    else:
        w=next(x for x in range(p) if (x*x-disc)%p==0)
        for s in (w,-w):
            yield Field(p),(((s-b)*pow(2,-1,p))%p,0)


def axis_check(h,p,root,F,t):
    zero,one,two=(0,0),(1,0),(2,0)
    rootpow=lambda i:pow(root,i%(2*h),p)
    add,sub,mul,scale,inv=F.add,F.sub,F.mul,F.scale,F.inv
    chords={sub(two,((rootpow(2*k)+rootpow(-2*k))%p,0))
            for k in range(1,h//2+1)}
    chords.update(sub(two,add(scale(rootpow(2*k),t),
                              scale(rootpow(-2*k),inv(t))))
                  for k in range(h))
    assert zero not in chords and len(chords)==h+h//2
    def candidates(j):
        # X is multiplied by z and the signed radius divided by z.
        X=[add(scale(rootpow(2*i-j),t),(rootpow(j-2*i),0))
           for i in range(h)]
        assert len(set(X))==h
        table={}
        for i in range(h):
            u,v=X[i],X[(i+1)%h]
            denom=inv(sub(v,u))
            for a,b in permutations(chords,2):
                s=mul(sub(a,b),denom)
                base=add(one,mul(t,mul(s,s)))
                if sub(base,mul(s,u))!=a:
                    continue
                spokes={sub(base,mul(s,x)) for x in X}
                assert len(spokes)==h
                if len(spokes-chords)<=(h-2+h%2)//2:
                    table[s]=spokes
        return table
    first=candidates(0)
    assert first
    for labels in first.values():
        assert zero not in labels and len(labels|chords)==2*h-1
    # Every possible reference observer forces the full circle and k=2h-1.
    # In that case every axis must hold two exterior points.
    j=1 if h==4 else 0
    other=candidates(j) if j else first
    for obs in first.values():
        palette=chords|obs
        slots=[s for s,S in other.items() if S<=palette]
        for s,u in combinations_with_replacement(slots,2):
            gap=sub(s,u)
            assert mul(t,mul(gap,gap)) not in palette
    return len(first)


def regular_grids():
    print("h p primitive nonsquare cases max_observers min_deficit")
    for h in (*range(2,11),12):
        evaluate(h)

    rows={}
    print("h p root A B C")
    for h in range(8,31):
        rows[h]=caps(h)
        p,z,R,A,B,C,models=rows[h]
        a=max(map(max,A))
        b=max(B)
        J=h//2
        print(h,p,z,a,b,C)
        assert C<=a
        if h==11 or h>=13:
            if h==18:
                assert a<=4 and b<=3 and C<=2
                assert all(len(L)<=2 or 3 in L for L in models[1].values())
            else:
                assert 2*b+a<=J
            assert 2*J+1-2*b>h/2
            assert 2*b+C<=J

    for mh in range(5,31):
        u=2*mh
        b=next(j for j in range(2,u+2) if gcd(j,u)==1)
        if u in rows:
            b=min(b,max(rows[u][4]))
        for m in range(5,mh+1):
            if mh%m==0:
                h=mh//m
                if (m,h)==(6,1):
                    assert b==3
                else:
                    assert (m-1)*h+2-h%2>2*b
    print("All regular grids verified")


def totals():
    triples=total=0
    for h in range(1,61):
        for m in range(2,43):
            if m*h<4:
                continue
            if m==2:
                b=next(j for j in range(2,h+2) if gcd(j,h)==1)
                if h+1-h%2>12*b:
                    continue
            elif (m+3*(m//3)-4)*h>79:
                continue
            assert m*h<=120
            I=m*h-(h+1)//2
            start=m+m//3
            for l in range(start,min(start+2,2*m)):
                triples+=1+l%2
                total+=(1+l%2)*I*(I-1)
    return triples,total


def verify(log):
    families=set()
    nominal=Counter()
    cases=Counter()
    quadratic=Counter()
    stats=None
    flat=0
    for line in log.strip().splitlines():
        if line.startswith("issues "):
            continue
        if line.startswith("pairs="):
            assert stats is None
            stats={s:int(k) for s,k in re.findall(r"([a-z]+)=(\d+)",line)}
            continue
        if line.startswith("FLAT "):
            assert line.split()[1:5]==["2","3","2","0"]
            flat+=1
            continue
        assert line.startswith("ROOT "),line
        m,h,l,e,i,j,p,root,lost,d,*f=map(int,line.split()[1:])
        assert m==l==2 and h in (2,3,4,6,7) and e==0
        families.add((m,h,l,e,i,j))
        nominal[h]+=1
        if h<=3:
            # These two orders are settled directly in the proof.
            continue
        assert d+1==len(f) and d in (2,4) and all(0<=x<p for x in f)
        assert p>200000 and all(p%a for a in range(2,isqrt(p)+1))
        assert pow(root,2*h,p)==1 and all(pow(root,a,p)!=1
                                            for a in range(1,2*h))
        for field,t in root_cases(p,f):
            assert t!=(0,0)
            if t[1]:
                quadratic[h]+=1
            axis_check(h,p,root,field,t)
            cases[h]+=1
    assert stats and totals()==(597,1108944) and stats["pairs"]==totals()[1]
    assert stats["identity"]==flat==1
    assert stats["open"]==len(families)
    assert sum(stats[key] for key in
               ("trivial","constants","missed","identity","open"))==stats["pairs"]
    assert nominal=={2:2,3:4,4:4,6:26,7:12}
    assert cases=={4:4,6:48,7:12} and quadratic=={6:4}
    print("Progression statistics",stats)
    print("Residual polynomials",dict(nominal))
    print("Residual field cases up to conjugacy",dict(cases))
    print("All second-point checks passed")


def main():
    parser=ArgumentParser()
    parser.add_argument("--cc",default=os.environ.get("CC","cc"))
    parser.add_argument("--sysroot",default="")
    parser.add_argument("--replay",action="store_true")
    args=parser.parse_args()
    here=Path(__file__).resolve().parent
    archive=(here/"all_progressions_4_120.txt").read_text(encoding="ascii")
    regular_grids()
    if args.replay:
        print("Replay of saved residuals only")
        verify(archive)
        return
    td=here/"tmp"/"grid_verify"
    td.mkdir(parents=True,exist_ok=True)
    exe=td/("all_progressions.exe" if os.name=="nt" else "all_progressions")
    cc=[args.cc,"-O3","-std=c11"]
    if args.sysroot:
        cc.append("--sysroot="+args.sysroot)
    run([*cc,str(here/"all_progressions.c"),"-o",str(exe)],check=True)
    r=run([exe,"4","120"],capture_output=True,text=True)
    if r.returncode!=2:
        raise RuntimeError("Unexpected filter status",r.returncode,r.stdout,r.stderr)
    assert r.stdout.strip()==archive.strip()
    print("Rebuilt filter reproduced the archived table")
    verify(r.stdout)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
