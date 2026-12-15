"""No seven-point six-distance seed inside a 12-point seven-distance set.
The eleven-cycle test and the matching enumeration use integer masks only.
"""
from itertools import combinations, product
from functools import lru_cache
from collections import Counter

def cycle_words(n):
    # The indices follow the diameter walk, not the boundary walk.
    subsets = list(combinations(range(n),7))
    for w in product((0,1),repeat=n):
        if not all(w<=t[i:]+t[:i] for t in (w,w[::-1]) for i in range(n)):
            continue
        def hits(edges):
            return all(any(i in u and j in u for i,j in edges) for u in subsets)
        if not hits([((i-1)%n,(i+1)%n) for i in range(n) if w[i]==0]):
            continue
        aa=[((i-1)%n,(i+2)%n) for i in range(n) if w[i]+w[(i+1)%n]==0]
        assert aa
        if hits(aa):
            yield "".join("AB"[j] for j in w)


def check_all_sevens(z):
    for c in combinations(range(12),7):
        assert len({z[i][j] for i,j in combinations(c,2)})==7


n=12
M=(1<<n)-1
U=list(combinations(range(n),7))
E=(1<<len(U))-1
W=[[sum(1<<j for j,u in enumerate(U) if i in u and (i+q)%n in u) for i in range(n)] for q in range(6)]
# X[q][b] is the mask of seven-sets hitting the q-step edges starting in b.
def union(q,b):
    v=0
    while b:
        i=b&-b
        v|=W[q][i.bit_length()-1]
        b^=i
    return v
X=[[union(q,b) for b in range(M+1)] for q in range(6)]
def nxt(p):return p|p>>1|(p&1)<<(n-1)
def sub(m):
    h=m
    while h:
        yield h
        h=(h-1)&m
    yield h
def extra(m):
    return (m&(m>>6))==0

T=[[extra(b) for b in range(M+1)]]
for i in range(4):
    T.insert(0,[T[0][nxt(b)] for b in range(M+1)])

def rc(q,p,t,s):
    """Assign ranks q, q+1 or q+2 to all q-step chords.
    p,t mark offsets >=1, >=2 in the preceding layer. s marks offsets
    >=2 two layers earlier. y is the current zero-offset mask, and
    h,z are the current masks for offsets >=1, >=2.
    """
    a=nxt(p)
    b=nxt(t)
    u=X[q-1][p^t]|(X[q-2][s] if q>=3 else 0)
    for y in sub(M^a):
        if X[q][y]|u!=E:continue
        h=M^y
        for d in sub(h^b):
            z=b|d
            if not T[q-1][z]:continue
            yield h,z
@lru_cache(None)
def count(q,p,t,s):
    if q==6:return int((X[5][p^t]|X[4][s])==E)
    return sum(count(q+1,a,b,t) for a,b in rc(q,p,t,s))

def transform(t,q,k,d):
    if d==-1:
        k=(k-q)%12
    return sum(1<<i for i in range(12) if (t>>((k+i*d)%12))&1)
TR={(q,k,d):[transform(t,q,k,d) for t in range(4096)] for q in range(1,6) for k in range(12) for d in (-1,1)}
def representatives():
    """Keep lexicographically minimal mask sequences under rotations/reflections."""
    def visit(t,p,v,s,sym):
        q=1+len(t)
        if q==6:
            yield t,24//len(sym)
            return
        for a,b in rc(q,p,v,s):
            if count(q+1,a,b,v)==0:continue
            st=[]
            for k,d in sym:
                tr=TR[q,k,d]
                moved=tr[a],tr[b]
                if moved<(a,b):break
                if moved==(a,b):st.append((k,d))
            else:
                yield from visit(t+[(a,b)],a,b,v,st)
    yield from visit([],0,0,0,[(k,d) for k in range(12) for d in (-1,1)])

def table(t):
    z=[[0]*12 for _ in range(12)]
    for i in range(12):
        for j,(a,b) in enumerate(t,1):
            z[i][(i+j)%12]=z[(i+j)%12][i]=j+(a>>i&1)+(b>>i&1)
        z[i][(i+6)%12]=7
    return z

C=[]
for q in range(1,7):
    for k in range(12):
        i,j=k,(k+q)%12
        for x,y in combinations([v for v in range(12) if v not in (i,j)],2):
            C.append((i,j,x,y,(i<x<j)==(i<y<j) if i<j else (j<x<i)==(j<y<i)))

def congruent(z):
    """Two triangles on a shared base with fixed side labels and fixed
    same-side status uniquely determine the distance between their apices."""
    known={}
    for i,j,x,y,h in C:
        a,b,c,d=z[i][x],z[j][x],z[i][y],z[j][y]
        if h and a==c and b==d:return False
        u=min((a,b,c,d),(c,d,a,b),(b,a,d,c),(d,c,b,a))
        t=h,z[i][j],u
        v=z[x][y]
        if known.setdefault(t,v)!=v:return False
    return True

def polygon(n,V):
    from algebra import Poly
    from extension import universe, key
    f=Poly({14:[1,-2,-1,1],15:[1,4,-4,-1,1]}[n])
    assert f.factor()[1]==[(f,1)]
    t=Poly([0,1])
    z=[Poly([2]),t]
    while len(z)<=n:
        z.append((t*z[-1]-z[-2])%f)
    assert z[n]==2 and all(z[i]==z[n-i] for i in range(n))
    chords=[2-v for v in z]
    L=chords[1:8]
    assert len(set(map(key,L)))==7
    D=[[chords[(i-j)%n] for i in V] for j in V]
    C=universe(D,L,f,8)
    missing=[ [chords[(i-j)%n] for i in V] for j in range(n) if j not in V ]
    if n==15:missing.append([Poly([1])]*12)
    assert len(C)==len(missing) and all(row in C for row in missing)
    return len(C)

def run():
    words=list(cycle_words(11))
    assert len(words)==6
    assert all(w.count("B")<=2 or w=='AAAAABAAABB' for w in words)
    cases={14:[i for i in range(14) if i%7!=1],15:[i for i in range(15) if i%5!=1]}
    extra=Counter()
    survivors=[]
    total=0
    for t,m in representatives():
        total+=m
        extra[t[-1][1].bit_count()]+=1
        z=table(t)
        if not congruent(z):continue
        check_all_sevens(z)
        for n,V in cases.items():
            if all(min((V[i]-V[j])%n,(V[j]-V[i])%n)==z[i][j] for i,j in combinations(range(12),2)):
                survivors.append([n,t,polygon(n,V)])
                break
        else:raise AssertionError(("Unexpected matching pattern",t))
    assert total==count(1,0,0,0)==1276466
    assert sum(extra.values())==53997
    assert sorted(x[0] for x in survivors)==[14,15]
    return dict(words=words,labelled=total,orbits_by_extra=[extra[i] for i in range(7)],survivors=survivors)

if __name__=='__main__':
    if not __debug__:raise SystemExit("Run without -O")
    print(run())

