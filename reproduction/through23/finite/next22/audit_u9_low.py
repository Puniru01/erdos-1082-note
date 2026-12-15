"""Independent enumeration of the 91 low-colour six-point seeds used in U9.
Read the parent computation's rank-filter outputs, checking all combinatorics.
No calls to the parent's enumerator, C hash, or orbit canonicalization.
"""
if not __debug__:raise SystemExit("Run without -O")
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations as pairs,permutations,product
from pathlib import Path
import gzip,json,hashlib,sys,time
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/d) for d in ("next20","proof18")]
from class6 import gram,sat

U=here.parent.parent/"diameters"
E6=tuple(pairs(range(6),2))
I=range(6);labels=range(7)
allcol=frozenset(labels)

def low():
    data=gzip.decompress((here.parent/"next20"/"six.json.gz").read_bytes())
    assert hashlib.sha256(data).hexdigest()=="f0938ab9fc99e5a06731487849d8716c834d68996fb92907ae5218fd364bb2e2"
    items={w for w,(r,L) in json.loads(data).items() if max(w)<"4" or max(w)=="4" and L is None}
    assert len(items)==91 and items==set((U/"u9_seeds.txt").read_text().splitlines())
    return [tuple(map(int,w)) for w in sorted(items)]

def matrix(p,n=6):
    m=[[-1]*n for _ in range(n)]
    for (i,j),v in zip(pairs(range(n),2),p,strict=True):
        m[i][j]=m[j][i]=v
    return m

def norm(p):
    ren={}
    return tuple(ren.setdefault(c,len(ren)) for c in p)

def sixes(items):
    good=set()
    extensions=defaultdict(set)
    for p in items:
        D=matrix(p)
        for a in permutations(I):
            d=tuple(D[i][j] for i,j in pairs(a,2))
            good.add(norm(d))
            e=norm(tuple(D[i][j] for i,j in pairs(a[:5],2))+tuple(D[i][a[5]] for i in a[:5]))
            extensions[e[:10]].add(e[10:])
    assert len(good)==sum(map(len,extensions.values()))
    return good,extensions

L=7**6
allwords=(1<<L)-1
def blocks(i):
    h=7**i
    A=allwords//((1<<(7*h))-1)*((1<<h)-1)
    return tuple(A<<(j*h) for j in labels)
col=[blocks(i) for i in I]
equal={(i,j):sum(a&b for a,b in zip(col[i],col[j])) for i,j in E6}

def union(bits):
    m=0
    for bit in bits:m|=bit
    return m

@lru_cache(maxsize=None)
def at(sub,c):
    return union(col[i][c] for i in sub)

def cover(sub,T):
    m=allwords
    for c in allcol-set(T):m&=at(sub,c)
    return m

def bits(x):
    # bit positions correspond to the base-7 digits read least significant first
    while x:
        y=x&-x
        k=y.bit_length()-1
        yield tuple(k//(7**i)%7 for i in I)
        x-=y

def sevens(p,X):
    D=matrix(p)
    good=cover(tuple(I),p)
    for i,j in E6:
        w=sum(D[i][t]==D[j][t] for t in I if t!=i and t!=j)
        assert w<=2
        if w==2:good&=~equal[i,j]
    for i in I:
        for a,b,c in pairs([j for j in I if j!=i],3):
            good&=~(col[a][D[i][a]]&col[b][D[i][b]]&col[c][D[i][c]])
    for V in pairs(I,5):
        old=tuple(D[i][j] for i,j in pairs(V,2))
        m=cover(V,old)
        prefix=tuple(dict.fromkeys(old))
        for c in X.get(norm(old),()):
            for new in permutations(allcol-set(prefix),max(0,1+max(c)-len(prefix))):
                rem=prefix+new
                w=good
                for i,v in zip(V,c):w&=col[i][rem[v]]
                m|=w
        good&=m
        if not good:break
    return set(bits(good))

def records(name,n):
    rows=(U/("u9_"+name+".txt")).read_text("ascii").splitlines()
    result=set()
    for s in rows:
        word,z=s.split()
        assert z=="0" and set(word)==set("0123456")
        D=matrix(tuple(map(int,word)),n)
        p=tuple(D[i][j] for i,j in E6)
        W=tuple(sorted(tuple(D[i][j] for i in I) for j in range(6,n)))
        assert len(set(W))==n-6
        m=(D[6][7],) if n==8 else ()
        result.add((p,*W,*m))
    assert len(rows)==len(result)
    return result

def edges(p,V,low):
    D=matrix(p)
    W={e:sum(D[e[0]][k]==D[e[1]][k] for k in I if k not in e) for e in E6}
    B=[(s,tuple(D[i][j] for i,j in pairs(s,2))) for m in (5,4) for s in pairs(I,m)]
    # Keep the edges of the induced 4+2 graph in upper triangle order.
    for x,y in pairs(sorted(V),2):
        if sum(i==j for i,j in zip(x,y))>2:continue
        if any(w+(x[i]==x[j])+(y[i]==y[j])>2 for (i,j),w in W.items()):continue
        allowed=set(labels)
        for i in I:
            for u,v in ((x,y),(y,x)):
                if sum(u[k]==D[i][k] for k in I if k!=i)==2:
                    allowed.discard(v[i])
        for s,old in B:
            if not allowed:break
            miss=allcol-set(old)-{x[i] for i in s}-{y[i] for i in s}
            if not miss:continue
            if len(s)==5:
                allowed=allowed&miss if len(miss)==1 else set()
            elif len(miss)==1:
                allowed&=miss
            else:
                if len(miss)==2:allowed-=miss
                d=tuple(D[i][j] if j<6 else (x if j==6 else y)[i] for i,j in pairs(s+(6,7),2) if i!=6)
                allowed={k for k in allowed if norm(d+(k,)) in low}
        for k in allowed:yield p,x,y,k

def finish(R):
    X=defaultdict(lambda:defaultdict(list))
    for p,x,y,v in R:X[p][x,y].append(v)
    C=Counter()
    for p,A in X.items():
        S=sorted({x for pair in A for x in pair})
        for x,y,z in pairs(S,3):
            for u,v,w in product(A.get((x,y),()),A.get((x,z),()),A.get((y,z),())):
                C["triangles"]+=1
                D=matrix(p)
                D=[row+[x[i],y[i],z[i]] for i,row in enumerate(D)]+[list(x)+[-1,u,v],list(y)+[u,-1,w],list(z)+[v,w,-1]]
                if any(len({D[i][j] for i,j in pairs(V,2)})!=7 for V in pairs(range(9),7)):continue
                C["seven"]+=1
                if any(len({D[i][j] for i,j in pairs(V,2)})==6 for V in pairs(range(9),6)):continue
                C["six"]+=1
                if any(sum(a==b for a,b in zip(D[i],D[j]))>2 for i,j in pairs(range(9),2)):continue
                C["witness"]+=1
                N,tr=gram(tuple(D[i][j] for i,j in pairs(range(9),2)),9)
                assert N.ncols()==7 and sat(N,7,tr).ncols()==0
                C["zero"]+=1
    print("groups",len(X),"triangle verification",dict(C),flush=True)
    assert len(X)==5 and C["triangles"]==2064 and C["zero"]==36

def main():
    start=time.perf_counter()
    items=low()
    L6,X=sixes(items)
    W={(p,x) for p in items for x in sevens(p,X)}
    assert len(W)==24520 and W==records("words",7)
    K=records("kept",7)
    assert len(K)==1948 and K<=W
    print("six patterns",len(items),"ordered",len(L6),"all seven words",len(W),"kept",len(K),round(time.perf_counter()-start,2),flush=True)
    V=defaultdict(set)
    for p,x in K:V[p].add(x)
    M={e for p,S in V.items() for e in edges(p,S,L6)}
    assert len(M)==122469 and M==records("pairs",8)
    R=records("pairs_kept",8)
    assert len(R)==172 and R<=M
    print("all eight words",len(M),"kept",len(R),round(time.perf_counter()-start,2),flush=True)
    finish(R)
    print("independent U9 low-seed audit OK",round(time.perf_counter()-start,2),flush=True)

if __name__=="__main__":main()
