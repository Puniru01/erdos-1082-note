"""Extend any rigid seven-distance nine-point table through 12 and 16 to 22.
Also covers all rigid six-point seeds using 6 distances, regardless of diameter.
"""
from fans9_elim import *
from solve6 import table as six_table,valid as six_valid
from class6 import gzip,json
from extension import unique,key
from hashlib import sha256
from functools import lru_cache

def six():
    raw=gzip.decompress((base/'next20'/'six.json.gz').read_bytes())
    assert sha256(raw).hexdigest()=='f0938ab9fc99e5a06731487849d8716c834d68996fb92907ae5218fd364bb2e2'
    for w,(r,L) in json.loads(raw).items():
        p=tuple(map(int,w))
        yield w,p,L

def all_seven(D,B):
    assert len(B)==7
    # every deletion of two vertices preserves all seven labels
    for i,j in combinations(range(9),2):
        if len({key(D[a][b]) for a,b in combinations(range(9),2) if a not in (i,j) and b not in (i,j)})!=7:
            return False
    return True

def concyclic(D,f):
    # Take vertex 0 as origin and express the remaining points in the
    # basis 01,02. On their circle |p|^2 = u|01|^2 + v|02|^2.
    U,V,Z=D[0][1],D[0][2],D[1][2]
    W=U+V-Z
    H=4*U*V-W*W
    for i in range(3,len(D)):
        a=D[0][i]
        S=U+a-D[1][i]
        T=V+a-D[2][i]
        if (a*H-U*(2*V*S-W*T)-V*(2*U*T-W*S))%f:return False
    return True

def lift(D,B,f,C):
    n=len(D)
    assert n in (9,12,16)
    target,limit={9:(12,8),12:(16,9),16:(22,10)}[n]
    if n==9:
        if not all_seven(D,B):return
        if concyclic(D,f):
            C["circle"]+=1  # separate Kneser and angular calculation in U9_zh.md
            return
    C[n]+=1
    X=universe(D,B,f,limit,False)
    if n+len(X)<target:return
    C['sizes',n]+=1
    M=all_distances(D,X,f)
    for Q,R in cliques(M,n,target,f,limit):
        assert target<22,(D,B,f)
        lift(Q,R,f,C)

def rigid(p,f,L,C):
    assert len(L)==6 and six_valid(p,f,L)
    D=six_table(p,L)
    X=[d for d in universe(D,L,f,7,False) if any(a not in L for a in d)]
    if len(X)<3:return
    C['adds']+=1
    M=all_distances(D,X,f)
    for Q,R in cliques(M,6,9,f,7):
        C['nine']+=1
        lift(Q,R,f,C)

def main(start=0,end=None):
    t=time.monotonic()
    R=Counter()
    Z=[(w,p,L) for w,p,L in six() if L and max(p)==5]
    assert len(Z)==12158
    for j,(w,p,L) in enumerate(Z[start:end],start):
        R['patterns']+=1
        for data in L:
            f,b=A.deserialize(data)
            R['fields']+=1
            rigid(p,f,b,R)
        if j%500==0:print(j,R,round(time.monotonic()-t,1),flush=True)
    print('Final',start,end,R,round(time.monotonic()-t,1),flush=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    main(*map(int,sys.argv[1:]))
