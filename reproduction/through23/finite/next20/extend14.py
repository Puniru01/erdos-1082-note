"""Search 7-point six-distance seeds -> 14-point eight-distance tables -> 20 points."""
from extend12 import A, Counter, ROOT, gzip,json,sys,time,combinations
from extension import universe, all_distances, cliques
def seed_records():
    P=A.pats()
    r=json.loads(gzip.decompress((ROOT/"cases.json.gz").read_bytes()))
    assert len(r['rigid'])==1887
    for n,V in r['rigid'].items():
        i=int(n)
        for j,(data,_) in enumerate(V):
            f,L=A.deserialize(data)
            if len(L)==6:yield (i,j),P[i],f,L
def row(p,f,L,full=False):
    assert len(L)==6
    D=A.table(p,L)
    C=universe(D,L,f,8,full)
    H=Counter()
    if len(C)<7:return (len(C),{})
    M=all_distances(D,C,f)
    for S,B in cliques(M,7,14,f,8):
        Z=universe(S,B,f,9,full)
        H[len(B),len(Z)]+=1
        if len(Z)>=6:
            M2=all_distances(S,Z,f)
            assert next(cliques(M2,14,20,f,9),None) is None
    return len(C),H
def main():
    if not __debug__:raise SystemExit("Run without -O")
    t=time.monotonic()
    V=Counter()
    hist=Counter()
    seed=0
    for n,(i,p,f,L) in enumerate(seed_records(),1):
        c,h=row(p,f,L)
        V[c]+=1
        hist.update(h)
        if h:seed+=1
        if n%100==0:print(n,"max C",max(V),"hist",dict(hist),"seconds",round(time.monotonic()-t,1),flush=True)
    print("totals",n,"eligible",seed,"tables",sum(hist.values()),"single",V,"hist",hist,"seconds",round(time.monotonic()-t,1),flush=True)
    assert n==1827 and seed==15 and hist=={(7,0):15}
if __name__=="__main__":main()
