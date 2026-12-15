"""Check the remaining nine-point words independently of their six-point roots."""
from left_six import *
from itertools import permutations
from collections import defaultdict

def rows9():
    for path in sorted(LEFT.glob("*.pending.gz")):
        for p,U in json.loads(gzip.decompress(path.read_bytes())):
            yield path.name,tuple(map(int,p)),A.Z(U)

def sixclass(D,T,db):
    q=len({D[i][j] for i,j in combinations(T,2)})
    if q==7:return "seven"
    for V in permutations(T):
        k={}
        w=''.join(str(k.setdefault(D[i][j],len(k))) for i,j in combinations(V,2))
        if w in db:
            r,F=db[w]
            return q,"flex" if F is None else "fixed",w
    return q,"none"

def inspect():
    db=json.loads(gzip.decompress(CATALOG.read_bytes()))
    for s,p,U in rows9():
        D=table(9,p,list(range(7)))
        C=Counter(sixclass(D,T,db) for T in combinations(range(9),6))
        print(s,C,flush=True)
        print("rows",U.tolist()[:7],flush=True)
if __name__=="__main__":inspect()
