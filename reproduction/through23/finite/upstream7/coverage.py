"""Exact seven-point eliminations missing from Amit--Claude's lookup table."""
from pathlib import Path
from collections import Counter
import gzip, hashlib, json, sys, time
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT / "proof18"))
from algebra import pats, reduce_space, minor_space, cubic_lifts, is_valid

def write_L7_words(target):
    rows=["".join(map(str,p)) for p in pats()]
    target.write_bytes(("\n".join(rows)+"\n").encode("ascii"))

def audit(folder):
    six=Counter(1+int(max(w)) for w in (folder/"survivors6.txt").read_text().splitlines())
    assert six=={3:5,4:59,5:1367,6:27202}
    print("Retained six-point words by number of colors",dict(six),flush=True)
    inside={int(x) for x in (folder/"inside7.txt").read_text().splitlines()}
    assert inside.issubset(range(4667))
    data=json.loads(gzip.decompress((ROOT/"proof18"/"cases.json.gz").read_bytes()))
    viable={i for i,r in enumerate(data["dimensions"]) if r}
    assert len(viable)==1932
    print("Inside L7",len(inside),"viable via previous check",len(viable),
          "missing",sorted(viable-inside),flush=True)
    assert viable<=inside
    words=(folder/"outside7.txt").read_text().splitlines()
    print("Outside L7",len(words),flush=True)
    t=time.monotonic()
    dimensions=Counter()
    survivors=[]
    for j,w in enumerate(words):
        if j and j%500==0:
            print(j,"dimensions",dict(dimensions),"seconds",round(time.monotonic()-t,1),flush=True)
        assert len(w)==21
        p=tuple(map(int,w))
        assert 0<=max(p)<=5 and set(p)==set(range(max(p)+1))
        N=reduce_space(p,minor_space(p))
        dimensions[N.ncols()]+=1
        if not N.ncols():continue
        sol=cubic_lifts(p,N)
        if sol is None or sol is False or any(is_valid(p,f,X) for f,X in sol):
            survivors.append(w)
            print("Unresolved",w,flush=True)
    print("Dimensions",dict(dimensions),"unresolved",len(survivors))
    assert not survivors
    print("Complete coverage for all no-three-collinear realizations.",flush=True)

if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O")
    audit(Path(sys.argv[1]))
