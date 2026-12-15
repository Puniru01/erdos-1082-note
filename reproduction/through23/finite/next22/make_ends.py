"""Generate diameter endpoints for every-seven >=7, then erase the ordering of labels."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import subprocess,time,os,sys,hashlib
if not __debug__:raise SystemExit("Run without -O")
BASE=Path(__file__).resolve().parent
SOURCE=BASE.parents[1]/"diameters"/"fans.c"
def table(n,p,L):
    D=[[L[0]-L[0] for i in range(n)] for j in range(n)]
    for (i,j),c in zip(combinations(range(n),2),p):D[i][j]=D[j][i]=L[c]
    return D

def maps(n):
    E=list(combinations(range(n),2))
    return [tuple(E.index(tuple(sorted(((r+s*i)%n,(r+s*j)%n)))) for i,j in E)
            for r in range(n) for s in (1,-1)]

def relabel(p):
    seen={}
    return ''.join(str(seen.setdefault(c,len(seen))) for c in p)

def main(n,k,compiler):
    s=k-3
    assert n in (7,8) and k in (8,9)
    root=BASE/f"end{n}_{k}"
    print("start",n,k,flush=True)
    t=time.monotonic()
    output=root.with_suffix(".txt")
    if not output.exists():
        exe=root.with_suffix(".exe")
        cmd=compiler+[f"-DN={n}",f"-DS={s}","-DEXPORT","-DALL7","-DSTRESS",str(SOURCE),"-o",str(exe)]
        subprocess.run(cmd,check=True)
        with output.with_suffix(".tmp").open("xb") as out:
            subprocess.run([str(exe)],stdout=out,check=True)
        output.with_suffix(".tmp").rename(output)
    print("compiled",n,k,output.stat().st_size,"bytes",round(time.monotonic()-t,1),flush=True)
    pi=maps(n)
    seen={}
    rows=Counter()
    with output.open() as f:
        for line in f:
            if not line.startswith("table "):continue
            _,c,p=line.split()
            assert n*(n-1)==2*len(p)
            assert len(set(p))>=7 and min(p)=='1' and max(p)==str(k)
            rows[len(set(p)),int(c)]+=1
            w=min(relabel(p[j] for j in z) for z in pi)
            if w in seen:assert seen[w]==c
            else:seen[w]=c
    dest=root.with_suffix(".orbits")
    raw=''.join(w+' '+c+'\n' for w,c in sorted(seen.items())).encode()
    if dest.exists():assert dest.read_bytes()==raw
    else:dest.write_bytes(raw)
    hist=Counter((len(set(w)),int(c)) for w,c in seen.items())
    print("done",n,k,dict(rows),dict(hist),hashlib.sha256(raw).hexdigest(),round(time.monotonic()-t,1),flush=True)
if __name__=="__main__":
    for ck in sys.argv[1]:
        for n in (7,8):main(n,int(ck),sys.argv[2:])
