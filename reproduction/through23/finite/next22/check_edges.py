"""Compare the independent alternating-order enumeration to the direct exports."""
from make_ends import BASE,SOURCE
import sys,subprocess,time,hashlib
if not __debug__:raise SystemExit("Run without -O")

def read(path):
    rows=[]
    for s in path.read_text().splitlines():
        if s.startswith("table "):rows.append(s)
    assert len(rows)==len(set(rows))
    rows.sort()
    return rows
def one(n,s,args):
    start=time.monotonic()
    root=BASE/f"alternate{n}_{s}"
    exe=root.with_suffix(".exe")
    dest=root.with_suffix(".txt")
    subprocess.run(args+[f"-DN={n}",f"-DS={s}",str(BASE/"audit_edges.c"),"-o",str(exe)],check=True)
    result=subprocess.run([str(exe),str(dest)],capture_output=True,check=True)
    lhs=read(dest)
    if n in (7,8) and s==5:ref=BASE/f"end{n}_8.txt"
    else:ref=SOURCE.parent/f"fans{n}_{s}.txt"
    rhs=read(ref)
    print(n,s,"alternate",len(lhs),"reference",len(rhs),"matching",lhs==rhs,
          hashlib.sha256('\n'.join(lhs).encode()).hexdigest(),
          "seconds",round(time.monotonic()-start,1),flush=True)
    if lhs!=rhs:
        print("extra",sorted(set(lhs)-set(rhs))[:2],"missing",sorted(set(rhs)-set(lhs))[:2])
        raise AssertionError((n,s))
if __name__=="__main__":
    for s in sys.argv[1].split(','):one(int(s[:-1]),int(s[-1]),sys.argv[2:])
