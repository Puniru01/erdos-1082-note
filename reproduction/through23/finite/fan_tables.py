"""Build the finite diameter tables and verify the exceptional rank arrays."""
if not __debug__:raise SystemExit("Run without -O")
from pathlib import Path
from itertools import combinations
from collections import Counter
import sys,subprocess,hashlib,time

expected={
    (11,2):(0,0),(12,2):(8,0),
    (7,4):(77,77),(8,4):(332,190),(9,3):(0,0),(10,3):(66,0),
    (9,4):(2,2),(10,4):(565,2),
    (7,5):(624,624),(8,5):(7793,6393),(9,5):(80,80),(10,5):(3122,88),
    (11,4):(0,0),(12,4):(304,3),(13,4):(70,0),(14,4):(12061,72)
}
levels=[20,1057,35,1926,56,3234,84,5154,120,7854,165,11539,220,16445,286]

def rows(n,w):
    D=[[0]*n for _ in range(n)]
    for (i,j),x in zip(combinations(range(n),2),w,strict=True):
        D[i][j]=D[j][i]=int(x,16)
    return [tuple(D[i][(i+j)%n] for i in range(n)) for j in range(1,n//2+1)]

def cyclic(R,periods):
    n=len(R[0]);assert len(R)==len(periods)
    T=[[int(c) for c in w] for w in periods]
    return any(all(r[i]==s[((a+e*i)-(j if e<0 else 0))%len(s)]
                   for j,(r,s) in enumerate(zip(R,T),1) for i in range(n))
               for a in range(n) for e in (1,-1))

def polygon(w):
    n=12
    Y=[]
    for h in (14,15):
        V=[u for u in range(h) if u%(7 if h==14 else 5)!=1]
        for a in range(n):
            for e in (1,-1):
                T=[V[(a+i*e)%n] for i in range(n)]
                if all(min((i-j)%h,(j-i)%h)==int(c) for (i,j),c in zip(combinations(T,2),w,strict=True)):
                    Y.append(h)
    assert len(set(Y))==1
    return Y[0]

def audit(n,s,data):
    lines=data.decode("ascii").splitlines()
    tables=[line.split()[1:] for line in lines if line.startswith("table ")]
    count,non=expected[n,s]
    assert tuple(map(int,lines[-1].split()))==(n,count,non)
    assert len(tables)==len(set(w for c,w in tables))==count
    assert sum(c=="0" for c,w in tables)==non
    C=Counter()
    for c,w in tables:
        assert c in ("0","1") and len(w)==n*(n-1)//2
        if (n,s)==(12,2):C[polygon(w)]+=1
        if c=="1":continue
        R=rows(n,w)
        if s==4 and n==9:assert cyclic(R,["123","354","675","8"])
        if s==4 and n==10:assert cyclic(R,["12","34","56","78","8"])
        if s==4 and n==12:assert cyclic(R,["1113","2244","3565","6776","8988","9999"])
        if s==4 and n==14:
            assert len(set(R[0]))==1
            for j in (1,5):assert R[j]==R[j][:2]*7 and R[j][0]!=R[j][1]
            assert len(set(w)) in (9,10)
            if len(set(w))==9:assert max(R[5])==10
            C[len(set(w))]+=1
    if n==14:assert C=={9:64,10:8}
    print("fan",n,s,count,"unmerged",non,"model counts",dict(C),
          "table digest",hashlib.sha256("\n".join(sorted("table "+c+" "+w for c,w in tables)).encode()).hexdigest(),flush=True)

def name(n,s):
    if n in (7,8) and s==5:return "finite/next22/end%d_8.txt"%n
    return "diameters/fans%d_%d.txt"%(n,s)

def run(root,cc,companion=True,reference=None,special=False):
    log=root/"fanchecks"
    log.mkdir(exist_ok=True)
    start=time.monotonic()
    def call(n,s,flags):
        exe=log/"fans.exe"
        cmd=[*cc,"-fno-builtin",f"-DN={n}",f"-DS={s}",*flags,str(root/"diameters/fans.c"),"-o",str(exe)]
        subprocess.run(cmd,check=True)
        return subprocess.run([str(exe)],check=True,stdout=subprocess.PIPE).stdout.replace(b"\r\n",b"\n")
    if companion and not special:
        for n in (0,*range(11,26)):
            data=call(n or 13,3,[] if n else ["-DARC"])
            (log/f"slack3_{n}.txt").write_bytes(data)
            assert tuple(map(int,data.splitlines()[-1].split()))==(n or 13,levels[n-11] if n else 5201,8 if n==14 else 0)
            if n==14:
                rr=[line.split()[1:] for line in data.decode("ascii").splitlines() if line.startswith("survivor ")]
                assert len(rr)==8
                for H in rr:
                    # The qth printed line omits the last q wrap-around entries.
                    assert set(H[0])=={"1"} and set("".join(H))==set("123456789")
                    assert all(H[i]==(H[i][:2]*7)[:13-i] and len(set(H[i]))==2 for i in (1,5))
                    assert set(H[5])==set("89")
            print("companion",n,data.splitlines()[-1].decode("ascii"),flush=True)
    for n,s in expected:
        ref=reference/name(n,s) if reference else None
        if special and ref and ref.is_file():
            data=ref.read_bytes()
        else:
            flags=["-DEXPORT"]+([] if n>=13 else ["-DALL7","-DSTRESS"])
            data=call(n,s,flags)
        audit(n,s,data)
        f=root/name(n,s)
        if not f.exists():f.write_bytes(data)
        else:assert f.read_bytes().replace(b"\r\n",b"\n")==data.replace(b"\r\n",b"\n")
        if ref and ref.is_file():assert ref.read_text("ascii").splitlines()==data.decode("ascii").splitlines()
    print("all requested fan checks",round(time.monotonic()-start,1),flush=True)
