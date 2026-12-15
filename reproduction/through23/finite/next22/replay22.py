"""Replay the three independent local branches of the 22-point computation."""
import argparse, gzip, json, subprocess, sys, time
from pathlib import Path
from hashlib import sha256

if not __debug__:
    raise SystemExit("Assertions are required. Disable -O, -OO and PYTHONOPTIMIZE.")
BASE=Path(__file__).resolve().parent
ROOT=BASE.parent
CASES=ROOT/"proof18"/"cases.json.gz"
SIX=ROOT/"next20"/"six.json.gz"
OUTPUTS=("fixed","six_families","small","five_families","heptagon","audit_small")
SEED_CHECKS={
    "fixed":("Final 1827 ","'check axes': 281","'axis placements': 5445","'notreal': 196"),
    "six_families":("Finished 37 ","'direct': 1106"),
    "small":("Done ","'full': 68"),
    "five_families":("Finished 8 ","'bins': 10897","'full': 61"),
    "heptagon":("final ","'tests': 69"),
    "audit_small":("9 forbidden seven-subsets 54 covered 153",),
}

def command(args,required=()):
    print("+",*args,flush=True)
    start=time.monotonic()
    result=subprocess.run(args,cwd=BASE,check=True,stdout=subprocess.PIPE)
    output=result.stdout.decode("utf-8")
    print(output,end="",flush=True)
    assert "pending " not in output
    for s in required:
        assert s in output,(args,s)
    print("elapsed",round(time.monotonic()-start,2),flush=True)
    return output

def python(name,*args,required=()):
    return command([sys.executable,"-B",name+".py",*args],required)

def pin(path,expected):
    raw=gzip.decompress(path.read_bytes())
    assert sha256(raw).hexdigest()==expected,path
    return json.loads(raw)

def inputs():
    cases=pin(CASES,"800bcea2cf44b28b95bf136baa400aa06c0ff77bc72a6f8ba497b8740f53d8ed")
    assert len(cases["curves"])==45 and len(cases["rigid"])==1887
    six=pin(SIX,"f0938ab9fc99e5a06731487849d8716c834d68996fb92907ae5218fd364bb2e2")
    assert sum(sol is None and max(w)=="5" for w,(r,sol) in six.items())==692
    assert sum(sol is not None and max(w)=="5" for w,(r,sol) in six.items())==12158
    print("verified seed inputs",flush=True)

def seed_check():
    for name in OUTPUTS:
        output=python(name,required=SEED_CHECKS[name])
        if name=="small":
            assert sorted(int(x.split()[1]) for x in output.splitlines() if x.startswith("free "))==[363,761,880,1261,4004]

def endpoint_check(cc):
    python("make_ends","8",*cc)
    python("check_edges","75,85",*cc,required=("7 5 alternate 624 reference 624 matching True",
                                              "8 5 alternate 7793 reference 7793 matching True"))
    python("build_filter","8",*cc)
    python("rank_ends","78","88")
    command([*cc,"tight_spokes.c","-o","tight_spokes.exe"])
    command([*cc,"-DSTRONG","tight_spokes.c","-o","test_tight.exe"])
    python("run_tight","78","88")
    python("continue_ends","7","8",required=("summary 7 ","summary 8 ","'processed': 58","'processed': 563"))
    verify_endpoints()

def verify_endpoints():
    for n,raw,canonical,filtered,flex in [(7,624,42,38,17),(8,7793,1553,273,22)]:
        source=BASE/f"end{n}_8"
        assert sum(s.startswith("table ") for s in source.with_suffix(".txt").read_text().splitlines())==raw
        for suffix,count in [(".orbits",canonical),(".filtered",filtered)]:
            assert len(source.with_suffix(suffix).read_text().splitlines())==count
        assert len(json.loads(source.with_suffix(".flex").read_text()))==flex
        assert json.loads(gzip.decompress((BASE/f"pending_ends{n}.json.gz").read_bytes()))==[]
        print("verified endpoint counts",n,raw,canonical,filtered,flex,flush=True)

def six_check(cc):
    command([*cc,"-DSTRONG","-DEXPORT_ROWS","six_spokes.c","-o","exact_six.exe"])
    python("quick_six")
    python("continue_six")
    python("left_six")
    python("finish_six",*cc,required=("closed all four",))
    python("audit_six",required=("'seeds': 692",))
    verify_six()

def verify_six():
    hashes={k:sha256() for k in ("txt","quick","sixleft")}
    counts={k:0 for k in hashes}
    for j in range(692):
        tag=f"{j:03d}"
        path=BASE/"quick"/(tag+".txt")
        words=set()
        if path.exists():
            raw=path.read_bytes()
            hashes["txt"].update(raw)
            words={line.split()[0] for line in raw.decode().splitlines()}
            assert len(words)==len(raw.splitlines())
            counts["txt"]+=len(words)
        for part in ("quick","sixleft"):
            data=gzip.decompress((BASE/part/(tag+".json.gz")).read_bytes())
            hashes[part].update(data)
            rows=json.loads(data)
            sub={s for s,M in rows}
            assert len(sub)==len(rows) and sub<=words
            assert all(len(s)==6 and min(s)>="0" and max(s)=="6" for s in sub)
            assert all(len(M)==(56 if part=="quick" else 84) and len(M[0])>0 for s,M in rows)
            words=sub
            counts[part]+=len(sub)
    verify_pending()
    for key,h in hashes.items():
        print("verified 692",key,counts[key],h.hexdigest(),flush=True)

def verify_pending():
    files=sorted((BASE/"sixleft").glob("*.pending.gz"))
    assert [p.name for p in files]==[f"{j}.pending.gz" for j in (672,682,683,686)]
    for f in files:
        [(word,M)]=json.loads(gzip.decompress(f.read_bytes()))
        assert len(word)==36 and max(word)=="6"
        assert len(M)==84 and all(len(row)==13 for row in M)
    print("verified four intermediate nine-point tables",flush=True)

def guard():
    # Ensure turning off assertions causes an error before any output file is opened.
    names=OUTPUTS+("make_ends","build_filter","check_edges","rank_ends","run_tight","continue_ends",
                   "quick_six","continue_six","left_six","finish_six","audit_six","audit_minors","replay22",
                   "audit_u9_circle","audit_u9_low","audit_u9_rank")
    for name in names:
        p=subprocess.run([sys.executable,"-B","-O",name+".py"],cwd=BASE,capture_output=True)
        assert p.returncode and not p.stdout and (b"Run without -O" in p.stderr or b"Assertions are required" in p.stderr),(name,p.stderr)
    print("verified disabled-assertion guards",len(names),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=("inputs","guards","seeds","ends","six","minors","verify-ends","verify-six","verify","audits","all"))
    p.add_argument("--compiler",nargs=argparse.REMAINDER,default=["clang","-O3"])
    args=p.parse_args()
    assert args.compiler
    inputs()
    if args.stage in ("guards","verify","all"):guard()
    if args.stage in ("seeds","all"):seed_check()
    if args.stage in ("ends","all"):endpoint_check(args.compiler)
    if args.stage in ("minors","all"):
        python("audit_minors",*args.compiler,required=("exact-rows 2115498","exact-rows 1930680"))
    if args.stage in ("six","all"):six_check(args.compiler)
    if args.stage=="audits":
        python("audit_u9_circle",required=("passed ",))
        python("audit_u9_low",required=("independent U9 low-seed audit OK",))
        python("audit_u9_rank",required=("verified 7 4143","verified 8 2253"))
    if args.stage in ("verify","verify-ends"):verify_endpoints()
    if args.stage in ("verify","verify-six"):verify_six()
    print("finished stage",args.stage,flush=True)
if __name__=="__main__":main()
