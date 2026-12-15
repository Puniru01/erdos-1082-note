"""Reproduce the finite n<=23 proof in a new self-contained working directory.
No network, external catalogue, or existing intermediate result is needed.
See NAVIGATION_zh.md for the exact scope of each command.
"""
if not __debug__:raise SystemExit("Assertions must be enabled. Remove -O, -OO and PYTHONOPTIMIZE.")
import argparse,hashlib,os,platform,shutil,subprocess,sys,time,uuid,gzip
from pathlib import Path
import fan_tables

HERE=Path(__file__).resolve().parent
PARENT=HERE.parent
D="diameters"
A="finite/upstream7"
B="finite/proof18"
C="finite/next20"
E="finite/next22"
SCRIPT={
    D:"field_checks check_three check_ranks heptagon_pair orbit_extension pentagon_pair dihedral check_nine fans9_elim triad_lift angle_rank circle9 pentagon9 double5 penta_lift u9 u9_circle u9_end6 u9_rigid5 u9_seed_words u9_shapes u9_complete",
    A:"run coverage saturate",
    B:"algebra axis curves cyclo extension seedless verify audit_coordinates audit_curves",
    C:"anchor7 audit_fans below18 check_endpoints class6 classify12 curves14 direct7 extend12 extend14 fans7 five14 flex7 line_extension octagon probe_anchor real replay20 shapes12 small14 solve6",
    E:"audit_minors audit_six audit_small audit_u9_circle audit_u9_low audit_u9_rank axes build_filter check_edges continue_ends continue_six continue_words finish_six five_axes five_families fixed generic heptagon last_triangles left_six make_ends moments post_six probe_word projection quick_six rank_ends regular replay22 run_spokes run_tight six_candidates six_families small"
}
STATIC={
    D:"fans.c u9_filter.c",
    A:"generate.c filter61.c lift7.c",
    B:"L7.json cases.json.gz",
    C:"six.json.gz",
    E:"audit_edges.c audit_minors.c tight_spokes.c six_spokes.c strong.h",
}
def sources():
    for f in SCRIPT:
        for name in SCRIPT[f].split():yield f+"/"+name+".py"
        for name in STATIC[f].split():yield f+"/"+name

def verify_sources():
    source_manifest=HERE/"SOURCES.sha256"
    checks={}
    for line in source_manifest.read_text("ascii").splitlines():
        digest,f=line.split("  ",1)
        assert f not in checks and len(digest)==64
        checks[f]=digest
    assert set(checks)==set(sources())|{"finite/fan_tables.py","finite/replay.py"}
    for f,d in checks.items():
        path=PARENT/f
        assert hashlib.sha256(path.read_bytes()).hexdigest()==d,path
    for file,d in ((B+"/cases.json.gz","800bcea2cf44b28b95bf136baa400aa06c0ff77bc72a6f8ba497b8740f53d8ed"),
                   (C+"/six.json.gz","f0938ab9fc99e5a06731487849d8716c834d68996fb92907ae5218fd364bb2e2")):
        assert hashlib.sha256(gzip.decompress((PARENT/file).read_bytes())).hexdigest()==d
    print("Verified",len(checks),"source and reference files",flush=True)

def copy(root):
    root.mkdir(parents=True,exist_ok=False)
    for name in sources():
        path=root/name
        path.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(PARENT/name,path)
    print("Working copy",root,flush=True)

def command(root,folder,argv,output=None):
    t=time.monotonic()
    args=list(map(str,argv))
    print("+",folder,*args,flush=True)
    if output:
        with (root/folder/output).open("xb") as f:subprocess.run(args,cwd=root/folder,check=True,stdout=f)
    else:subprocess.run(args,cwd=root/folder,check=True)
    print("Elapsed",round(time.monotonic()-t,2),flush=True)

def run(root,stage,compiler,lean):
    def py(where,name,*args):
        command(root,where,[sys.executable,"-B","-u",name+".py",*args])
    def exe(name,*args):
        command(root,D,[root/D/(name+".exe"),*args])
    def compile_c(name,source,*defs):
        command(root,D,[*compiler,"-fno-builtin",*defs,source,"-o",name+".exe"])
    def includes(*m):return stage=="all" or stage in m
    if includes("upstream"):
        opts=["--lean",lean] if lean else ["--cc",compiler[0]]
        py(A,"run",*opts,"--work","witnesses")
        py(B,"verify")
        py(C,"solve6","../upstream7/witnesses/survivors6.txt")
        py(B,"audit_coordinates")
        py(B,"audit_curves")
    if includes("small"):
        py(C,"below18")
        py(C,"shapes12")
        py(C,"extend12",10)
    if includes("fans","outer","twenty","u9","inputs","cross"):
        py(D,"field_checks")
        fan_tables.run(root,compiler,companion=includes("fans"),reference=PARENT,
                       special=stage in ("inputs","outer","twenty","u9","cross"))
    if includes("outer"):
        py(D,"orbit_extension")
        py(D,"pentagon_pair")
        py(D,"heptagon_pair")
        py(D,"heptagon_pair","hexagon")
        py(D,"check_nine")
        py(D,"triad_lift",19,20,21,23)
        py(D,"circle9")
        py(D,"pentagon9",7,8)
        py(D,"penta_lift")
    if includes("twenty"):
        py(C,"replay20")
        py(C,"audit_fans")
    if includes("twentytwo"):
        py(E,"replay22","all","--compiler",*compiler)
    if includes("u9"):
        py(D,"u9_end6")
        py(D,"u9_circle")
        py(D,"u9")
        py(D,"u9_rigid5")
    if includes("u9","low"):
        py(D,"u9_seed_words")
        compile_c("emit","u9_filter.c","-DEMIT")
        exe("emit")
        if not (root/E/"endfilter.c").exists():
            # Import only the generator, without starting its CLI.
            command(root,E,[sys.executable,"-B","-c","import build_filter"])
        compile_c("rank","../finite/next22/endfilter.c")
        exe("rank","u9_words.txt","u9_kept.txt",7)
        py(D,"u9_shapes",-7)
        compile_c("pair","u9_filter.c","-DUSEREAD","-DEMITPAIR")
        exe("pair","u9_all.txt","u9_pairs.txt")
        exe("rank","u9_pairs.txt","u9_pairs_kept.txt",8)
        py(D,"u9_complete")
        py(E,"replay22","audits")
    if includes("cross"):
        py(E,"check_edges","74,84,93,103,94,104,95,105",*compiler)
    print("Completed",stage,flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=("all","verify","inputs","upstream","small","fans","outer","twenty","twentytwo","u9","low","cross"))
    p.add_argument("--work",type=Path,help="New directory, preserved after run")
    opt=p.add_mutually_exclusive_group()
    opt.add_argument("--cc",default="clang")
    opt.add_argument("--lean",type=Path,help="Windows Lean folder containing bin/clang.exe")
    opts=p.parse_args()
    verify_sources()
    if opts.stage=="verify":return
    import flint
    print("Python",sys.version,platform.platform(),"python-flint",flint.__version__,flush=True)
    cc=[opts.cc,"-O3"]
    if opts.lean:
        assert os.name=="nt"
        opts.lean=opts.lean.resolve()
        cc=[str(opts.lean/"bin/clang.exe"),"--sysroot="+str(opts.lean),"-DNO_SYSTEM_HEADERS","-O3"]
    root=(opts.work or (HERE/("reproduction_"+uuid.uuid4().hex))).resolve()
    copy(root)
    # Relative PYTHONPATH must still resolve after changing directories.
    fields=os.environ.get("PYTHONPATH","").split(os.pathsep)
    os.environ["PYTHONPATH"]=os.pathsep.join(str(Path(s).resolve()) for s in fields if s)
    os.environ["PYTHONIOENCODING"]="utf-8"
    command(root,D,[cc[0],"--version"])
    run(root,opts.stage,cc,opts.lean)

if __name__=="__main__":main()
