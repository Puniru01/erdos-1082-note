"""Reconstruct the required seven-point pattern cover independently.
Usage: python -B run.py [--cc gcc] [--work scratch]
Default work directory is temporary and local. See README_zh.md.
"""
from coverage import write_L7_words, audit
from pathlib import Path
import argparse, subprocess, sys, os, uuid, time, hashlib
HERE=Path(__file__).resolve().parent
hashes={
    "six.txt":"b510a9c5ef3669bbdcd06326524727382b74214f48e02f22e4aa3238beb4f9be",
    "survivors6.txt":"d611a9e165705558ffb99a839bd0bc53876d2c95074e75442e26dae1c4bba923",
    "L7words.txt":"053c8ced8dc921070f60b9c95d6e1b03615ad3bc230d82a70d49d4e6cf0d357a",
    "outside7.txt":"cd3102700acd41989719fcbddefd0430f71ac80a6cf2759116a8995e4ef5fb42",
    "inside7.txt":"f9e8511dddcad6cf2fbe5262857ed7d0d5ccdd274b33a7b39267aa4c8a0d8a4d"
}
def check(path):
    b=path.read_bytes()
    h=hashlib.sha256(b).hexdigest()
    print(path.name,b.count(b"\n"),"lines","SHA-256",h,flush=True)
    assert h==hashes[path.name]
def run(folder,cc,lean):
    t0=time.monotonic()
    end=".exe" if os.name=="nt" else ""
    def command(*args):
        print("Running",*args,flush=True)
        res=subprocess.run(args,check=True,stdout=subprocess.PIPE)
        print(res.stdout.decode("ascii").replace("\r\n","\n").strip(),flush=True)
        print("Elapsed",round(time.monotonic()-t0,1),"seconds",flush=True)
    flags=["-std=c11","-O3","-Wall","-Wextra","-ftrapv"]
    if lean:
        assert os.name=="nt"
        cc=lean/"bin"/"clang.exe"
        flags+=["--sysroot="+str(lean),"-DNO_SYSTEM_HEADERS"]
    command(cc,"--version")
    for src in ("generate","filter61","lift7"):
        command(cc,*flags,HERE/(src+".c"),"-o",folder/(src+end))
    six,survivors,words,outside,inside=[folder/p for p in hashes]
    write_L7_words(words)
    check(words)
    command(folder/("generate"+end),six)
    check(six)
    command(folder/("filter61"+end),six,survivors)
    check(survivors)
    command(folder/("lift7"+end),survivors,words,outside,inside)
    check(outside)
    check(inside)
    audit(folder)
    print("Total",round(time.monotonic()-t0,1),"seconds",flush=True)
def main():
    if not __debug__:raise SystemExit("Run without -O")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cc",default="cc",help="C compiler with __int128 support")
    ap.add_argument("--lean",type=Path,help="Windows LLVM toolchain inside a Lean 4 installation")
    ap.add_argument("--work",type=Path,help="Save scratch files to a new directory")
    a=ap.parse_args()
    if a.work:
        a.work.mkdir(exist_ok=False)
        run(a.work.resolve(),a.cc,a.lean)
    else:
        scratch=HERE/("run_"+uuid.uuid4().hex)
        scratch.mkdir(exist_ok=False)
        run(scratch,a.cc,a.lean)
        for fname in hashes:(scratch/fname).unlink()
        for stem in ("generate","filter61","lift7"):
            (scratch/(stem+(".exe" if os.name=="nt" else ""))).unlink()
        scratch.rmdir()
if __name__=="__main__":main()
