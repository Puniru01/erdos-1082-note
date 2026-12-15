"""Run the four seeded branches from scratch, then the T10 endpoint branch.
Requires prior recomputation of ../proof18 and the six files in ../../diameters.
"""
import argparse, os, subprocess, sys, time
from pathlib import Path
HERE=Path(__file__).resolve().parent

def main():
    if not __debug__:raise SystemExit("Run without -O, -OO or PYTHONOPTIMIZE")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seeded-only",action="store_true",help="Skip the endpoint branch")
    a=ap.parse_args()
    jobs=["extend14.py","curves14.py","small14.py","octagon.py","five14.py"]
    if not a.seeded_only:jobs.append("check_endpoints.py")
    t=time.monotonic()
    for job in jobs:
        print("Starting",job,flush=True)
        with subprocess.Popen([sys.executable,"-B","-u",job],cwd=HERE,stdout=subprocess.PIPE) as proc:
            for line in proc.stdout:print(line.decode("ascii").rstrip(),flush=True)
            if proc.wait():raise SystemExit("Failed "+job)
        print("Completed",job,"elapsed",round(time.monotonic()-t,1),flush=True)
    print("All requested branches passed",jobs,flush=True)
if __name__=="__main__":main()
