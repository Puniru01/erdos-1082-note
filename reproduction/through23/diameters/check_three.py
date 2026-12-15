"""Slower second verification of the C enumeration. Standard Python only."""
import sys
from check_ranks import search
if not __debug__:raise SystemExit("Enable assertions")
expected=[20,1057,35,1926,56,3234,84,5154,120,7854,165,11539,220,16445,286]
if __name__=="__main__":
    tests=list(map(int,sys.argv[1:])) if len(sys.argv)>1 else [0,*range(11,26)]
    for i in tests:
        levels,_=search(i or 13,not i,3)
        t=expected[i-11] if i else 5201
        print("closed" if i else "arc",i or 13,levels,flush=True)
        assert levels[-1]==t
    print("All requested checks passed.")
