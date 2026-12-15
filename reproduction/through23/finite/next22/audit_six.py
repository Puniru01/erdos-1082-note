"""Reverse checks using the complete independent three-anchor point generator."""
from continue_six import *
from collections import Counter

def check_one(j,cap=1):
    p,r=seeds()[j]
    W=read_rows(j)
    upper={c for c,M in W}
    checked=Counter()
    seen=set()
    for c,M in W:
        F=components(6,p,M)
        if F is None:continue
        for f,L in F:
            token=json.dumps(A.serialize(f,L))
            if token in seen:continue
            seen.add(token)
            D=valid(6,p,f,L)
            if D is None:continue
            checked["fields"]+=1
            C=universe(D,L,f,7,True)
            V=universe(D,L,f,7,False)
            assert len(C)==len(V) and all(d in C for d in V)
            for d in C:
                s=tuple(L.index(x) if x in L else 6 for x in d)
                if 6 not in s:continue
                assert s in upper,(j,s)
                q=one_spoke(D,L,f,s)
                assert q==d
                checked["spokes"]+=1
            if checked["fields"]>=cap:return checked
    return checked

def main():
    H=Counter();t=time.monotonic()
    for j in map(int,sys.argv[1:]) if len(sys.argv)>1 else range(len(seeds())):
        if not name(j,"json.gz").exists():
            print("pending",j,flush=True)
            break
        H.update(check_one(j))
        H["seeds"]+=1
        if H["seeds"]%50==0:print(j,dict(H),round(time.monotonic()-t,1),flush=True)
    print("final",dict(H),round(time.monotonic()-t,1),flush=True)
if __name__=="__main__":main()
