"""End-to-end verification for T10 with D=7 and every seven-subset at D=7.
Generate the four input fan exports as in PROOF20_zh.md. Older logs are not read.
"""
from probe_anchor import A,Counter,combinations,multi_assign,rows,analyze,table,minimal,word,sys,time
from direct7 import direct
from collections import defaultdict

def all_seven(D,c):
    n=len(D)
    for V in combinations(range(n),6):
        C={D[i][j] for i,j in combinations(V,2)}|{c[i] for i in V}
        if len(C)<7:return False
    return True

def main():
    if not __debug__:raise SystemExit("Run without -O")
    start=time.monotonic()
    curves=defaultdict(int)
    summary={}
    for n in range(7,11):
        H=Counter();Z=Counter()
        for p,c in rows(n).items():
            s,r,h=analyze(n,p,direct)
            H[s]+=1;Z.update(h)
            if s=="curve":curves[n,c,minimal(n,p)]+=1
        assert sum(H.values())=={7:32,8:85,9:0,10:10}[n]
        print("Endpoint size",n,"statuses",dict(H),"finite count by candidate number",dict(Z),flush=True)
        summary[n]=(dict(H),dict(Z))
    assert len(curves)==9
    seen=[]
    for (n,c,p),count in curves.items():
        print("Pattern",n,c,word(p),"dihedral rows",count,flush=True)
        if n==10:
            assert c
            # Handled by the separate circular T10 proof.
            continue
        remaining=multi_assign(n,p,c,tuple(range(n)))
        D=table(n,p,list(range(7)))
        eligible=[z for z in remaining if all_seven(D,z)]
        print("Full-spoke rows still possible",eligible,flush=True)
        if c:
            # Every extra point must lie on the circle of the endpoints.
            assert not eligible
        else:
            # Distances to three endpoints already determine the extra point.
            assert len(eligible)<10-n
        seen.append([word(p),remaining,eligible])
    assert len(seen)==8
    print("Passed all non-circular T10 cases, elapsed",round(time.monotonic()-start,1),"seconds",flush=True)
    return summary,seen

if __name__=="__main__":main()
