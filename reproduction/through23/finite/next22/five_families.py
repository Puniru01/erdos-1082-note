"""Specialization for q=5 and a budget of four additional labels."""
from five_axes import *
from small import solve_small
from octagon import regular

def identify(i,D,f,L,old,free):
    if not free:return
    n=7+len(old)
    cap=sum(c for G,c in free)
    assert n+cap==16 and n in (10,11)
    Q=all_distances(D,old,f)
    assert len(unique(Q[a][b] for a,b in combinations(range(n),2)))==5
    regular(i,n,f,Q)
    # These checks rule out free residual slots only after the global
    # exclusion of every mixed old/new spoke at the relevant seeds.
    print("full old polygon",i,n,"free slots",cap,flush=True)

def run(i,p,L):
    D,bad=prep(p,L)
    a,exc,h,groups=generic_axes(D,L,4,True)
    bound,other,active,pairs=sharpen(D,L,groups,a,exc)
    need=9-bound
    assert need>=4
    start=time.monotonic()
    G,records,lookup=collect(p,L,D,bad,groups,9)
    exc.extend(H for H,R,d in G)
    extra=[]
    F=classify_generic(D,L,G,extra)
    S,E=branches(p,L,F,7+need,9)
    extra.extend(E)
    print("pattern",i,"capacity",bound,"generic",len(G),"usable",len(F),"records",len(records),
          "surviving cliques",len(S),"seconds",round(time.monotonic()-start,1),flush=True)
    for _,Q,B in S:
        assert i==583 and len(B)==9
        n=full_palette(Q,B,16,extra)
        print("full palette",len(Q),"generic adds",n,flush=True)
    H=Counter()
    for f,X in eligible(i,p,L,need,9,G,records,lookup,extra,exc,H):
        if H["full"]%10==0:print("checking",i,dict(H),f.degree(),round(time.monotonic()-start,1),flush=True)
        u,old,free=solve_small(p,f,X)
        H["full"]+=1
        identify(i,A.table(p,X),f,X,old,free)
    print("done",i,dict(H),"seconds",round(time.monotonic()-start,1),flush=True)
    return H

def main():
    t=time.monotonic()
    sel=list(map(int,sys.argv[1:]))
    H=Counter()
    n=0
    for i,p,L in families(5):
        if sel and i not in sel:continue
        H.update(run(i,p,L));n+=1
    assert n==len(sel or range(8))
    print("Finished",n,dict(H),"seconds",round(time.monotonic()-t,1),flush=True)
if __name__=="__main__":main()
