"""Test every 12-point seven-distance table with an enlarged palette."""
from pathlib import Path
import gzip,json,sys,time
from collections import Counter
from itertools import combinations
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'proof18'))
import algebra as A
from extension import universe, all_distances, cliques
ROOT=Path(__file__).resolve().parent.parent/"proof18"
def fields():
    record=json.loads(gzip.decompress((ROOT/"cases.json.gz").read_bytes()))
    P=A.pats()
    for category in ('rigid','curves'):
        for n,v in record[category].items():
            i=int(n)
            for j,(solution,row) in enumerate(v if category=="rigid" else v['cases']):
                f,L=A.deserialize(solution)
                if len(L)>=5 and row[1]:
                    D=A.table(P[i],L)
                    C=universe(D,L,f,7,False)
                    assert len(C)==row[0]
                    S=list(cliques(all_distances(D,C,f),7,12,f,7))
                    assert len(S)==row[1]
                    for k,(Q,B) in enumerate(S):
                        yield (category,i,j,k),f,Q,B
    for n,t in [(14,7),(15,5)]:
        f=A.Poly({14:[1,-2,-1,1],15:[1,4,-4,-1,1]}[n])
        V=[i for i in range(n) if i%t!=1]
        s=A.Poly([0,1])
        z=[A.Poly([2]),s]
        while len(z)<=n:z.append((s*z[-1]-z[-2])%f)
        U=[2-v for v in z]
        Q=[[U[(i-j)%n] for i in V] for j in V]
        yield ('polygon',n),f,Q,U[1:8]
def main():
    if not __debug__:raise SystemExit("Run without -O")
    limit=int(sys.argv[1]) if len(sys.argv)>1 else 9
    assert 8<=limit<=10
    print("distance limit",limit,flush=True)
    t=time.monotonic()
    g=Counter()
    for j,(key,f,Q,B) in enumerate(fields()):
        C=universe(Q,B,f,limit,False)
        w=len(C)
        if w>4:
            M=all_distances(Q,C,f)
            while w>4:
                E=next(cliques(M,12,12+w,f,limit),None)
                if E is not None:break
                w-=1
        if w>4:print('above 16',key,len(C),w,flush=True)
        g[len(B),len(C),w]+=1
        if j%50==49:print(j+1,dict(g),"%.1fs"%(time.monotonic()-t),flush=True)
    print(sum(g.values()),dict(g),"%.1fs"%(time.monotonic()-t))
    assert sum(g.values())==647
    assert all(x<=4 and w<=4 for b,x,w in g)
    if limit==10:
        assert g=={(7,2,2):316,(6,2,2):84,(7,0,0):152,(6,0,0):38,(7,4,4):57}
if __name__=="__main__":main()
