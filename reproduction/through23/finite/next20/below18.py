"""Small-order complements to the 12-point classification."""
from extend12 import A, fields, universe, Counter, ROOT, gzip,json,combinations,sys
def main():
    if not __debug__:raise SystemExit("Run without -O")
    r=json.loads(gzip.decompress((ROOT/"cases.json.gz").read_bytes()))
    assert len(r["curves"])==45
    P=A.pats()
    assert all(max(P[int(i)])>=4 for i in r["curves"])
    h=Counter()
    for i,V in r["rigid"].items():
        p=P[int(i)]
        if max(p)>3:continue
        for item,_ in V:
            f,L=A.deserialize(item)
            D=A.table(p,L)
            q=len(L)
            for k in range(q,5):
                C=universe(D,L,f,k,True)
                print(i,"core",q,"budget",k,"candidate count",len(C))
                assert 7+len(C)<=2*k+1
                h[k]+=1
    assert h=={3:1,4:7}
    w=Counter()
    for key,f,D,L in fields():
        assert len(L)>=6
        w[len(L)]+=1
    assert sum(w.values())==647
    print("Twelve-point palette sizes",dict(w))
if __name__=="__main__":main()
