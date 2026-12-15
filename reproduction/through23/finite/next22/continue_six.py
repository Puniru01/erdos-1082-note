"""Resolve surviving seven-point words and their extensions to 9,12,16,22 points."""
from continue_words import *
LEFT=BASE/"sixleft"

def read_rows(j):
    info=json.loads(gzip.decompress(name(j,"json.gz").read_bytes()))
    return [(tuple(map(int,s)),A.Z(M)) for s,M in info]

def test(j):
    p,r=seeds()[j]
    W=read_rows(j)
    hist=Counter()
    hist["upper"]=len(W)
    if len({s[:3] for s,M in W})<3:return hist,[]
    lifted={}
    actual={}
    flex=[]
    for c,M in W:
        key=tuple(M.entries())
        if key not in lifted:lifted[key]=components(6,p,M)
        F=lifted[key]
        if F is not None:
            hist["old finite"]+=1
            for f,L in F:
                a=json.dumps(A.serialize(f,L),separators=(',',':'))
                if a not in actual:actual[a]=valid(6,p,f,L)
                D=actual[a]
                if D is None:continue
                h=one_spoke(D,L,f,c)
                if h is None:continue
                S=all_distances(D,[h],f)
                B=unique(L+h)
                assert len(B)==7
                hist["old compatible"]+=1
                full_chain(S,B,f,hist)
            continue
        hist["old flexible"]+=1
        a,N=append_space(6,p,M,c)
        F=components(7,a,N)
        if F is None:
            flex.append((c,N))
        else:
            hist["full finite"]+=1
            for f,L in F:verify_table(7,a,f,L,hist)
    hist["full flexible"]=len(flex)
    if len({c[:3] for c,M in flex})<3:return hist,[]
    return hist,flex

def save(j,flex):
    data=json.dumps([[''.join(map(str,c)),[[int(v) for v in row] for row in M.tolist()]]
                     for c,M in flex],separators=(',',':')).encode()
    dest=LEFT/f"{j:03d}.json.gz"
    if dest.exists():assert gzip.decompress(dest.read_bytes())==data
    else:
        with dest.open("xb") as out:out.write(gzip.compress(data,compresslevel=6,mtime=0))

def main():
    LEFT.mkdir(exist_ok=True)
    H=Counter();t=time.monotonic()
    for j in map(int,sys.argv[1:]) if len(sys.argv)>1 else range(len(seeds())):
        if not name(j,"json.gz").exists():
            print("pending",j,flush=True)
            break
        h,flex=test(j)
        H.update(h)
        save(j,flex)
        print(j,len(flex),dict(h),round(time.monotonic()-t,1),flush=True)
    print(dict(H),flush=True)

if __name__=="__main__":main()
