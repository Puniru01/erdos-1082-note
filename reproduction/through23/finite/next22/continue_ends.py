"""Close flexible diameter-endpoint configurations at 12 points, D<=8."""
from continue_words import *
from run_tight import path as word_path

def read_words(n,j,q,strong=False):
    src=word_path(n,8,j,q).with_suffix(".out")
    if strong:
        dest=src.with_suffix(".strong")
        inp=artifact(n,8,j,q).with_suffix(".in")
        result=execute([str(BASE/"test_tight.exe"),str(inp),str(dest)],check=True,capture_output=True)
        assert set(dest.read_bytes().splitlines())<=set(src.read_bytes().splitlines())
        src=dest
    p,c,info=rows(n,8)[j]
    W=[tuple(map(int,line.split()[0])) for line in src.read_text().splitlines()]
    return [s for s in W if max(max(s),max(p))+1==q]

def upper(n,j,strong):
    p,c,info=rows(n,8)[j]
    q=max(p)+1
    W=[]
    for u in range(q,9):
        S=read_words(n,j,u)
        if strong and len(S)>=50:S=read_words(n,j,u,True)
        W.extend(S)
    assert len(W)==len(set(W))
    C=len({v[:3] for v in W})
    return W,C

def analyze_one(n,j):
    p,circ,info=rows(n,8)[j]
    d=diameter(n,p)
    W,h=upper(n,j,False)
    H=Counter()
    H["initial"]=len(W)
    if n+h<12:return H,[]
    W,h=upper(n,j,True)
    H["strong"]=len(W)
    if n+h<12:return H,[]
    N=old_matrix(n,p)
    unresolved=[]
    for c in W:
        a,M=append_space(n,p,N,c)
        H["processed"]+=1
        F=components(n+1,a,M)
        if F is None:
            unresolved.append((c,M))
            continue
        for f,L in F:verify_table(n+1,a,f,L,H,d)
    H["flexible"]=len(unresolved)
    if len({s[:3] for s,M in unresolved})+n<12:return H,[]
    return H,unresolved

def main():
    start=time.monotonic()
    for n in map(int,sys.argv[1:] or (7,8)):
        total=Counter()
        unresolved=[]
        for j,(p,c,info) in enumerate(rows(n,8)):
            H,V=analyze_one(n,j)
            total.update(H)
            if V:unresolved.append([j,[[word(s),[[int(z) for z in row] for row in M.tolist()]] for s,M in V]])
            print(n,j,len(V),dict(H),round(time.monotonic()-start,1),flush=True)
        data=json.dumps(unresolved,separators=(',',':')).encode()
        dest=BASE/f"pending_ends{n}.json.gz"
        if dest.exists():assert gzip.decompress(dest.read_bytes())==data
        else:
            with dest.open("xb") as out:out.write(gzip.compress(data,compresslevel=6,mtime=0))
        print("summary",n,dict(total),"unresolved",[a for a,b in unresolved],flush=True)
if __name__=="__main__":main()
