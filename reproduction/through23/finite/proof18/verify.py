"""Recompute the full 12 -> 16 extension theorem from L7.
Run "python -B verify.py" in the same environment as python-flint.
Use --write only to make a *new* certificate at the supplied path.
"""
import argparse, collections, gzip, hashlib, json, time
from itertools import combinations
from pathlib import Path
import flint
from algebra import (Poly, pats, minor_space, reduce_space, cubic_lifts, is_valid,
                     table, cleanbasis, serialize)
from extension import extension_search, universe
import axis
from curves import (polykey, gram_check, sieve, generic_branches, rational,
                    equations, solve_conic)
from cyclo import cyclo, primitive
import seedless

def dump(x):
    return json.dumps(x,sort_keys=True,ensure_ascii=True,separators=(',',':'))

def small(p,f,X):
    """Apply this only after all seeds with five or six lengths are excluded."""
    q=len(X)
    V=range(7)
    D=table(p,X)
    left=[len({c for pair,c in zip(combinations(V,2),p) if j not in pair}) for j in V]
    if q==3:
        assert min(left)==3
        assert not universe(D,X,f,3)
        return [q,left,0]
    assert q==4 and min(left)>=3 and left.count(4)>=5
    A,B,axes=axis.sums_k(D,X,f)
    assert not B
    assert all(len(E)==3 and len({t for e in E for t in e})==6 for E in axes)
    b=axis.sieve(D,X,f,axes)
    assert len(A)+b<5
    return [q,left,len(A),len(B),len(axes),b]

def component(p,f,X,full):
    if not is_valid(p,f,X):return None
    if len(X)<5:
        row=small(p,f,X)
    else:
        row=extension_search(table(p,X),X,f,full=full)
        assert row[2]<=4
    return [serialize(f,X),row]

def curve(i,p,N,full):
    is_cyclo=i in (417,715)
    entries={}
    conic=None
    if is_cyclo:
        L=cyclo(i)
    else:
        L,I=rational(i,p,N)
        if I is not None:
            A,_,G=equations(p,N)
            conic=[A,G,solve_conic(G)]
            # This chart's projective point at infinity cannot occur.
            assert not is_valid(p,Poly([0,1]),I)
    gram_check(p,L)
    generic,bins=sieve(p,L,exhaustive=full)
    kept=[type(L[0])(list(a)) for a,V in bins.items() if len(generic)+len(V)>=5]
    survivors,extra=generic_branches(p,L,generic)
    assert not survivors
    for g in kept+extra:
        if is_cyclo:
            possibilities=primitive(g,L)
        else:
            c,fac=g.factor()
            product=Poly([c])
            for f,e in fac:product*=f**e
            assert product==g
            possibilities=[(f,[x%f for x in L]) for f,e in fac]
        for f,X in possibilities:
            k=(polykey(f),tuple(map(polykey,X)))
            if k not in entries:entries[k]=component(p,f,X,full)
    return dict(conic=conic, generic=len(generic), bins=len(bins),
                selected=len(kept),extra=len(extra),
                cases=sorted([v for v in entries.values() if v is not None],key=dump))

def check(full=True):
    t0=time.monotonic()
    def note(*args):print(*args,'  [%.1f s]'%(time.monotonic()-t0),flush=True)
    note("Python-FLINT",flint.__version__,"all anchors",full)
    out={'seedless':seedless.run()}
    note("No seed",out['seedless'])
    P=pats()
    n=len(P)
    dimensions=[]
    finite={}
    families=[]
    bad=0
    hist=collections.Counter()
    for i,p in enumerate(P):
        if i and i%250==0:note("Patterns",i,"/",n)
        N=reduce_space(p,minor_space(p))
        r=N.ncols()
        dimensions.append(r)
        if not r:continue
        sol=cubic_lifts(p,N)
        assert sol is not False
        if sol is None:
            families.append((i,p,cleanbasis(N)))
            continue
        cases=[]
        for f,X in sol:
            c=component(p,f,X,full)
            if c is None:bad+=1
            else:
                hist[len(X)]+=1
                cases.append(c)
        finite[str(i)]=sorted(cases,key=dump)
    out.update(dimensions=dimensions,rigid=finite)
    assert len(finite)==1887 and len(families)==45
    assert hist=={3:1,4:6,5:114,6:1827} and bad==6
    note("Rigid cases",len(finite),"valid field components",dict(hist),"rejected components",bad)
    curves={}
    for i,p,N in families:
        c=curve(i,p,N,full)
        curves[str(i)]=c
        note("Curve",i,"generic / bins / selected / extra / specialization count",
             c['generic'],c['bins'],c['selected'],c['extra'],len(c['cases']))
    out.update(curves=curves)
    assert sum(c['conic'] is not None for c in curves.values())==39
    for k,cases in [('rigid',finite.values()),('curve',(c['cases'] for c in curves.values()))]:
        H=collections.Counter()
        for group in cases:
            for (f,L),row in group:
                if len(L)<5:continue
                a,b,c=row
                H['components']+=1
                H['sum_degrees']+=len(f)-1
                H['single_max']=max(H['single_max'],a)
                H['sets12']+=b
                H['seeds_reaching12']+=int(b>0)
                H['final_additions_max']=max(H['final_additions_max'],c)
        note(k,dict(H))
        out[k+'_summary']=dict(H)
    note("All cases passed")
    return out

def main():
    if not __debug__:raise SystemExit("Disable -O. This program needs assertions.")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prefix",action="store_true",help="Use only the required prefix of old anchors and all circumcentres.")
    ap.add_argument("--write",type=Path,help="Write a fresh certificate at a nonexistent path.")
    opts=ap.parse_args()
    raw=dump(check(full=not opts.prefix)).encode()
    name=Path(__file__).with_name("cases.json.gz")
    if opts.write:
        with opts.write.open("xb") as f:
            f.write(gzip.compress(raw,compresslevel=9,mtime=0))
        print("Wrote",opts.write)
    else:
        expected=gzip.decompress(name.read_bytes())
        if opts.prefix:
            # Canonical descriptions depend on the anchor choice.
            # Compare the parts whose construction is unchanged.
            short,wide=json.loads(raw),json.loads(expected)
            for k in ('seedless','rigid','dimensions','rigid_summary'):
                assert short[k]==wide[k]
            print("Prefix run passed. Matched the invariant sections.")
        else:
            assert raw==expected
            print("Matched every record of",name.name)
    print("Uncompressed JSON SHA-256",hashlib.sha256(raw).hexdigest())

if __name__=='__main__':main()
