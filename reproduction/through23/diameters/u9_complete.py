"""Intersect all retained eight-site tables without any parameter classification."""
from u9_shapes import *
def digits(t):return ''.join(map(str,t))
def final():
    E=list(combinations(range(8),2))
    adj=defaultdict(lambda:defaultdict(set))
    G=defaultdict(set)
    data=[line.split()[0] for line in Path('u9_pairs_kept.txt').read_text('ascii').splitlines()]
    assert len(data)==172
    for line in data:
        assert len(line)==28 and set(line)==set("0123456")
        D=dict(zip(E,map(int,line)))
        p=tuple(D[i,j] for i,j in combinations(range(6),2))
        a,b=[tuple(D[i,j] for i in range(6)) for j in (6,7)]
        assert a!=b
        a,b=sorted((a,b))
        adj[p][a,b].add(D[6,7])
        G[p].update((a,b))
    H=Counter()
    tests=Counter()
    for p,V in G.items():
        J=adj[p]
        for a,b,c in combinations(sorted(V),3):
            rows=(a,b,c)
            for L in product(J.get((a,b),()),J.get((a,c),()),J.get((b,c),())):
                H['triangles']+=1
                d=dict(zip(combinations(range(6),2),p))
                for i in range(6):
                    for j in range(6,9):d[i,j]=rows[j-6][i]
                d.update(zip(combinations(range(6,9),2),L))
                if any(len({d[e] for e in combinations(U,2)})<7 for U in combinations(range(9),7)):
                    continue
                H['all7']+=1
                if any(len({d[e] for e in combinations(U,2)})==6 for U in combinations(range(9),6)):
                    continue # the q=6 branch has been treated separately
                H['no6']+=1
                dist=lambda i,j:d[min(i,j),max(i,j)]
                if any(sum(dist(i,t)==dist(j,t) for t in range(9) if t not in (i,j))>2
                       for i,j in combinations(range(9),2)):continue
                H['witness']+=1
                tests[canon(tuple(d[e] for e in combinations(range(9),2)),9)]+=1
    print('groups',len(G),'counts',H,'orbits',len(tests))
    for p in tests:
        N,tri=gram(p,9)
        print("orbit",digits(p),tests[p],"initial dimension",N.ncols())
        assert sat(N,7,tri).ncols()==0
        H["zero"]+=1
    print('final',H)
    assert len(tests)==1 and H["witness"]==36
if __name__=='__main__':
    if not __debug__:raise SystemExit("Enable assertions")
    final()
