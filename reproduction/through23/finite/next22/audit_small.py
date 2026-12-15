"""Auxiliary checks for color retention, polygon structure, and axis capacities."""
from regular import data,profiles,radius,forbidden
from small import *
from octagon import regular

def main():
    H=Counter();K=Counter();free=[]
    for i,p,L in families(5):
        K[5,"curve"]+=1
        H[5,sum(len({c for e,c in zip(combinations(range(7),2),p) if j not in e})==5 for j in range(7))]+=1
    for (i,j),p,f,L in groups():
        q=len(L)
        K[q,"rigid"]+=1
        H[q,sum(len({c for e,c in zip(combinations(range(7),2),p) if v not in e})==q for v in range(7))]+=1
        D=A.table(p,L)
        old=universe(D,L,f,q,False)
        if q==3:
            assert i==758 and not old
            regular(i,7,f,D)
            continue
        slots=Counter()
        for G in line_groups(D,f):
            a,b=G[0]
            cap=2-sum(D[a][v]==D[b][v] for v in range(7))
            assert cap>=0
            if len(G)>=q-2:slots[len(G)]+=cap
        if len(old)+sum(slots.values())<9:continue
        print("residual",i,q,len(old),dict(slots),flush=True)
        free.append(i)
        Q=all_distances(D,old,f)
        n=len(Q)
        assert len(unique(Q[a][b] for a,b in combinations(range(n),2)))==q
        assert all(len(unique(Q[a][b] for a,b in combinations(V,2)))==q for V in combinations(range(n),7))
        regular(i,n,f,Q)
    assert sorted(free)==[363,761,880,1261,4004]
    assert K=={(5,"curve"):8,(5,"rigid"):114,(4,"rigid"):6,(3,"rigid"):1}
    assert min(k for q,k in H)>=2
    print("counts",dict(K),"retention",dict(H),flush=True)
    for n in (8,9):
        profiles(n);radius(n);forbidden(n)
if __name__=="__main__":main()
