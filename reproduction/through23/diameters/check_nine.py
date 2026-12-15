"""The finite part of the 9/10 vertex check with nine allowed distances.
The remaining cases are sent to triad_lift, penta_lift, pentagon9 and circle9.
"""
from fans9_elim import *
from dihedral import root
def check():
    for n in (9,10):
        t=root/f'fans{n}_5.txt'
        lines=t.read_text('ascii').splitlines()
        V=[w.split() for w in lines if w.startswith('table ')]
        assert tuple(map(int,lines[-1].split()))==(n,len(V),sum(w[1]=='0' for w in V))
        assert all(len(w[-1])==n*(n-1)//2 and set(w[-1])<=set('123456789') for w in V)
        P=arrays(n,5)
        assert len(P)=={9:24,10:120}[n]
        count=Counter();exceptions=[]
        for i,(p,c) in enumerate(P.items()):
            assert max(p)<=8
            if c:
                count['circle']+=1
                assert n==10
                continue
            tag,r,L=analyze(n,p)
            count[tag]+=1
            if tag=='curve':
                exceptions.append(i)
                D=table(n,p,list(range(1,10)))
                b=3 if n==9 else 2
                assert all(D[j][k]==D[(j+b)%n][(k+b)%n] for j in range(n) for k in range(n))
                if n==9:
                    assert len(set(p))==9
                else:
                    assert D[1][5]==8 and D[0][4]==7
                    assert D[0][5]==len(set(p))==(9 if i==103 else 8)
            elif tag=='valid':
                assert all(len(x)==1 and x[0]<16-n for deg,x in L)
                for deg,x in L:count['additional',x[0]]+=1
            else:assert tag=='zero'
        assert exceptions==([19,20,21,23] if n==9 else [103,104])
        print(n,len(V),len(P),count,exceptions,flush=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    check()
