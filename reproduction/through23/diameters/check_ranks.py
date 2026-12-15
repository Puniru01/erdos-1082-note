"""Exact convex-chord certificates used in the proof. Standard Python 3.
Run with python -B check_ranks.py (assertions must be enabled).
The only geometric tests are two-triangle congruence and forced circles.
"""
from itertools import combinations
from functools import lru_cache

@lru_cache(None)
def shape(a,b,c,d):
    # Interchange the ends of the base, the two apices, or both.
    return min((a,b,c,d),(b,a,d,c),(c,d,a,b),(d,c,b,a))

def search(n,arc=False,slack=2):
    m=n//2
    K=m+slack-1+(n%2)
    z=[[0]*n for _ in range(n)]
    levels=[0]*(n+1)
    certificate=set()
    exceptions=[0]

    # Compare all pairs of chords in each strictly increasing fan.
    below={(i,j):set() for i,j in combinations(range(n),2)}
    above={e:set() for e in below}
    for i in range(n):
        for sign in (-1,1):
            earlier=[]
            for r in range(1,n if arc else m):
                j=i+sign*r
                if arc and not 0<=j<n:break
                e=tuple(sorted((i,j%n)))
                for b in earlier:
                    below[e].add(b)
                    above[b].add(e)
                earlier.append(e)

    @lru_cache(None)
    def quads(i,j):
        # Edge (i,j) completes the quadruples with extremes i,j.
        L=[]
        for u,v in combinations(range(i+1,j),2):
            a,b,c,d=i,u,v,j
            L.extend([(a,b,c,d,1),(b,c,d,a,1),(c,d,a,b,1),(d,a,b,c,1),
                      (a,c,b,d,0),(b,d,a,c,0)])
        return L

    def compatible(i,j,record):
        for a,b,c,d,same in quads(i,j):
            h,k,r,t=z[a][c],z[b][c],z[a][d],z[b][d]
            if same and (h,k)==(r,t):
                return False
            f=(same,z[a][b],shape(h,k,r,t))
            if record.setdefault(f,z[c][d])!=z[c][d]:
                return False
        return True

    def circle():
        # Equal diagonals and one equal pair of opposite sides suffice.
        C=[]
        for a,b,c,d in combinations(range(n),4):
            if z[a][c]==z[b][d] and (z[a][b]==z[c][d] or z[b][c]==z[d][a]):
                s={a,b,c,d}
                while True:
                    for i,r in enumerate(C):
                        if len(s&r)>=3:
                            s.update(C.pop(i))
                            break
                    else:break
                if len(s)==n:return True
                C.append(s)
        return False

    def visit(i,j,D):
        if i<0:
            levels[j+1]+=1
            if j==n-1:
                if not circle():
                    assert n==14 and not arc and slack==3, z
                    # Every exception has equal sides, alternating 2-steps,
                    # alternating ranks 8,9 at step 6, and uses all ranks.
                    assert len({z[i][(i+1)%14] for i in range(14)})==1
                    for q in (2,6):
                        row=[z[i][(i+q)%14] for i in range(14)]
                        assert len(set(row[:2]))==2 and row==row[:2]*7
                    assert set(row)=={8,9}
                    assert set(x for u in z for x in u)==set(range(10))
                    exceptions[0]+=1
                certificate.add(tuple(z[x][y] for x,y in combinations(range(n),2)))
            else:
                visit(j,j+1,D)
            return
        q=j-i if arc else min(j-i,n-(j-i))
        lo,hi=q,q+slack
        if not arc and q==m:lo=hi=K
        if not arc and j==1:lo=hi=1
        for a,b in below[i,j]:
            if z[a][b]:lo=max(lo,z[a][b]+1)
        for a,b in above[i,j]:
            if z[a][b]:hi=min(hi,z[a][b]-1)
        for v in range(lo,hi+1):
            z[i][j]=z[j][i]=v
            E=D.copy()
            if compatible(i,j,E):
                visit(i-1,j,E)
        z[i][j]=z[j][i]=0

    visit(0,1,{})
    assert levels[n]==len(certificate)>0
    assert exceptions[0]==(8 if n==14 and slack==3 and not arc else 0)
    return levels[2:],certificate

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions disabled')
    for n,total in enumerate((293,10,150,15,223,21,315,28,428,36),10):
        levels,_=search(n,n==10)
        print('arc' if n==10 else 'odd' if n%2 else 'even',n,levels,flush=True)
        assert levels[-1]==total
    print('All surviving tables force one circle.')
