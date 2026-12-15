"""Deduplicate cyclic label arrays. Rank gaps are immaterial."""
from itertools import combinations
from collections import Counter
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
def code(n,p):
    m={}
    for (i,j),x in zip(combinations(range(n),2),p):m[i,j]=m[j,i]=x
    return min(tuple(m[(a+i*t)%n,(a+j*t)%n] for i,j in combinations(range(n),2))
               for t in (1,-1) for a in range(n))
def arrays(n,s):
    seen={}
    for line in (root/f'fans{n}_{s}.txt').read_text('ascii').splitlines():
        if not line.startswith('table '):continue
        _,c,v=line.split()
        w=sorted(set(v))
        p=tuple(w.index(x) for x in v)
        a=code(n,p)
        if a in seen:assert seen[a]==int(c)
        seen[a]=int(c)
    return seen
def view(n,p):
    m={}
    for (i,j),x in zip(combinations(range(n),2),p):m[i,j]=m[j,i]=x+1
    return ' '.join(''.join('%X'%m[i,(i+r)%n] for i in range(n)) for r in range(1,(n+1)//2))
if __name__=='__main__':
    n,s=map(int,sys.argv[1:3])
    seen=arrays(n,s)
    print(len(seen), Counter((len(set(a)),b) for a,b in seen.items()))
    for a,b in seen.items():
        if b:continue
        print(view(n,a))
