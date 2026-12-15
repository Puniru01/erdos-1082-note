"""Quotient flexible chord patterns also by unordered colors."""
from fans7 import *

def normalize(p):
    m={}
    return tuple(m.setdefault(t,len(m)) for t in p)

def minimal(n,p):
    D=table(n,p,list(range(7)))
    return min(normalize(tuple(D[(a+i*r)%n][(a+j*r)%n] for i,j in combinations(range(n),2)))
             for a in range(n) for r in (1,-1))
def word(p):
    return "".join(str(x+1) for x in p)
def from_log():
    seen={}
    for l in open("direct7.log"):
        if " curve " not in l:continue
        w,c,_,r,_=l.split()
        n={21:7,28:8,45:10}[len(w)]
        p=tuple(int(t)-1 for t in w)
        g=minimal(n,p)
        seen.setdefault((n,int(c),int(r),g),[]).append(w)
    return seen
if __name__=="__main__":
    for (n,c,r,p),L in from_log().items():
        print(n,c,r,word(p),len(L),L[0],flush=True)
        D=table(n,p,list(range(7)))
        print("  ",["".join(str(D[i][(i+h)%n]+1) for i in range(n)) for h in range(1,n//2+1)])
