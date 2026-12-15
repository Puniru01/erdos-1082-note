"""Control generic extensions by three anchors, two bisectors, or a bisector and a squared-distance difference."""
from axes import *
from fixed import fixed,solve,report
from curves import prep,roots,split,area,compact,partitions,descriptions
from curves14 import branches
from itertools import chain
from functools import lru_cache

def describe(D,L,groups,b,sharp=True):
    q=len(L);V=range(7)
    # The third argument sets the anchor prefix length to seven; the color
    # budget is applied independently below.
    for (i,j,k,spec),E,H,old,R in descriptions(D,L,q+2,True):
        yield ("tri",i,j,k,spec),E,H,old,R
    U,W=D[0][1],D[0][2]
    Z=U+W-D[1][2]
    P=[D[0][j]+U-D[1][j] for j in V]
    Q=[D[0][j]+W-D[2][j] for j in V]
    def wire(e,h,diff=0):
        a,b0,c=normal(D,e)
        x,y,z=normal(D,h,diff)
        det=a*y-b0*x
        if not det:return None
        m,n=c*y-b0*z,a*z-c*x
        H=det*det
        r=U*m*m+W*n*n+Z*m*n
        R=[r+H*D[0][j]-det*(m*P[j]+n*Q[j]) for j in V]
        if not all(R):return None
        assert R[e[0]]==R[e[1]] and R[h[0]]-R[h[1]]==diff*H
        return H,[w*H for w in L],R
    for i,j in combinations(range(len(groups)),2):
        e,h=groups[i][0],groups[j][0]
        if set(e)&set(h):continue
        v=wire(e,h)
        if v:yield ("inter",i,j),L[0]*0,*v
    if not sharp:return
    for g,G in enumerate(groups):
        if len(G)!=5-b:continue
        e=G[0]
        left=[i for i in V if all(i not in pair for pair in G)]
        for h in combinations(left,2):
            for i,j in product(range(q),repeat=2):
                v=wire(e,h,L[i]-L[j])
                if not v:continue
                H,B,R=v
                E=R[h[0]]-B[i]
                if E and E.degree()<=0:continue
                yield ("line",g,h,i,j),E,H,B,R

def simple_probe(i,p,L,k=9,target=16):
    q=len(L);b=k-q
    D=A.table(p,L)
    t=time.monotonic()
    a,exc,h,groups=generic_axes(D,L,b,True)
    G={}
    sizes=Counter()
    for desc,E,H,B,R in describe(D,L,groups,b):
        if E:continue
        colors=B[:]
        for x in R:
            if x not in colors:colors.append(x)
        if len(colors)>k:continue
        if not all(area(R[u],R[v],H*D[u][v]) for u,v in combinations(range(7),2)):continue
        m=compact(R,H)
        if m not in G:
            sizes[len(colors)-q]+=1
            G[m]=(H,R,desc)
    need=target-7-a
    S,W=branches(p,L,list(G.values()),7+max(1,need),k)
    j=need
    while S and j<=target-7:
        j+=1
        S0,W0=branches(p,L,list(G.values()),7+j,k)
        if S0:S=S0
        else:break
    print("pattern",i,"q",q,"axes",a,"C",dict(sizes),"need",need,
          "generic",len(S),"max",j-1 if S else "<need","roots",len(W),
          "seconds",round(time.monotonic()-t,1),flush=True)

if __name__=="__main__":
    for i,p,L in families(6):simple_probe(i,p,L)
