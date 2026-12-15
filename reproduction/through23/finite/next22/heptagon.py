"""A regular heptagon as maximal seven-point seed among those with <=6 labels."""
from regular import *
from itertools import permutations

F,L,A0=data(7)
z=A.Poly([])
one=A.Poly([1])
a=A0[1]
def coeff(j):
    i=j%7
    return A0[min(i,7-i)]
def distance_table(B):
    return [[z if i==j else B[min((i-j)%7,(j-i)%7)-1] for j in range(7)] for i in range(7)]

def inspect(f,B,d,hist):
    D=distance_table(B)
    if len(unique(B+d))>9 or not good_point(d,D,f) or not no_middle(D,d,3):return
    assert len(unique(B+d))>=7
    if not euclidean(f,D):return
    hist["tests"]+=1
    check_one(D,B,f,d,hist)

def off_axis(old,u,v,w,hist):
    # x=r*p0+s*p1, d0=old, constraint u*r+v*s=w.
    u%=F;v%=F;w%=F
    assert u or v
    if u:
        t=inverse(u,F)
        R,U=t*w%F,-t*v%F
        S,V=z,one
    else:
        t=inverse(v,F)
        R,U=z,one
        S,V=t*w%F,z
    # |x|^2=old-1+2r+a*s.
    t2=(U*U+V*V+a*U*V)%F
    t1=(2*U*R+2*V*S+a*(R*V+U*S)-2*U-a*V)%F
    t0=(R*R+S*S+a*R*S-old+1-2*R-a*S)%F
    den=inverse(t2,F)
    seq=[(x,z) for x in L]
    for j in range(7):
        b=2-coeff(j)
        c=a-coeff(j-1)
        seq.append(((old+b*R+c*S)%F,(b*U+c*V)%F))
    for f,X in quadratic(F,t1*den%F,t0*den%F,seq):
        B,d=X[:3],X[3:]
        if len(unique(d))!=7:continue
        inspect(f,B,d,hist)

def axis_point(r,hist):
    r%=F
    if r:inspect(F,L,[(one+r*r-r*coeff(j))%F for j in range(7)],hist)

def axis_pairs(hist):
    # Two radial four-value sets in a six-value palette overlap twice.
    values={}
    for (b,c),(u,v) in product(permutations(A0,2),repeat=2):
        g=(b-c)*inverse(u-v,F)%F
        if g==1:continue
        if g==-1:
            assert b!=-u
            continue
        r=(b-g*u)*inverse(1-g*g,F)%F
        if r:values[key(r)]=r
    for r in values.values():axis_point(r,hist)
    hist["exceptional radii"]=len(values)
    # Seven points on seven axes with common signed radius.
    for h in L:
        for b,c in [(z,-m*inverse(h,F)%F) for m in L]+[(s*inverse(h-1,F)%F,-inverse(h-1,F)%F) for s in A0]:
            seq=[(x,z) for x in L]+[((1-c)%F,(-b-coeff(j))%F) for j in range(7)]
            for f,V in quadratic(F,b,c,seq):inspect(f,V[:3],V[3:],hist)

def main():
    assert F.factor()[1]==[(F,1)]
    H=Counter()
    # Two or more old hits.
    for i,j in permutations(range(3),2):
        for h in (1,2,3):
            off_axis(L[i],2-coeff(h),a-coeff(h-1),L[j]-L[i],H)
    print("two old hits",dict(H),flush=True)
    # Common six new distances, one old hit in each of two different old colors.
    for u,v in permutations(L,2):
        T=(u+v-2+(u-v)/7)/2
        off_axis(u,2*one,a,T-u,H)
    print("two old colors",dict(H),flush=True)
    # Two positions related by rotation; their mutual distance is old or one of the seven spokes.
    for u,d in product(L,L):
        for v in L:off_axis(u,2*d,a*d,v-d*(u-1),H)
        for j in range(7):
            off_axis(u,2*(d-1)+coeff(j),a*(d-1)+coeff(j-1),1-(d-1)*(u-1),H)
    print("rotations",dict(H),flush=True)
    axis_pairs(H)
    print("final",dict(H),flush=True)
if __name__=="__main__":main()
