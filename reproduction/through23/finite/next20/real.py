"""Sturm--Tarski query and real Euclidean feasibility at the first triangle."""
def query(f,w):
    """Sum of sign(w(t)) over all real roots t of square-free f."""
    r=(f.derivative()*w)%f
    if not r:return 0
    a,b=f,r
    neg=[];pos=[]
    while a:
        s=1 if a.leading_coefficient()>0 else -1
        neg.append(s*(-1)**a.degree())
        pos.append(s)
        if not b:break
        a,b=b,-(a%b)
    variation=lambda v:sum(x!=y for x,y in zip(v,v[1:]))
    return variation(neg)-variation(pos)
def positive(f,H):
    assert H%f and H.gcd(f).degree()==0
    k=query(f,1);j=query(f,H)
    assert 0<=k<=f.degree() and abs(j)<=k and not ((k+j)%2)
    return (k+j)//2
def euclidean(f,D):
    u,v,z=D[0][1],D[0][2],D[1][2]
    return positive(f,4*u*v-(u+v-z)**2)>0
