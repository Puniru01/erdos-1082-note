"""One-parameter families over the real cyclotomic fields of orders five and seven."""
from algebra import Poly
from functools import lru_cache
from curves import monic
from flint import fmpq_mpoly_ctx, fmpq_mpoly, fmpq_mat, fmpq
ctx=fmpq_mpoly_ctx.get(["t","u"])
t,u=ctx.gens()

def field(coeff):
    h=Poly(coeff)
    assert h.factor()[1]==[(h,1)]
    F=ctx.from_dict({(0,k):x for k,x in enumerate(coeff)})
    @lru_cache(None)
    def invlc(k):
        g,z,_=Poly(list(k)).xgcd(h)
        assert g==1
        return ctx.from_dict({(0,i):x for i,x in enumerate(z.coeffs())})
    class P:
        modulus=F
        def __init__(self,x):
            if isinstance(x,list):
                self.p=ctx.from_dict(dict(x))
            elif isinstance(x,fmpq_mpoly):
                self.p=x%F
            else:
                self.p=ctx.constant(x)
        def __bool__(self):
            return bool(self.p)
        def __repr__(self):
            return str(self.p)
        def __eq__(self,x):
            return self.p==(x.p if isinstance(x,P) else x)
        def __add__(self,x):
            return P(self.p+(x.p if isinstance(x,P) else x))
        __radd__=__add__
        def __neg__(self):
            return P(-self.p)
        def __sub__(self,x):
            return P(self.p-(x.p if isinstance(x,P) else x))
        def __rsub__(self,x):
            return P(x-self.p)
        def __mul__(self,x):
            return P(self.p*(x.p if isinstance(x,P) else x))
        __rmul__=__mul__
        def __pow__(self,n):
            return P(self.p**n)
        def coeffs(self):
            return tuple(self.p.to_dict().items())
        def degree(self):
            return self.p.degrees()[0]
        def derivative(self):
            return P(self.p.derivative(0))
        def leading_coefficient(self):
            d=self.degree()
            z=self.p.to_dict()
            return tuple(z.get((d,i),0) for i in range(h.degree()))
        def __truediv__(self,l):
            return P(self.p*invlc(l))
        def __floordiv__(self,x):
            y=monic(x)
            q,r=divmod(self.p,y.p)
            assert not r%F
            z=P(q)/x.leading_coefficient()
            assert z*x==self
            return z
        def __mod__(self,x):
            r=P(self.p%monic(x).p)
            assert not r or r.degree()<x.degree()
            return r
        def gcd(self,x):
            a=self
            while x:
                a,x=x,a%x
            return monic(a)
    return P

def cyclo(i):
    if i==417:
        P=field([-1,1,1])
        w=P(u)
        s=P(t)
        return [2-w,1+s*s-s*(w*w-2),4-w*w,1+s*s-s*w,s*s*(2-w),(1-s)**2]
    assert i==715
    P=field([-1,-2,1,1])
    a=P(u)
    b=a*a-2
    c=a*b-a
    s=P(t)
    return [2-a,2-b,2-c,1+s*s-s*c,1+s*s-s*b,1+s*s-s*a]

def primitive(g,L):
    """Parametrize Q[t,u]/(g,F) by z=t+k*u, factoring its polynomial over Q."""
    P=type(g)
    g=monic(g)
    g=g//g.gcd(g.derivative())
    d=P.modulus.degrees()[1];m=g.degree();r=d*m
    def row(x):
        z=(x%g).p.to_dict()
        assert all(i<m and j<d for i,j in z)
        return [z.get((i,j),0) for i in range(m) for j in range(d)]
    for k in range(1,r*r+2):
        z=P(t+k*u)
        y=P(1)
        M=[]
        for _ in range(r):
            M.append(row(y))
            y=(y*z)%g
        A=fmpq_mat(M)
        if A.rank()==r:
            B=fmpq_mat([row(y)]+[row(x) for x in L])*A.inv()
            assert B*A==fmpq_mat([row(y)]+[row(x) for x in L])
            pols=[Poly(v) for v in B.tolist()]
            f=Poly([0]*r+[1])-pols[0]
            assert f.gcd(f.derivative())==1
            return [(q,[x%q for x in pols[1:]]) for q,_ in f.factor()[1]]
    raise AssertionError("No primitive element found")
