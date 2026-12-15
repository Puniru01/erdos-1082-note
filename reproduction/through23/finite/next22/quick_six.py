"""Recompute every six-point seed using a short projection before full saturation."""
from post_six import *
import post_six as old
from datetime import datetime
ARCH=BASE/"quick"
old.ARCH=ARCH

def quick(B,q,tri):
    _,_,_,_,idx,_=A.init(q)
    while B.ncols():
        vals=B.tolist()
        Y=[A.Z([vals[v] for v in row]) for row in idx]
        U,r=Y[0].transpose().nullspace()
        # Keep a checked left kernel. Any subspace of it suffices.
        L=A.Z(r,U.nrows(),[U[j,i] for i in range(r) for j in range(U.nrows())])
        assert not L*Y[0]
        W=[L*V for V in Y[1:]]
        W=[V for V in W if V]
        if not W:
            if Y[0].rank()==B.ncols():return B
            return sat(B,q,tri)
        K=A.kernel(A.rowstack(W))
        assert K.ncols()<B.ncols()
        B=A.normalize(B*K)
    return B

def improved(N,S,triples,hist):
    if not S.nrows():return N
    U,r=S.nullspace()
    assert r+S.nrows()==S.ncols()
    K=A.Z(S.ncols(),r,[U[i,j] for i in range(S.ncols()) for j in range(r)])
    assert not S*K and K.rank()==r
    Z=N*K
    vals=[tuple(v) for v in Z.tolist()]
    if not all(any(v) for v in vals):
        hist["mono"]+=1;return None
    for e in A.init(6)[5]:
        if len({vals[i] for i in e})<6:
            hist["equal"]+=1;return None
    M=quick(A.normalize(Z),6,triples)
    if not M.ncols():
        hist["saturation"]+=1;return None
    hist["kept",M.ncols()]+=1
    return A.cleanbasis(M)
old.shrink_old=improved
if __name__=="__main__":old.main()
