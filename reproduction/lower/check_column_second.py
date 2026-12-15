"""Independent rational endpoint test for ColumnProjection.tex.

The quadratic constraints are eliminated by a sign test (no numerical
evaluation of a root). No original check scripts or tables are imported.
"""
from fractions import Fraction as Q
from math import isqrt

C = Q(69, 200)
e = 3*C - 1
LIMIT = Q(499, 1000)
ZERO = Q(0)


def root_up(x):
    if not x:
        return ZERO
    a = isqrt((x.numerator << 80) // x.denominator) + 1
    return Q(a, 1 << 40)


def test(lo, hi, cap):
    l, z, w, d = lo
    u, Z, W, D = hi
    R = 3*e + max((3-z*z)*l, (3-z*z)*u) - w - d
    if R < 0:
        return -1
    U = W + u*Z*Z
    if Z < 3:
        cap = min(cap, R/((3-Z)**2))
    # Bound G and B separately. For B use both the positive-part budget
    # and the subtracted Z^2 evaluated only at the lower endpoint.
    g = (e + (1+Z)*u + root_up(C*W))/2
    B = 3*g - l*z*z
    q = 2 + 4*(g-l)
    A = 3 - (2 + 16*Z*cap)*R
    if A <= 0:
        return 0
    J = 16*R*root_up(cap*U)
    slope = root_up(2*D) + 2*root_up(U*R)
    # For a feasible V>=0, A*V^2 <= J*V + R*q.
    # A*(objective - LIMIT) <= Y*V-X. If X>0, Y>=0 and X/Y
    # lies above the nonnegative root, then objective < LIMIT.
    X = A*(LIMIT-D-B) - Q(3, 2)*R*q
    Y = A*slope + Q(3, 2)*J
    if X > 0 and (Y == 0 or A*X*X > J*X*Y + R*q*Y*Y):
        return 1
    return 0


def check():
    # Separate n >= 100 at the start. The boundary u=1/100 is covered twice.
    cuts = [(ZERO, Q(1, 100), Q(7, 20)), (Q(1, 100), e, Q(9, 25))]
    sides = (Q(5), Q(1, 15), Q(1), Q(1))
    nodes = 0
    leaves = [0, 0]
    top = 0
    for left, right, cap in cuts:
        low = (left, Q(31, 20), ZERO, ZERO)
        high = (right, Q(3), Q(63, 500), Q(63, 500))
        stack = [(low, high, 0)]
        while stack:
            low, high, level = stack.pop()
            nodes += 1
            top = max(top, level)
            code = test(low, high, cap)
            if code:
                leaves[int(code == 1)] += 1
                continue
            if level >= 76 or nodes > 750000:
                raise ValueError("unresolved", low, high)
            widths = [(y-x)*d for x, y, d in zip(low, high, sides)]
            j = widths.index(max(widths))
            mid = (low[j] + high[j])/2
            le, ri = list(high), list(low)
            le[j] = ri[j] = mid
            stack.append((low, tuple(le), level+1))
            stack.append((tuple(ri), high, level+1))
    if nodes != 2*sum(leaves)-len(cuts):
        raise ValueError("unbalanced")
    print("PASS", nodes, "boxes,", leaves[0], "infeasible,", leaves[1],
          "certified below", LIMIT, "depth", top)
    print("Scope: elimination of the two scalar inequalities only.")


if __name__ == "__main__":
    check()
