"""Rational certificate for ColumnProjection.tex. Run python -B check_column.py.

A box is a Cartesian product of closed intervals in (u, Z, w, Delta).
Rational interval endpoints and outward-rounded square roots are used throughout.
"""
from fractions import Fraction as F
from math import isqrt

ALPHA = F(7, 200)
C = F(69, 200)
LIMIT = F(497, 1000)
SCALE = 10**8
WEIGHTS = (4, F(1, 20), 1, 1)


def sqrt_upper(t):
    if t < 0:
        raise ValueError("negative square-root argument")
    return F(1 + isqrt((t.numerator * SCALE**2) // t.denominator), SCALE)


def upper_bound(low, high):
    u0, z0, w0, d0 = low
    u1, z1, w1, d1 = high
    slope = 3 - z0**2
    h = 3 * ALPHA + max(slope * u0, slope * u1) - w0 - d0
    if h < 0:
        return None
    variance = u1 * z1**2 + w1
    beta = F(7, 20) if u1 <= F(1, 100) else F(9, 25)
    if z1 < 3:
        beta = min(beta, h / (3 - z1)**2)

    root = sqrt_upper(C * w1)
    p_slope = F(3, 2) * (1 + z0) - z0**2
    p = F(3, 2) * (ALPHA + root) + max(p_slope * u0, p_slope * u1)
    q = 2 + 2 * (ALPHA + (z1 - 1) * u1 + root)
    a = 3 - (2 + 16 * z1 * beta) * h
    if a <= 0:
        return LIMIT  # subdivide
    j = 16 * h * sqrt_upper(beta * variance)
    v = (j + sqrt_upper(j**2 + 4 * a * h * q)) / (2 * a)
    return d1 + p + v * (sqrt_upper(2 * d1) + 2 * sqrt_upper(variance * h)) + F(3, 2) * v**2


def check():
    initial_low = (F(0), F(31, 20), F(0), F(0))
    initial_high = (ALPHA, F(3), F(63, 500), F(63, 500))
    todo = [(initial_low, initial_high, 0)]
    nodes = excluded = accepted = depth_max = 0
    maximum = F(0)
    while todo:
        low, high, depth = todo.pop()
        nodes += 1
        depth_max = max(depth_max, depth)
        upper = upper_bound(low, high)
        if upper is None:
            excluded += 1
        elif upper < LIMIT:
            accepted += 1
            maximum = max(maximum, upper)
        else:
            if depth >= 64:
                raise ArithmeticError(("unverified box", low, high))
            j = max(range(4), key=lambda i: WEIGHTS[i] * (high[i] - low[i]))
            middle = (low[j] + high[j]) / 2
            left = high[:j] + (middle,) + high[j+1:]
            right = low[:j] + (middle,) + low[j+1:]
            todo.extend(((right, high, depth + 1), (low, left, depth + 1)))
    if nodes != 2 * (accepted + excluded) - 1 or maximum >= F(1, 2):
        raise ArithmeticError("incomplete covering")
    print("nodes", nodes, "depth", depth_max, "excluded", excluded, "verified", accepted)
    print("all verified boxes have bound below", LIMIT)
    print("maximum rounded up in units of 10^-9", 1 + maximum.numerator * 10**9 // maximum.denominator)


if __name__ == "__main__":
    check()
