"""Exact dual certificate for LongColumns.tex, using only integer arithmetic
inside the homogeneous polynomial test. Invoke with python -B check_long.py.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path

D = 10**8
N = 10**4
PAIRS = tuple((i, j) for i in range(3) for j in range(3))
FOURS = tuple(combinations_with_replacement(range(3), 4))
RAYS = ((0, 0, 14), (7, 0, 7), (12, 0, 2), (14, 0, 0), (0, 14, 0))


def require(condition, *message):
    if not condition:
        raise ArithmeticError(message)


def dual_margin(row, t, u):
    t0, t1, h, a, b, c, e, f, g, k, p = [F(x, D) for x in row]
    require(t0 <= t <= t1 and g * t0 > 1 and h < 9 * g * t0, row)
    require(k >= 0 and p >= 0)
    weighted = t0 < F(12, 25)
    require(not weighted or t1 <= F(12, 25))
    return (
        h * F(7, 20) + a * (1-u) + 2*b*u
        + c * ((2 if c >= 0 else 4) + 2*t - 4*u) + f*t
        - g*t*(F(3, 20)+3*u) - 16*k*F(3501, 10000)*t - p*t*t
        - (F(27, 1250)*t*t if weighted else 0)
        - 1 + 3*u - t/(2*(g*t-1))
    )


def certified(tri, row, sector):
    """Sufficient nonnegativity tests for 4AC-B_+^2 on a projective triangle."""
    t, _, h, a, b, c, e, f, g, k, p = row
    weight = N
    if sector == 2 and t < 48 * 10**6:
        # Floor a valid monotone lower bound for W(z), scaled by N.
        weight = min(
            25*N*(z-r)**2 // (64*z*r) for z, ell, r in tri if r
        )
    z, ell, r = map(sum, zip(*tri))
    require(r > 0, tri)
    tangent = max(0, N*((z-ell)**2 + r*r - 2*(z+ell)*r) // (r*r))
    # All polarized quadratics below are scaled by D**2.
    vertices = [(z-l, z+l, r, z+l-r, 4*z-2*r, z-r) for z, l, r in tri]
    A, B0, C, X, R = [], [], [], [], []
    for i, j in PAIRS:
        q, s, r, v, y, zz = vertices[i]
        Q, S, RR, V, Y, ZZ = vertices[j]
        A.append(weight*N*D*q*Q + g*(D*v*V + t*r*RR))
        C.append((9*g*t-h*D)*r*RR + (16*k*D*zz*ZZ if sector else 0))
        B0.append(
            (a*D+6*g*t)*r*RR + (D//2) * (
                b*(y*RR+r*Y) + 2*c*y*Y + e*(v*RR+r*V) + f*(v*Y+y*V)
            )
        )
        X.append(q*Q + r*RR - s*RR - r*S)
        R.append(r*RR)
    for slope in dict.fromkeys([tangent, 0, 100*N, 20*N, 5*N, N]):
        B = [max(0, y - p*slope*(2*N*x-slope*v)) for y, x, v in zip(B0, X, R)]
        if not any(B):
            return True
        for i, j, l, m in FOURS:
            value = 0
            for left, right in (
                (3*i+j, 3*l+m), (3*i+l, 3*j+m), (3*i+m, 3*j+l),
            ):
                value += (2*A[left]*C[right]+2*C[left]*A[right]-B[left]*B[right])
            if value < 0:
                break
        else:
            return True
    return False


def plus(x, y):
    return tuple(a+b for a, b in zip(x, y))


def subdivide(tri):
    x, y, z = tri
    a, b, c = plus(x, y), plus(y, z), plus(z, x)
    return ((plus(x, x), a, c), (a, plus(y, y), b), (c, b, plus(z, z)), (a, b, c))


def check():
    rows = [tuple(map(int, line.split())) for line in
            Path(__file__).with_name("long_duals.txt").read_text().splitlines() if line.strip()]
    lower = D // 200
    margin = F(1)
    nodes = accepted = maxdepth = 0
    for row in rows:
        require(lower == row[0] < row[1], row)
        lower = row[1]
        for t in row[:2]:
            for u in (F(0), F(1, 10000)):
                margin = min(margin, dual_margin(row, F(t, D), u))
        require(margin > F(1, 1000), row, margin)
        for sector in range(3):
            tri = (RAYS[sector], RAYS[sector+1], RAYS[4])
            todo = [(tri, 0)]
            while todo:
                tri, depth = todo.pop()
                nodes += 1
                maxdepth = max(maxdepth, depth)
                if certified(tri, row, sector):
                    accepted += 1
                else:
                    require(depth < 24, row, sector, tri)
                    todo.extend((child, depth + 1) for child in subdivide(tri))
    require(lower == 50*D, lower)
    require(4*(nodes-accepted)+3*len(rows) == nodes)
    print("rows", len(rows), "triangles", nodes, "depth", maxdepth, "accepted", accepted)
    print("minimum margin rounded down in units of 10^-9", margin.numerator*10**9//margin.denominator)


if __name__ == "__main__":
    check()
