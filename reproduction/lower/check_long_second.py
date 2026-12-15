"""A second exact arithmetic check of the long-distance column certificate.

Only input: long_duals.txt. Does not import the original checker. It verifies
the six *quadratic* coefficient polynomials on each cone instead of forming
a quartic in the barycentric variables. Python 3.10+, standard library.
"""
from fractions import Fraction as Fr
from hashlib import sha256
from pathlib import Path

FILE = Path(__file__).resolve().with_name("long_duals.txt")
BASE = 10**8
EXPECTED = "c45ddd481d436e40a2549f0074b56f7720b546bfeaf1118f5608c90b4610117a"
# (z, ell, r), with affine variables (z/r,ell/r). Arbitrary rays, not
# normalized into one common affine chart. The last ray points up in ell.
RAYS = ((0, 0, 2), (2, 0, 2), (12, 0, 2), (2, 0, 0), (0, 1, 0))


def need(condition, *msg):
    if not condition:
        raise ValueError(msg)


def check_range(row):
    lo, hi, h, a, b, c, e, f, g, k, p = (Fr(x, BASE) for x in row)
    need(lo < hi and g*lo > 1 and h < 9*g*lo and k >= 0 and p >= 0, row)
    use_weight = lo < Fr(12, 25)
    need(not use_weight or hi <= Fr(12, 25), row)
    rho = Fr(27, 1250) if use_weight else 0
    # No sign shortcut for the anisotropy parameter. Try both endpoints.
    # The margin is affine in u and L^2 separately, concave in t.
    margins = []
    for t in (lo, hi):
        for u in (Fr(0), Fr(1, 10**4)):
            for Lsq in (1, 2):
                lower = (h*Fr(7, 20) + a*(1-u) + b*2*u + c*(2*Lsq + 2*t - 4*u)
                         + f*t - g*t*(Fr(3, 20) + 3*u) - k*16*Fr(3501, 10**4)*t - p*t*t)
                upper = 1 - 3*u + rho*t*t + t/(2*(g*t-1))
                margins.append(lower - upper)
    need(min(margins) > Fr(1, 1000), "margin", min(margins))
    return min(margins)


def add(v, w):
    return (v[0]+w[0], v[1]+w[1], v[2]+w[2])


def children(tri):
    x, y, z = tri
    xy, xz, yz = add(x, y), add(x, z), add(y, z)
    yield (add(x, x), xy, xz)
    yield (xy, add(y, y), yz)
    yield (xz, yz, add(z, z))
    yield (xy, yz, xz)


def test(row, sector, tri):
    t, _, h, a, b, c, e, f, g, k, p = row
    D = BASE
    # W >= wu/wv. Compute the minimum as a rational, without decimal rounding.
    wu, wv = 1, 1
    if sector == 2 and t < 48*10**6:
        finite = [(z, r) for z, _, r in tri if r > 0]
        z, r = finite[0]
        for s, tden in finite[1:]:
            if s*r < z*tden:
                z, r = s, tden
        need(z >= 6*r)
        wu, wv = 25*(z-r)**2, 64*z*r

    def forms(v):
        z, ell, r = v
        P = z + ell - r
        Q = ell - z
        lam = 4*z - 2*r
        # Scale A by wv*D^2. Scale B0 and C by D^2.
        A = wu*Q*Q*D*D + wv*g*(P*P*D + t*r*r)
        B0 = D*(a*r*r + b*lam*r + c*lam*lam + e*P*r + f*P*lam) + 6*g*t*r*r
        C = (9*g*t-h*D)*r*r + (16*k*D*(z-r)**2 if sector != 0 else 0)
        X = Q*Q - r*r - 2*r*P
        return A, B0, C, X, r*r

    # The coefficient of u_i u_j is obtained by finite differences. No
    # polarization of products, and no independent clamping of B entries.
    coef = list(map(forms, tri))
    for i, j in ((0, 1), (0, 2), (1, 2)):
        both = forms(add(tri[i], tri[j]))
        coef.append(tuple(q-s-t0 for q, s, t0 in zip(both, coef[i], coef[j])))
    if any(A < 0 or C < 0 for A, _, C, _, _ in coef):
        return False

    # One tangent j = num/den for the whole cone. The homogeneous upper
    # bound for B uses (x_+)^2 >= 2*j*x-j^2 at x=q^2-1-2*p_var.
    _, _, _, x0, r2 = forms(add(tri[0], add(tri[1], tri[2])))
    need(r2 > 0)
    for num, den in ((max(x0, 0), r2), (0, 1), (2, 1), (16, 1), (128, 1), (1, 4)):
        for A, B0, C, X, R in coef:
            bnum = B0*den*den - p*D*num*(2*den*X-num*R)
            if bnum > 0 and wv*bnum*bnum > 4*A*C*den**4:
                break
        else:
            return True
    return False


def check():
    raw = FILE.read_bytes()
    # Accommodate a checkout with converted Windows line endings.
    digest = sha256(raw.replace(b"\r\n", b"\n")).hexdigest()
    need(EXPECTED in (digest, sha256(raw).hexdigest()), "data changed", digest)
    rows = [tuple(map(int, line.split())) for line in raw.splitlines() if line.strip()]
    need(len(rows) == 39 and all(len(row) == 11 for row in rows))
    need(rows[0][0] == BASE//200 and rows[-1][1] == 50*BASE)
    need(all(left[1] == right[0] for left, right in zip(rows, rows[1:])))
    margin = min(map(check_range, rows))
    print("table sha256", digest)
    print("rows", len(rows), "endpoint checks", len(rows)*8,
          "minimum margin", margin, "nanounits (floor)", int(10**9*margin), flush=True)
    nodes = leaves = depth = 0
    counts = []
    for number, row in enumerate(rows, 1):
        count = 0
        for sector in range(3):
            stack = [((RAYS[sector], RAYS[sector+1], RAYS[-1]), 0)]
            while stack:
                tri, level = stack.pop()
                nodes += 1
                depth = max(depth, level)
                if test(row, sector, tri):
                    leaves += 1
                    count += 1
                else:
                    need(level < 24 and nodes < 2000000, "subdivision", number, sector, tri)
                    stack.extend((child, level+1) for child in children(tri))
        counts.append(count)
    need(nodes == 3*len(rows) + 4*(nodes-leaves), "forest")
    print("leaf counts", counts)
    print("PASS", nodes, "cones,", leaves, "leaves,", "depth", depth)
    print("Scope: scalar endpoints and the pointwise dual inequality only.")


if __name__ == "__main__":
    check()
