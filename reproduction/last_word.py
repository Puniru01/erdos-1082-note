from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import lcm

assert __debug__
word = "001234560231564312645004650546654123"
edges = list(combinations(range(9), 2))
D = [[None] * 9 for _ in range(9)]
for (i, j), c in zip(edges, word, strict=True):
    D[i][j] = D[j][i] = int(c)
triples = list(combinations_with_replacement(range(7), 3))
index = {t: k for k, t in enumerate(triples)}

def entry(i, j):
    out = [(D[0][i], 1), (D[0][j], 1)]
    if i != j:
        out.append((D[i][j], -1))
    return out

def minors():
    I = list(combinations(range(1, 9), 3))
    for a, b in combinations_with_replacement(I, 2):
        row = [0] * len(triples)
        for p in permutations(b):
            sign = (-1) ** sum(i > j for i, j in combinations(p, 2))
            factors = [entry(i, j) for i, j in zip(a, p)]
            for (x, u), (y, v), (z, w) in product(*factors):
                row[index[tuple(sorted((x, y, z)))]] += sign * u * v * w
        yield row

A = list(minors())
assert len(A) == 1596 and len(triples) == 84
piv = {}
for row in A:
    v = {j: Fraction(a) for j, a in enumerate(row) if a}
    while v:
        i = min(v)
        s = v[i]
        if i not in piv:
            piv[i] = {j: x / s for j, x in v.items()}
            break
        for j, x in piv[i].items():
            t = v.get(j, 0) - s * x
            if t:
                v[j] = t
            else:
                v.pop(j, None)

free = [j for j in range(84) if j not in piv]
basis = []
for h in free:
    y = [0] * 84
    y[h] = 1
    for i in sorted(piv, reverse=True):
        y[i] = -sum(x * y[j] for j, x in piv[i].items() if j != i)
    m = lcm(*(x.denominator for x in y))
    w = [int(m * x) for x in y]
    assert all(w[j] == m * int(j == h) for j in free)
    assert all(sum(a * b for a, b in zip(row, w)) == 0 for row in A)
    basis.append(w)

assert len(piv) == 77 and len(basis) == 7
assert all(w[index[0, 0, j]] == 0 for w in basis for j in range(7))
print(len(A), len(piv), len(basis), "x0^3 = 0")
