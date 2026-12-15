"""U9 with all 6-subsets already spanning 7 distances. No algebraic input.
Reuses the enumerated diameter tables and verifies all forced circularity
via the coordinate-free isosceles trapezoid criterion below.
"""
from pathlib import Path
from itertools import combinations

def matrix(n,w):
    assert len(w)==n*(n-1)//2 and set(w)==set("1234567")
    D=[["0"]*n for _ in range(n)]
    for (i,j),c in zip(combinations(range(n),2),w):D[i][j]=D[j][i]=c
    return D

def canonical(D):
    n=len(D)
    return min(''.join(D[(a+i*r)%n][(a+j*r)%n] for i,j in combinations(range(n),2))
               for a in range(n) for r in (1,-1))

def circular(D):
    # For i,j,k,l in convex order, equal diagonals and equal opposite
    # sides imply concyclicity by SSS on two triangles.
    n=len(D)
    stack=[]
    for i,j,k,l in combinations(range(n),4):
        if D[i][k]==D[j][l] and (D[i][j]==D[k][l] or D[j][k]==D[i][l]):
            T={i,j,k,l}
            while True:
                U=next((V for V in stack if len(V&T)>=3),None)
                if U is None:break
                stack.remove(U)
                T.update(U)
            stack.append(T)
    return any(len(V)==n for V in stack)

def search():
    left=set()
    for n,count,total in [(7,77,0),(8,332,3)]:
        data=[line.split()[2] for line in Path('fans%d_4.txt'%n).read_text('ascii').splitlines()
              if line.startswith('table ')]
        assert len(data)==count
        hits=0
        for w in data:
            D=matrix(n,w)
            if any(len({D[i][j] for i,j in combinations(V,2)})<7 for V in combinations(range(n),6)):
                continue
            assert circular(D)
            hits+=1
            left.add(canonical(D))
            print(n,w)
        assert hits==total
    assert left=={'1347653236764146763567235132'}
    D=matrix(8,next(iter(left)))
    assert ''.join(D[i][(i+1)%8] for i in range(8))=='12132123'
    assert D[0][2]=='3'
    print('All remaining endpoint patterns are the same. Gaps 12132123, chord 02 has rank 3.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    search()
