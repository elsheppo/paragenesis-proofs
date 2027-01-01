"""Small-network exact tests. Standard library only, no approximate matrix inverses."""
from fractions import Fraction as F
from itertools import product
from random import Random
from math import sqrt


def solve(a, rhs):
    # Elimination on positive definite systems. All pivots are positive.
    b = [[F(x) for x in row] + [F(r)] for row, r in zip(a, rhs, strict=True)]
    for k, row in enumerate(b):
        assert row[k] > 0
        b[k] = [x / row[k] for x in row]
        for i in range(len(b)):
            if i != k:
                b[i] = [x - b[i][k]*y for x, y in zip(b[i], b[k])]
    return [row[-1] for row in b]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def network(w, links):
    a = [[F(x) if i == j else F(0) for j in range(len(w))] for i, x in enumerate(w)]
    for i, j, g in links:
        a[i][i] += g
        a[j][j] += g
        a[i][j] -= g
        a[j][i] -= g
    return a


def delta(a, b):
    return [x-y for x, y in zip(a, b, strict=True)]


def audit(w, q, links, drops, grid):
    feed = [1] + [0]*(len(w)-1)
    def system(fracs):
        return network(w, [(i,j,g-d*x) for (i,j,g),d,x in zip(links,drops,fracs,strict=True)])
    a = network(w, links)
    u, z = solve(a, feed), solve(a, q)
    assert dot(w,u) == 1 and min(z) >= 0 and max(z) <= 1
    b = system([1]*len(links))
    du, dz = delta(solve(b, feed), u), delta(solve(b, q), z)
    x, y, m = du[0], dot(q,dz), dot(q,du)
    assert m == dz[0] and x*y >= m*m and min(x,y) >= 0
    changes = []
    for ids in product(grid, repeat=len(links)):
        r = solve(system(ids), feed)
        d = dot(q,delta(r,u))
        # Equivalent to both interval bounds, checked without square roots.
        assert (2*d-m)**2 <= x*y and dot(w,r) == 1
        changes.append(d)
        if sum(t>0 for t in ids) == 1:
            k = next(k for k, t in enumerate(ids) if t>0)
            i,j,_ = links[k]
            vec = [int(l==i)-int(l==j) for l in range(len(w))]
            resistance = dot(vec, solve(a, vec))
            t = drops[k]*ids[k]
            assert 1-t*resistance > 0
            assert d == t*(u[i]-u[j])*(z[i]-z[j])/(1-t*resistance)
    return len(changes), m, min(changes), max(changes), x*y


if __name__ == '__main__':
    grid = [0, F(1,2), 1]
    for d in [F(1,2), F(9,10)]:
        n,m,low,high,xy = audit([0,1,1], [0,1,0], [(0,1,1),(0,2,1)], [d,d],grid)
        assert m == 0 and high == -low and high > 0
        print(f'Paired gates, loss {d}, joint {m}, individual range ±{high}, bound ±{sqrt(xy)/2:.6f}')
    rng = Random(8037)
    total = 0
    for k in range(16):
        w = [0] + [rng.randrange(1,6) for _ in range(4)]
        links = [(i,j,rng.randrange(1,9)) for i,j in [(0,1),(0,2),(1,3),(2,3),(3,4),(2,4)]]
        drops = [g*F(rng.randrange(1, 10 if i==0 else 11),10) for i,(_,_,g) in enumerate(links)]
        total += audit(w,[0,w[1],0,w[3],0],links,drops,grid)[0]
    print(f'{total} rational configurations on 16 networks passed group and one-link checks')
