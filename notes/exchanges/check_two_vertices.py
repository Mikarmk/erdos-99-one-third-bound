"""Check the two-vertex test and an explicit path example, using only Python."""
from itertools import combinations
from math import ceil, cos, dist, pi, sin, sqrt
from pathlib import Path
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verify_lattice_exchange import matching, subsets


def front(neighbors_of_y, x_size):
    """Return None if neither pin suffices, else reachable X after matching Y."""
    assert len(neighbors_of_y) + 1 == x_size
    size, reachable = matching(neighbors_of_y, range(x_size))
    if size != len(neighbors_of_y):
        return None
    return reachable


def exhaustive():
    tests = 0
    for m in range(4):
        size = m + 1
        left = set(range(size))
        parts = list(subsets(left))
        for mask in range(1 << (size*m)):
            adj = [{i for i in left if (mask >> (j*size+i)) & 1} for j in range(m)]
            reached = front(adj, size)
            counts = [(w, sum(bool(w & row) for row in adj)) for w in parts]
            if reached is not None:
                assert sum(bool(reached & row) for row in adj) == len(reached)-1
            for pin in parts:
                # The two choices of the remaining pin are independent.
                direct = all(count+bool(pin & part) >= len(part) for part, count in counts)
                assert direct == (reached is not None and bool(pin & reached))
                tests += 1
    print('Checks against all subsets:', tests)


def polygon_test(k, verbose=True):
    delta = 2*pi/k
    b = 2*sin(delta/2)
    rho = 1/b
    points = [(rho*cos(i*delta), rho*sin(i*delta)) for i in range(k)]
    j = (k-1)//2
    p, q = points[0], points[j]
    diameter = dist(p, q)
    direction = tuple((right-left)/diameter for left, right in zip(p, q))
    t = ceil(diameter/2)
    height = 1+b/4
    step = (diameter-2*height)/(t-1)
    assert 1 < step < 2

    def along(s):
        return tuple(v+s*w for v,w in zip(p,direction))

    def inward(point, depth):
        r = dist((0,0),point)
        return tuple(v*(1-depth/r) for v in point)

    old = [along(height+i*step) for i in range(t)]
    new = [along(.5)] + [along(height+(i+.5)*step) for i in range(t-1)] + [along(diameter-.5)]
    fixed = []
    for arc in (list(range(1, j)), list(range(j+1,k))):
        if len(arc)%2:
            index = arc.pop(2*(len(arc)//4))
            fixed.append(inward(points[index],height))
        for i, l in zip(arc[::2],arc[1::2]):
            assert l == i+1
            mid = tuple((v+w)/2 for v,w in zip(points[i],points[l]))
            fixed.append(inward(mid,sqrt(3)/2+b/4))
    # The optional deep core lies outside this finite test.
    eps = 1e-10
    for inner, border in ((old+fixed,points), (new+fixed,points[1:j]+points[j+1:])):
        assert all(dist(x,(0,0)) < rho*cos(delta/2)-eps for x in inner)
        assert all(dist(x,y)>1+eps for x,y in combinations(inner,2))
        assert all(dist(x,y)>1+eps for x in inner for y in border)
    for vertex in points:
        z = inward(vertex,b)
        assert sum(dist(z,x)<1-eps for x in old+fixed) == 1
        assert min(abs(dist(z,x)-1) for x in old+fixed) > eps
    adj = [{i for i,x in enumerate(new) if dist(x,y)<1} for y in old]
    assert all(row == {i,i+1} for i,row in enumerate(adj))
    assert {i for i,x in enumerate(new) if dist(x,p)<=1} == {0}
    assert {i for i,x in enumerate(new) if dist(x,q)<=1} == {t}
    assert front(adj,len(new)) == set(range(t+1))
    c, s = cos(2*delta), sin(2*delta)
    rotated = [(c*x-s*y, s*x+c*y) for x,y in old+fixed]
    gap = min(dist(new[1],x) for x in rotated+points)-1
    assert gap > eps
    assert rho-4 < dist(new[1],(0,0))-1-eps
    # One disk of radius 0.1 in the radial band of section 6.
    assert (diameter/6-.1)/rho > .2
    assert 2*pi*(diameter/3+.1)/sqrt(.96) < k
    if verbose:
        print(f'k={k}, D={diameter:.6f}, changed={t}, path edges={2*(t+1)}, '
              f'gap after rotation={gap:.6f}')
    return points, old+fixed, new+fixed, j, rho


if __name__ == '__main__':
    exhaustive()
    for k in (101,151,201,501):
        polygon_test(k)
