"""Round 002, § 08. Exact bounds and a floating-point example of the shift."""
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, dist

from check_two_vertices import polygon_test


def check_bounds():
    # Upper bounds on the slope, then the strict constants needed in (13).
    for tau, slope, shift in [(F(1, 3300), F(1, 40), F(1, 20)),
                              (F(1, 35000), F(1, 132), F(1, 66))]:
        assert 2*tau < slope**2*(1-tau)**2
        assert 2*slope <= shift
        assert (1-tau)**2 + (shift-slope)**2 > 1
    assert (F(22, 7)/20)**2 < F(3, 4)*F(182, 1000)**2
    assert F(68, 1000)/(2*3300) > F(1, 100000)
    assert (F(22, 7)/66)**2 < F(3, 4)*F(55, 1000)**2
    assert (F(1, 12)-F(55, 1000))/(2*70009) > F(1, 10**7)


def check_pruning():
    # Costs in units of tau/2. Test all starting positions, not just local costs.
    count = 0
    for length in range(1, 8):
        for costs in product(range(5), repeat=length):
            keep = []
            for i in range(length):
                if all(sum(costs[i:j]) <= 2*(j-i) for j in range(i+1, length+1)):
                    keep.append(i)
            assert 2*(length-len(keep)) <= sum(costs)
            assert all(costs[i] <= 2 for i in keep)
            for i, j in combinations(keep, 2):
                assert sum(costs[i:j+1]) <= 4*(j-i)
            count += 1
    print('Exact checks of pruning:', count)


def check_example():
    # Same finite configuration as two-vertices § 5, without the optional core.
    p, y, x, j, _ = polygon_test(911, verbose=False)
    diameter = dist(p[0], p[j])
    ux, uy = ((b-a)/diameter for a, b in zip(p[0], p[j]))

    def local(z):
        a, b = z[0]-p[0][0], z[1]-p[0][1]
        return a*ux+b*uy, -a*uy+b*ux

    old = [local(z) for z in p+y]
    t = ceil(diameter/2)
    # Use the interior candidates only. Bend the graph slightly to test both signs.
    new = [(local(x[i])[0], (-1)**i * .005) for i in range(1, t)]
    eps = 1e-9
    assert all(dist(z, w) > 1+eps for z, w in combinations(new, 2))
    assert all(dist(z, w) <= diameter+eps for z in new for w in old)
    assert all(abs(v-b) < (u-a)/40 for (a, b), (u, v) in zip(new, new[1:]))
    for z in new:
        conflicts = [w for w in old if dist(w, z) < 1]
        assert len(conflicts) == 2
        assert min(abs(w[0]-z[0]) for w in conflicts) > 1-1/3300+eps

    def graph(u):
        if u <= new[0][0]:
            return new[0][1]
        for (a, b), (c, d) in zip(new, new[1:]):
            if u <= c:
                return b+(d-b)*(u-a)/(c-a)
        return new[-1][1]

    shifted = [(u, v+(.05 if v >= graph(u) else -.05)) for u, v in old]
    gap = min(dist(z, w) for z in new for w in shifted)-1
    assert gap > eps
    result = shifted+new
    largest = 0
    for z, w in combinations(result, 2):
        length = dist(z, w)
        assert 1-eps <= length <= diameter+.1+eps
        largest = max(largest, length)
    print(f'k={len(p)}, old={len(old)}, added={len(new)}, total={len(result)}, '
          f'new-old slack={gap:.9f}, diameter increase={largest-diameter:.9f}')


if __name__ == '__main__':
    check_bounds()
    check_pruning()
    check_example()
