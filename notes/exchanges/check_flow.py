"""Round 003. Finite tests of the two matchings and the slice counts."""
from fractions import Fraction as F
from itertools import combinations, product
from math import pi, sin, sqrt
from cmath import exp


def matching(rows):
    """Match left labels to right labels. The rows contain the right neighbors."""
    right = {}

    def add(x, seen):
        for y in rows[x]:
            if y in seen:
                continue
            seen.add(y)
            if y not in right or add(right[y], seen):
                right[y] = x
                return True
        return False

    for x in range(len(rows)):
        add(x, set())
    return {x: y for y, x in right.items()}


def independent(rows, pairs):
    """Complement of a minimum vertex cover via the alternating search."""
    back = {y: x for x, y in pairs.items()}
    todo = list(set(range(len(rows))) - pairs.keys())
    left, right = set(todo), set()
    while todo:
        for y in rows[todo.pop()]:
            if y not in right:
                right.add(y)
                assert y in back
                if back[y] not in left:
                    left.add(back[y])
                    todo.append(back[y])
    return left, set(range(len(rows))) - right


def check_augmented():
    # Three ordered labels. Two arcs have quotas 1 and 2. Allow all cap
    # memberships, even ones that cannot arise from points in the plane.
    labels = range(3)
    arcs = list(product(range(8), repeat=2))
    copies = (0, 1, 1)
    cost = {caps: [sum(bool(caps[j] & part) for j in copies)
                   for part in range(8)] for caps in arcs}
    count = 0
    for bits, loops in product(range(8), (False, True)):
        direct = [(i, j) for b, (i, j) in enumerate(combinations(labels, 2))
                  if bits & (1 << b)]
        if loops:
            direct.extend((i, i) for i in labels)
        # Independent minimization over the two sets of uncovered real labels.
        options = [(u, v, 6 - bin(u).count("1") - bin(v).count("1"))
                   for u, v in product(range(8), repeat=2)
                   if not any((u >> i) & (v >> j) & 1 for i, j in direct)]
        for minus, plus in product(arcs, repeat=2):
            rows = [[] for _ in range(6)]
            for i, j in direct:
                rows[i].append(j)
            for k, j in enumerate(copies, 3):
                for i in labels:
                    if minus[j] & (1 << i):
                        rows[k].append(i)
                    if plus[j] & (1 << i):
                        rows[i].append(k)
            pairs = matching(rows)
            expected = min(base + cost[minus][v] + cost[plus][u]
                           for u, v, base in options)
            assert len(pairs) == expected
            edges = [(x, y) for x, y in pairs.items() if x < 3 and y < 3]
            starts = set(labels) - {y for _, y in edges}
            ends = set(labels) - {x for x, _ in edges}
            assert len(starts) == len(ends)
            for t in labels:
                cross = sum(x <= t < y for x, y in edges)
                assert cross == sum(x <= t for x in starts) - sum(y <= t for y in ends)
            count += 1
    print("Augmented graphs checked:", count)


def check_nine():
    # Independent floating-point test of § 5 of last-point-independent.md.
    radius = 1/(2*sin(pi/9))
    a = [radius*exp(2j*pi*i/9) for i in range(9)] + [0j]
    diameter = abs(a[0]-a[4])
    shift = (331+11j)/250
    g = [(114+1j)/(114-1j)*z + shift for z in a]
    # Remove old 0 and translated 0 for the exact graph criterion.
    distances = [[abs(x-y) for y in a[1:]] for x in g[1:]]
    assert min(min(abs(d-1), abs(d-diameter)) for row in distances for d in row) > 1e-8
    rows = [[i for i, d in enumerate(row) if d <= 1 or d >= diameter]
            for row in distances]
    pairs = matching(rows)
    left, right = independent(rows, pairs)
    assert len(pairs) <= 8 and len(left) + len(right) == 18-len(pairs)
    assert not any(y in right for x in left for y in rows[x])
    print("Nonagon, size after deleting one label per copy:", len(pairs),
          "independent labels:", len(left)+len(right))

    def open_arc(positions, center, start, end):
        for j in range(start, end+1):
            z = positions[j % 9]
            unit = (z-center)/radius
            yield z + 1e-4*unit*(-1 + 1j*(j-(start+end)/2))

    for old_end, new_start, extra in ((8, 3, [g[9]]), (10, 4, [])):
        points = [*open_arc(a, 0j, 3, old_end), *open_arc(g, shift, new_start, 5), *extra]
        ds = [abs(x-y) for x, y in combinations(points, 2)]
        assert len(ds) == 45 and min(ds) > 1.0000255 and max(ds) < diameter-0.0001274
        print(f"Opened arcs: minimum {min(ds):.10f}, diameter {max(ds):.10f}")


def check_separators():
    # Upper cosine bounds on [0,1.24] from the alternating Taylor series.
    def upper(x):
        return 1-x**2/2+x**4/24-x**6/720+x**8/40320

    assert 0 < upper(F("1.24"))**2 < F(3, 28)
    assert 0 < upper(F("0.858"))**2 < F(3, 7)
    assert F("2.646")**2 > 7 and F("1.732")**2 < 3
    step = F("0.858")/8
    heights = [F(j, 100) for j in (247, 229, 192, 160, 136, 120, 109, 103)]
    for j, height in enumerate(heights):
        width = F("2.646")*upper(j*step)-F("1.732")
        assert 0 < width < 1 and (1-width**2)*height**2 > 1
    bound = F("1.24")+step*sum(heights)
    assert bound == F("2.62996") < F("2.63")
    # Compare against the lower bounds from last-point-independent § 7.
    root_lo, root_hi = F("1.732"), F("1.733")
    assert root_lo**2 < 3 < root_hi**2
    assert 11/(12*root_hi) - F(22, 7)/6 > F(1, 300)
    assert root_lo - F(1, 8) - F(".09") - F(22, 7)/3 > F(1, 300)
    assert 5/root_hi - F(1, 8) - F(".055") - bound > F(".07")
    print("Eight rectangles, rational upper bound:", bound)


def check_interval():
    # Rational bounds for the uniform gap on [1,sqrt(7)] in § 5.4.
    lo, hi = F("1.73205"), F("1.73206")
    assert lo**2 < 3 < hi**2 and F("3.87298")**2 < 15
    # Machin's identity and the alternating series for arctan.
    def atan_sum(q, count):
        return sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(count))

    pi_hi = 16*atan_sum(5, 7) - 4*atan_sum(239, 2)
    assert pi_hi < F("3.14160")
    assert (1-lo/2)/(1+lo*(1-hi/2)) < F(".11")
    assert (F(8, 27)/F(".99"))**2 < F(".302")**2*(1-F(".11")**2)
    assert (F(3, 7)-F(1, 6))*2/hi > F(".302")
    low = (1/hi-pi_hi/6-(4/F("3.87298")+2/lo)/48
           -(F(".302")-1/(2*hi))/4)
    assert low > F(".0048") > F(1, 300)
    # Bound alpha(sqrt(7)) from above and gamma(sqrt(7)) from below.
    u, v = F("1.2374"), F(".857")
    cos_hi = 1-u**2/2+u**4/24-u**6/720+u**8/40320
    cos_lo = 1-v**2/2+v**4/24-v**6/720
    assert 0 < cos_hi**2 < F(3, 28) and cos_lo > 0 and cos_lo**2 > F(3, 7)
    assert 1/hi-u+v > F(".1969")
    assert u/12+(4/lo-1/F("2.646"))/192 < F(".1135")
    t = F(".99")*F(".0783")
    assert t-t**3/6 > (1-lo/2)/lo
    assert F(".1969")-F(".1135")-F(".0783") == F(".0051") > F(1, 300)
    # Projection bound in strips a < w <= .915.
    assert 1-F(".915")**2 > F(".4")**2
    assert F(".915") - lo/2 < F(".05")
    assert 9*F(".05")*(hi+F(".05")) < 1
    print("Uniform separator gap: > 0.0048 and > 0.0051 before o(1)")


def check_numbers():
    # (10-sqrt(28))/sqrt(3) > 2.71845 by two squarings.
    t = F("2.71845")
    assert 128-3*t*t > 0 and (128-3*t*t)**2 > 400*28
    assert (F("2.71846")**2*3-128)**2 < 400*28
    # The signed count is one minus the number of copies, including endpoints.
    for r, rho, gap in product(range(16), range(4, 12), range(-4, 5)):
        assert (r <= rho) - (r <= rho-gap) == 1 - (r <= rho-gap) - (r > rho)
    for h in (1, sqrt(3), sqrt(7)):
        a = sqrt(3)/2
        half = h/a*sqrt(1-(a/h)**2)
        print(f"h={h:.6f}: one half {half:.10f}, full {2*half-h/a:.10f}")


if __name__ == "__main__":
    check_numbers()
    check_separators()
    check_interval()
    check_nine()
    check_augmented()
