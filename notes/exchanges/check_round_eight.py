"""Finite checks for round 008. These do not prove the asymptotic statements."""

from cmath import exp as cexp
from fractions import Fraction
from itertools import combinations
from math import exp, isqrt, pi, sin, sqrt

A = sqrt(3) / 2


def check_strip():
    """Recompute the one-sided integer bounds and the weighted sum of 04."""
    unit = 10**12
    count = 1000

    def leg(x):
        return isqrt(unit**2 - x**2)

    # Height, upper bound on 1-b, lower bound on J and on 3-beta, in 1/1000.
    cuts = [
        (3030, 0, 26710, 0),
        (3100, 271, 14770, 850),
        (3150, 295, 10030, 770),
        (3180, 311, 7860, 700),
        (3200, 321, 6290, 620),
        (3210, 327, 5500, 550),
        (3220, 332, 4680, 450),
        (3223, 334, 4387, 409),
    ]
    half = unit // 2
    lower_a = leg(half)
    for height, limit, bound, gap in cuts:
        t = height * unit // 1000
        m = limit * unit // 1000
        if limit:
            # b >= 1-m, using a downward rounding of a.
            assert 4 * (unit**2 - (unit - m)**2) >= (t - 2 * lower_a)**2
        total = upper = 0
        for i in range(count):
            r = i * unit // (4 * count)
            h = t - leg(r) - leg(half - r)
            if limit and h >= leg(unit - m) + leg(half + m):
                step = m
            else:
                q = 9 * unit**2 // 4 + h**2
                step = unit // 4 - isqrt(h**2 * (4 * unit**2 - q) // (4 * q))
            assert 0 < step <= unit // 2
            total += unit**2 // step
            if not limit:
                v = t - 2 * lower_a - leg(2 * r) - 3
                assert v > 0
                upper += unit**2 // (unit - leg(v) - 1) + 1
        assert 1000 * total > bound * count * unit
        if limit:
            assert 1 - Fraction(2000, bound - 1000) > Fraction(gap, 1000)
        else:
            assert 32 * total > 49 * upper
            assert 100 * upper < 1731 * count * unit
    price = sum(Fraction(cuts[i][0] - cuts[i-1][0], cuts[i][-1])
                for i in range(1, len(cuts) - 1))
    price += (4000 * Fraction(lower_a + 1, unit) - cuts[-2][0]) / cuts[-1][-1]
    assert price < Fraction(861, 1000) < Fraction(lower_a, unit)
    print(f"04: {len(cuts) * count} intervals, price <= {float(price):.9f}")


def check_constants():
    length = 1 - exp(-pi / sqrt(3))
    h = 8 / (12 - 4 * length + 3 * length**2)
    assert 1.4878637 < 2 * h < 1.487864
    # In 07 the displaced row has to clear its nearer neighbour.
    for i in range(1, 2001):
        offset = i / 20000
        dx = 0.5 - offset
        delta = sqrt(1 - dx**2) - A
        assert dx**2 + (A + delta - 1e-8)**2 < 1
        assert dx**2 + (A + delta + 1e-8)**2 > 1
        assert (1 - dx)**2 + (A + delta)**2 > 1
    print(f"05: 2H = {2*h:.10f}, 07: 2000 displaced rows")


def check_profiles():
    # The finite-dimensional form of (3)-(4) in 15, with a nonquadratic
    # piecewise-linear convex potential as well as a quadratic one.
    grid = [i / 8 for i in range(-32, 33)]
    cases = 0
    for extra in (0, 0.25, 0.5):
        def primal(x):
            return x*x/2 + extra * (abs(x) - x*x/8)

        # Include the secant slopes so that every sampled x has a supporting line.
        slopes = {(primal(y)-primal(x))/(y-x) for x, y in zip(grid, grid[1:])}
        other = sorted(slopes | set(grid)) if extra else grid
        dual = [max(x*y - primal(x) for x in grid) for y in other]
        cost = [[primal(x) + b - x*y for y, b in zip(other, dual)] for x in grid]
        assert all(min(row) == 0 for row in cost)
        assert all(min(col) == 0 for col in zip(*cost))
        u = [max(0, 1 - x*x) / 8 for x in grid]
        v = [min(c - a for a, c in zip(u, col)) for col in zip(*cost)]
        for x, row, a in zip(grid, cost, u):
            for y, c, b in zip(other, row, v):
                assert a + b <= c
                if not extra:
                    assert c == (x-y)**2 / 2
                cases += 1
    # The spacing reserves where the ideal half-lattice replaces old points.
    for ell in (1, 7, 13, 19, 31, 37, 43, 49):
        d = A / ell
        for j in range(1, 129):
            p = d / (4 + j)
            assert (1 - p*p/10)**2 + d*p + p*p > 1
            assert sqrt(1+p*p) - p*p/10 > 1
    print(f"15: {cases} pairs, 17: 1024 seam tolerances")


def edge_flux(z, w, k):
    # Formula (6) of 19 by exact integration of all three exponential terms.
    v = w - z

    def wave(x):
        return 1 if x == 0 else cexp(1j*pi*x) * sin(pi*x) / (pi*x)

    def dot(u):
        return u.real*k.real + u.imag*k.imag

    integral = sum(wave(dot(v) + j) for j in (-1, 0, 1))
    return (v.real - k.real*v.imag/k.imag) * cexp(2j*pi*dot(z)) * integral


def check_flux():
    max_error = 0
    for k in (1j/A, 1 + 0.5j/A, -1 + 0.5j/A):
        for i in range(720):
            z = (i % 7)/9 + 1j*(i % 13)/17
            v = cexp(2j*pi*i/720)
            w, q = z + v, z + v*(0.5 + 1j*A)
            around = edge_flux(z, w, k) + edge_flux(w, q, k) + edge_flux(q, z, k)
            back = edge_flux(z, w, k) + edge_flux(w, z, k)
            max_error = max(max_error, abs(around), abs(back))
            assert abs(edge_flux(z, z+1, k) - cexp(2j*pi*(z.conjugate()*k).real)) < 1e-12
    assert max_error < 1e-12
    print(f"19: 2160 triangles, maximum residual {max_error:.2g}")


def check_monomials():
    """Verify the block expansion in 20 on rational rows without floating point."""
    # The exponents in base 3 of distinct words with digits -1,0,1 are distinct.
    rows = tuple(range(10))
    exponents = set()
    for w in range(4):
        old_size = len(exponents)
        for pos in combinations(rows, w):
            for neg in combinations(sorted(set(rows) - set(pos)), w):
                degree = sum(3**i for i in pos) - sum(3**i for i in neg)
                assert degree not in exponents
                exponents.add(degree)
        assert len(exponents) - old_size == (1, 90, 1260, 4200)[w]
    total = len(exponents)
    assert total == 5551
    bound = total*(total-1)*(Fraction(1, 4*total**2) + Fraction(146, 7*10**9-9))
    assert bound < 1

    def det(mat):
        if len(mat) == 1:
            return mat[0][0]
        return sum((-1)**j * a * det([r[:j] + r[j+1:] for r in mat[1:]])
                   for j, a in enumerate(mat[0]))

    # Three disjoint nonsingular minors on the parabola.
    points = [(1, i, i*i, i*i+i**4) for i in range(10)]
    assert det(points[:4]) != 0
    assert det([r[:3] for r in points[4:7]]) != 0
    assert det([r[:3] for r in points[7:]]) != 0
    print(f"20: {len(exponents)} monomials, three nonzero minors, bound {float(bound):.6f}")


def check_circles():
    """Laurent supports and Cramer's identities in 21, without symbolic packages."""
    def product(*supports):
        result = {0}
        for group in supports:
            result = {i+j for i in result for j in group}
        return result

    def neg(support):
        return {-i for i in support}

    for r, s, expected in [(4, 16, 36), (2, 4, 10), (-2, 4, 13)]:
        u, v, w = {0, 1, r}, {0, 1, s}, {0, r, s}
        delta = product(u, neg(v)) | product(v, neg(u))
        result = product(u, neg(u), v, neg(v), w, neg(w)) | product(delta, delta)
        assert min(result) == -expected and max(result) == expected

    # Translate the first centre to zero and choose X,Y,c=XY.
    # A second centre (u,p) then satisfies (X-u)(Y-p)=c.
    cases = 0
    for x in range(1, 8):
        for y in range(1, 8):
            for u, v in combinations([i for i in range(-4, 5) if i not in (0, x)], 2):
                p = Fraction(u*y, u-x)
                q = Fraction(v*y, v-x)
                det = u*q - v*p
                assert det*x == u*v*(q-p)
                assert det*y == p*q*(u-v)
                assert u*p*v*q*(u-v)*(p-q) + x*y*det**2 == 0
                cases += 1
    print(f"21: degrees 72, 20, 26, {cases} exact triples of equations")


if __name__ == "__main__":
    check_strip()
    check_constants()
    check_profiles()
    check_flux()
    check_monomials()
    check_circles()
    print("Round 008 checks passed")
