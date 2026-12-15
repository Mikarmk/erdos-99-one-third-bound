"""Finite checks for supported-paths.md §2 and path-model.md §§2–5.

The model check uses floating point and covers the boundary and the paths.
It omits the independent lattice in the central disk. No asymptotic assertion
or global optimum is verified here.
"""
import cmath
import math
from collections import defaultdict
from fractions import Fraction


def constants():
    g = kappa = Fraction(1, 10**6)
    assert 15 * Fraction(6, 200) < Fraction(1, 2)
    assert Fraction(1, 4) - 2*g > Fraction(5, 2) / 12
    assert Fraction(1, 40000) - 4*g > 2*kappa + kappa**2
    assert Fraction(1, 20) - Fraction(1, 100) > kappa
    assert Fraction(1, 200) > kappa / 10


def model(k):
    assert k % 2 == 1
    theta = math.pi / k
    R = 0.5 / math.sin(theta)
    B = R * math.cos(theta)
    D = 2 * R * math.cos(theta / 2)
    H = D**0.25
    eps = 0.8 / D**4
    a = math.sqrt(3) / 2
    b, h = 1 + eps, a + eps
    m = (k - 1) // 2

    def depth(z):
        direction = cmath.phase(z)
        angle = theta * (1 + 2 * math.floor(direction / (2 * theta)))
        return B - abs(z) * math.cos(angle - direction)

    def axis(j):
        return cmath.exp(1j * theta * (4*j - 1)) if j else 1 + 0j

    P = [R * cmath.exp(2j * theta * i) for i in range(k)]
    x = [(R - b) * axis(0)] + [(B - h)*axis(j) for j in range(1, m + 1)]
    tracks = []
    points = set(x)
    for j in range(m + 1):
        offset = 0.51 if not j else 0.1 if j == 1 else -0.1 if j == m else 0
        z = x[j] + axis(j)*complex(-math.sqrt(b*b-offset*offset), offset)
        tracks.append([x[j], z])
        points.add(z)

    special = [0, 1, m]
    for j in special:
        line = tracks[j]
        line.extend(line[1] - b*l for l in range(1, math.ceil(H)+1))
        points.update(line)
    points.update(y.conjugate() for y in tracks[0][1:])

    step = math.ceil(4*H)
    radial = set(range(step, m-step+1, step))
    for j in radial:
        tracks[j].extend((B-h-l*b)*axis(j) for l in range(2, math.ceil((H-h)/b)+1))
        points.update(tracks[j])

    first = 2
    while first < m:
        if first in radial:
            first += 1
            continue
        last = min(first + math.ceil(H/4), m)
        last = next((i for i in range(first, last) if i in radial), last)
        grid = []
        for l in range(math.ceil(H/a)):
            height = h+b + b*(1+math.sqrt(0.91)+l*a)
            shift = 0.3 if l % 2 == 0 else -0.2
            row = [axis(first)*complex(B-height, b*(r+shift))
                   for r in range(2*(last-first)-1)]
            grid.append(row)
            points.update(row)
        for i in range(last-first):
            line = tracks[first+i]
            z, q = line[1], grid[0][2*i]
            normal = 1j*(q-z)/abs(q-z)*math.sqrt(b*b-abs(q-z)**2/4)
            target = axis(first)*complex(B-h-b-b*math.sqrt(0.91), b*(2*i+0.3))
            w = min(((q+z)/2 + u for u in (normal, -normal)), key=lambda y: abs(y-target))
            line.append(w)
            points.add(w)
            line.extend(row[2*i] for row in grid)
        first = last

    cells = defaultdict(list)

    def nearby(y):
        i, j = math.floor(y.real/2), math.floor(y.imag/2)
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                yield from cells.get((i+di, j+dj), ())

    for y in P:
        cells[math.floor(y.real/2), math.floor(y.imag/2)].append(y)
    gap = math.inf
    for y in points:
        assert 0 < depth(y) <= H+5
        gap = min(gap, min((abs(y-z)-1 for z in nearby(y)), default=1))
        cells[math.floor(y.real/2), math.floor(y.imag/2)].append(y)
    assert gap > 0.5*eps, (k, gap, eps)
    for i, p in enumerate(P):
        reflected = P[i-1]+P[(i+1) % k]-p
        assert [y for y in nearby(reflected) if y in points and abs(y-reflected)<1] == [x[(i+1)//2]]
    seen = set()
    for line in tracks:
        assert depth(line[-1]) >= H
        assert len(set(line)) == len(line) and seen.isdisjoint(line)
        seen.update(line)
        for y, z in zip(line, line[1:]):
            assert math.isclose(abs(y-z), b, rel_tol=0, abs_tol=5e-13)
            assert depth(z)-depth(y) > 0.8
    for z in [line[1] for line in tracks] + [tracks[0][1].conjugate()]:
        assert sum(0 < abs(y-z) <= 1.002 for y in nearby(z)) == 2
    print(f"k={k}: {len(tracks)} disjoint paths, {len(points)} inner points, min gap {gap:.4g}")


if __name__ == "__main__":
    constants()
    for size in (401, 1001, 2001):
        model(size)
