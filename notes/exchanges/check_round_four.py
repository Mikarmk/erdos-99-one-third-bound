"""Finite checks for round 004. Only the two integer programs in note 09 use exec."""
from fractions import Fraction as Q
from itertools import combinations
from math import cos, sin, pi, dist, sqrt
from pathlib import Path
import re


def check_bounds():
    # 333/106 < pi < 355/113, and a = sqrt(3)/2 > 0.866.
    lo, hi = Q(333, 106), Q(355, 113)
    a = Q("0.866")
    assert a*a < Q(3, 4)
    eta, tau = Q("0.000004"), Q("0.00005")
    V, L, lip = Q("0.0051"), Q("0.016"), Q("0.017")
    assert 2*(hi+eta)*eta < V**2
    J = lo-4*V/L-eta
    assert J > Q("1.86")
    W = (Q("1.86")-2*eta/tau-18*eta)/2
    q = Q(1, 10)
    assert W > Q("0.83") > 2*hi*q/a
    radial, deviation = Q("0.011"), Q("0.029")
    assert 1-(1-tau)**2 < radial**2
    assert radial+lip < deviation
    assert lip*2 < q
    assert deviation+lip*Q("1.11") < q/2
    assert (q-radial)**2 + (1-tau)**2 > 1
    print("10: forest bounds OK")
    c = Q("0.0042945")
    assert c < 7*lo/5120
    assert Q("0.00536")*Q(4, 5) < c
    assert Q("0.00113")*Q(19, 5) < c
    print("11: rank and triangle bounds OK")


def check_seven():
    # Example from the end of 11. This does not verify global optimality.
    radius = 1/(2*sin(pi/7))
    P = [(radius*cos(2*pi*i/7), radius*sin(2*pi*i/7)) for i in range(7)]
    r = radius*cos(pi/7)-sqrt(3)/2
    X = [(r*cos((2*i+1)*pi/7), r*sin((2*i+1)*pi/7)) for i in range(7)]
    assert dist([sum(t)/7 for t in zip(*X)], (0, 0)) < 1e-14
    for z, count in [((0, 0), 0)] + [(x, 1) for x in X]:
        A = P+[z]
        lengths = [dist(u, v) for u, v in combinations(A, 2)]
        assert min(lengths) > 1-1e-13
        assert abs(max(lengths)-1/(2*sin(pi/14))) < 1e-13
        triangles = sum(all(abs(dist(u, v)-1) < 1e-13 for u, v in combinations(t, 2))
                        for t in combinations(A, 3))
        assert triangles == count
    print("11: heptagon, 7 endpoints and their mean OK")


def check_words():
    path = Path(__file__).resolve().parents[1]/"rounds/004/09-alternative.md"
    blocks = re.findall(r"^~~~python\n(.*?)^~~~$", path.read_text(), re.M | re.S)
    assert len(blocks) == 2
    env = {}
    for block in blocks:
        exec(compile(block, str(path), "exec"), env)
    print("09: both integer checks OK")


def feasible(rows, columns):
    """Fourier–Motzkin for a small system a·x >= b, with b in the last column."""
    for _ in range(columns):
        pos = [r for r in rows if r[0] > 0]
        neg = [r for r in rows if r[0] < 0]
        reduced = {r[1:] for r in rows if r[0] == 0}
        for p in pos:
            for n in neg:
                reduced.add(tuple(p[j]/p[0] - n[j]/n[0] for j in range(1, len(p))))
        rows = reduced
    return all(r[0] <= 0 for r in rows)


def test_release(pins, free):
    # Coordinates are (x, y/sqrt(3)); velocities use the same basis.
    stages = []
    remaining = list(range(len(free)))
    while remaining:
        n = 2*len(remaining)
        rows = set()
        for i, idx in enumerate(remaining):
            x, y = free[idx]
            others = [(None, p) for p in pins]
            others.extend((j, free[remaining[j]]) for j in range(i))
            for j, (xx, yy) in others:
                dx, dy = Q(x)-xx, Q(y)-yy
                length2 = dx*dx + 3*dy*dy
                assert length2 >= 1
                if length2 == 1:
                    row = [Q(0)]*(n+1)
                    row[2*i:2*i+2] = [dx, 3*dy]
                    if j is not None:
                        row[2*j:2*j+2] = [-dx, -3*dy]
                    rows.add(tuple(row))
        movable = []
        for i, idx in enumerate(remaining):
            for axis in (2*i, 2*i+1):
                for sign in (-1, 1):
                    probe = [Q(0)]*n + [Q(1)]
                    probe[axis] = Q(sign)
                    if feasible(rows | {tuple(probe)}, n):
                        movable.append(idx)
                        break
                else:
                    continue
                break
        if not movable:
            break
        stages.append(movable)
        remaining = [idx for idx in remaining if idx not in movable]
    return stages, remaining


def check_release():
    half = Q(1, 2)
    bottom = [(-1, 0), (-half, -half), (half, -half), (3*half, -half),
              (2, 0), (3*half, half)]
    # Only the six displayed lower pins have contacts with the moving points.
    assert test_release(bottom, [(0, 0), (1, 0)]) == ([[0], [1]], [])
    hexagon = [(1, 0), (-1, 0)] + [(x, y) for x in (-half, half) for y in (-half, half)]
    assert test_release(hexagon, [(0, 0)]) == ([], [0])
    a = sqrt(3)/2
    w = complex(1.5, a-1)
    u = w*(0.5+1j*sqrt(1/abs(w)**2-0.25))
    h = complex(-1, 1)
    P = [complex(float(x), float(y)*sqrt(3)) for x, y in bottom] + [h+u+1, h+u, h]
    assert all(abs(abs(y-x)-1) < 1e-13 for x, y in zip(P, P[1:]+P[:1]))
    assert all(abs(x-y) >= 1-1e-13 for x, y in combinations(P, 2))
    assert all(abs(x-z) > 1 for x in P[6:] for z in (0, 1))
    for t in (0.1, 0.01, 0.001):
        delta = t*t/8
        X = [1j*t, 1-delta+1j*delta/sqrt(3)]
        assert abs(X[0]-X[1]) > 1
        assert all(abs(x-z) > 1 for x in P for z in X)
        assert all(((y-x).conjugate()*(z-x)).imag >= -1e-13
                   for x, y in zip(P, P[1:]+P[:1]) for z in P+X)
    print("12: exact two-stage release and rigid hexagon OK; coordinate examples OK")


if __name__ == "__main__":
    check_words()
    check_bounds()
    check_seven()
    check_release()
