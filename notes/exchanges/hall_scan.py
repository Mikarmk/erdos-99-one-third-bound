"""Numerical Hall scan for lattice-exchange.md (10), from the repository root."""

import argparse
from collections import defaultdict
from itertools import product
from math import atan2, ceil, cos, dist, floor, hypot, pi, sin, sqrt
from pathlib import Path
import sys

sys.dont_write_bytecode = True

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verify_lattice_exchange import matching

EPS = 1e-9
HEIGHT = sqrt(3) / 2


def polar(radius, angle):
    return radius * cos(angle), radius * sin(angle)


def lattice(radius, angle):
    bound = ceil(radius / HEIGHT)
    for i, j in product(range(-bound, bound + 1), repeat=2):
        norm2 = i*i + i*j + j*j
        if norm2 <= radius**2:
            x, y = i + j/2, HEIGHT*j
            yield norm2, (x*cos(angle) - y*sin(angle), x*sin(angle) + y*cos(angle))


class Neighbors:
    def __init__(self, points=()):
        self.cells = defaultdict(list)
        for point in points:
            self.add(point)

    def add(self, point):
        self.cells[tuple(map(floor, point))].append(point)

    def within(self, point, radius):
        x, y = point
        for i, j in product(range(floor(x-radius), floor(x+radius)+1),
                            range(floor(y-radius), floor(y+radius)+1)):
            for neighbor in self.cells.get((i, j), ()):
                if dist(point, neighbor) <= radius:
                    yield neighbor


def inside(point, delta, apothem, margin=EPS):
    # The closest side normal gives the maximum of the side inequalities.
    normal_angle = (floor(atan2(point[1], point[0])/delta) + .5)*delta
    nx, ny = polar(1, normal_angle)
    return point[0]*nx + point[1]*ny < apothem - margin


def models(k, mesh):
    delta = 2*pi/k
    rho = 1/(2*sin(delta/2))
    apothem = rho*cos(delta/2)
    boundary = [polar(rho, j*delta) for j in range(k)]
    kept = Neighbors(boundary[1:])
    x = (rho-1-delta/10, 0)
    ring = [polar(apothem-HEIGHT-delta/10, (2*j+1.5)*delta)
            for j in range(k//2)] + [x]
    c, s = cos(delta), sin(delta)
    for (u, v), successor in zip(ring, ring[1:]+ring[:1]):
        assert dist((c*u-s*v, s*u+c*v), successor) < 1-EPS
    z = (rho-1/rho, 0)
    occupied = Neighbors(boundary)
    for point in ring:
        assert inside(point, delta, apothem)
        assert not any(occupied.within(point, 1+EPS))
        occupied.add(point)

    # Every old lattice node that fits around P and the fixed obstacle ring.
    step = 1 + rho**-2
    core = []
    control = []
    for _, (u, v) in lattice(rho/step, delta):
        point = step*u, step*v
        if inside(point, delta, apothem) and not any(occupied.within(point, 1+EPS)):
            core.append(point)
            if hypot(*point) <= rho-3:
                control.append(point)
    extra = []
    for point in core:
        assert not any(occupied.within(point, 1+EPS))
        occupied.add(point)

    # Fill remaining gaps on a deterministic Cartesian mesh.
    for i, j in product(range(-ceil(rho/mesh), ceil(rho/mesh)+1), repeat=2):
        point = i*mesh, j*mesh
        if inside(point, delta, apothem) and not any(occupied.within(point, 1+EPS)):
            occupied.add(point)
            extra.append(point)
    assert inside(z, delta, apothem)
    assert all(abs(dist(z, p)-1) < EPS for p in (boundary[1], boundary[-1]))
    assert all(dist(z, p) > 1+EPS for p in boundary[2:-1])
    assert dist(x, z) < 1-EPS
    assert all(dist(z, p) > 1+EPS for p in ring[:-1]+core+extra)
    return (delta, rho, apothem, kept, z,
            [ring[:-1]+control, ring[:-1]+core, ring[:-1]+core+extra])


def deficit(nodes, old, edge_radius):
    neighbors = Neighbors(old)
    index = {point: i for i, point in enumerate(old)}
    adj = [{index[p] for p in neighbors.within(node, edge_radius)} for node in nodes]
    size, _ = matching(adj, range(len(old)))
    return len(nodes)-size


def without_ring(k, mesh):
    """Keep the one prescribed blocker, then use an almost unit lattice."""
    delta = 2*pi/k
    rho = 1/(2*sin(delta/2))
    apothem = rho*cos(delta/2)
    boundary = [polar(rho, j*delta) for j in range(k)]
    kept = Neighbors(boundary[1:])
    x = (rho-1-delta/10, 0)
    z = (rho-1/rho, 0)
    assert inside(x, delta, apothem) and inside(z, delta, apothem)
    assert min(dist(x, p) for p in boundary) > 1+EPS and dist(x, z) < 1-EPS
    assert all(abs(dist(z, p)-1) < EPS for p in (boundary[1], boundary[-1]))
    assert all(dist(z, p) > 1+EPS for p in boundary[2:-1])
    occupied = Neighbors(boundary+[x,z])

    def accept(point):
        return inside(point, delta, apothem) and not any(occupied.within(point, 1+EPS))

    step = 1+1e-6
    shells = list(lattice(rho/step, 0))
    candidates = []
    for i in range(60):
        angle = pi*i/180
        c, s = step*cos(angle), step*sin(angle)
        fill = [(u*c-v*s, u*s+v*c) for _, (u,v) in shells]
        candidates.append([p for p in fill if accept(p)])
    best = max(candidates, key=len)
    print(f'best old rotation={candidates.index(best)} degrees')
    for point in best:
        assert accept(point)
        occupied.add(point)
    extra = []
    for i, j in product(range(-ceil(rho/mesh), ceil(rho/mesh)+1), repeat=2):
        point = i*mesh, j*mesh
        if accept(point):
            occupied.add(point)
            extra.append(point)
    rings = [Neighbors(f) for f in (candidates[0]+[x], best+[x], best+extra+[x])]
    for ring in rings:
        counts = [sum(1 for _ in ring.within(polar(rho-1/rho, j*delta), 1-EPS))
                  for j in range(k)]
        assert counts[0] == 1
        print(f'  reflections blocked={sum(c>0 for c in counts)}/{k}')
    return delta, rho, apothem, kept, z, [candidates[0], best, best+extra]


def scan(k, angles, mesh, single=False):
    delta, rho, apothem, kept, z, fillings = (without_ring if single else models)(k, mesh)
    print(f'k={k}, размеры Y без x: {[len(old) for old in fillings]}', flush=True)
    diameter = 2*rho*cos(delta/4)
    disk_mean = pi*diameter**2/(4*HEIGHT)
    records = []
    for i in range(angles):
        angle = pi/3*i/angles
        lower, upper = [], []
        for norm2, (u, v) in lattice(2*rho, angle):
            if not norm2:
                continue
            node = z[0]+u, z[1]+v
            if inside(node, delta, apothem, -EPS) and not any(kept.within(node, 1-EPS)):
                upper.append(node)
                if inside(node, delta, apothem) and not any(kept.within(node, 1+EPS)):
                    lower.append(node)
        intervals = [(deficit(lower, old, 1+EPS), deficit(upper, old, 1-EPS))
                     for old in fillings]
        assert all(lo <= hi for lo, hi in intervals)
        records.append((angle*180/pi, len(lower), len(upper), intervals))
    for angle, lo, hi, intervals in records:
        print(f'{angle:8.3f}° L={lo}..{hi} d={intervals}')
    for j in range(len(fillings)):
        best = min(records, key=lambda row: row[3][j])
        worst = max(records, key=lambda row: row[3][j])
        print(f'  min {best[3][j]} @ {best[0]:.3f}°, max {worst[3][j]} @ {worst[0]:.3f}°')
        size = len(fillings[j])
        # The deficit that follows from cardinalities alone can never be negative.
        gaps = [lo-size for _, lo, _, _ in records]
        bonus = [row[3][j][0]-max(0, gap) for row, gap in zip(records, gaps)]
        assert min(bonus) >= 0
        print(f'  n={k+1+size}, n-1-αD²={k+size-disk_mean:.4f}, '
              f'|L|-|Y′|={min(gaps)}..{max(gaps)}, '
              f'positive by count={sum(g > 0 for g in gaps)}/{angles}, '
              f'bonus>0={sum(b > 0 for b in bonus)}/{angles}, max bonus={max(bonus)}, '
              f'T>0={sum(g < 0 for g in gaps)}, '
              f'wins at T>0={sum(g < 0 and b > 0 for g,b in zip(gaps,bonus))}, '
              f'unstable={sum(lo != hi or ds[j][0] != ds[j][1] for _, lo, hi, ds in records)}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--k', nargs='+', type=int, default=[101, 151, 201])
    parser.add_argument('--angles', type=int, default=12)
    parser.add_argument('--mesh', type=float, default=.10)
    parser.add_argument('--single-blocker', action='store_true')
    args = parser.parse_args()
    if args.mesh <= 0 or args.angles < 1 or any(k < 101 or k % 2 == 0 for k in args.k):
        parser.error('expected odd k >= 101 and positive angle count and mesh spacing')
    for k in args.k:
        scan(k, args.angles, args.mesh, args.single_blocker)
