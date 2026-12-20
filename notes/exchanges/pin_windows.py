"""Hall witnesses on a proper subset of the two-corner example, over all rotations."""
import sys
from collections import Counter
from math import cos, dist, pi, sin, sqrt
sys.dont_write_bytecode = True

from check_two_vertices import polygon_test
from hall_scan import EPS, Neighbors
from verify_lattice_exchange import matching, subsets


def certificate(adjacency, candidates, remove_isolated=False):
    """Rows are old points, entries index new candidates. Return W and N(W)."""
    candidates = set(candidates)
    if remove_isolated:
        candidates.intersection_update(set().union(*adjacency))
    rows = [row & candidates for row in adjacency]
    size, reached = matching(rows, candidates)
    if size == len(candidates):
        return set(), set()
    neighbors = {i for i, row in enumerate(rows) if row & reached}
    if not (reached <= candidates and
            len(reached)-len(neighbors) == len(candidates)-size > 0):
        raise ArithmeticError("invalid Hall certificate")
    return reached, neighbors


def exhaustive():
    checks = 0
    for m in range(4):
        for n in range(5):
            candidates = set(range(n))
            for mask in range(1 << (m*n)):
                rows = [{j for j in candidates if mask >> (i*n+j) & 1} for i in range(m)]
                for drop in (False, True):
                    left = candidates & set().union(*rows) if drop else candidates
                    w, neighbors = certificate(rows, candidates, drop)
                    exact = max(len(s) - sum(bool(s & row) for row in rows) for s in subsets(left))
                    assert w <= left and len(w)-len(neighbors) == exact
                    assert neighbors == {i for i, row in enumerate(rows) if row & w}
                    checks += 1
    print(f'graph checks={checks}')


def short_exchange(border, dropped, rho, old):
    """Try two new radial positions without restricting the candidates to X."""
    def radial(i, depth):
        return tuple(v*(1-depth/rho) for v in border[i % len(border)])

    head = radial(dropped, .5)
    for sign in (-1, 1):
        tail = radial(dropped+sign, 1+1/(4*rho))
        pair = (head, tail)
        if dist(head, tail) <= 1+EPS:
            continue
        if any(dist(x, y) <= 1+EPS for i,y in enumerate(border)
               if i != dropped for x in pair):
            continue
        # Both inside the polygon and separated from the omitted core.
        if not all(rho-3+EPS < dist(x,(0,0)) < rho*cos(pi/len(border))-EPS
                   for x in pair):
            continue
        near = [{i for i,y in enumerate(old) if dist(x,y) <= 1+EPS} for x in pair]
        if len(near[0]) == 1 and near[0] == near[1]:
            obstacle = next(iter(near[0]))
            if all(dist(x,old[obstacle]) < 1-EPS for x in pair):
                return sign, obstacle
    return None


def scan(k):
    border, old, new, opposite, rho = polygon_test(k, verbose=False)
    # Any omitted core, including after a rotation, has radius <= rho-4.
    window = [x for x in new if dist(x,(0,0)) > rho-3+2*EPS]
    nearby = Neighbors(window)
    index = {x:i for i,x in enumerate(window)}
    assert len(index) == len(window) < len(new)
    total = single = collective = 0
    sizes = Counter()
    shortcuts = 0
    example = None
    for rotation in range(k):
        angle = 2*pi*rotation/k
        c, s = cos(angle), sin(angle)
        transformed = [(c*x-s*y, s*x+c*y) for x,y in old]
        for kept in (0, opposite):
            # Overcount conflicts, including a possible equality at the retained pin.
            rows = [{index[x] for x in nearby.within(y,1+EPS)}
                    for y in transformed + [border[kept]]]
            total += 1
            single += int(len(set().union(*rows)) < len(window))
            w, neighbors = certificate(rows, range(len(window)), True)
            if w:
                collective += 1
                assert len(w) >= 2 and len(neighbors) == len(w)-1
                assert len(transformed) not in neighbors
                # Check inclusion minimality in this graph, with no isolated nodes.
                for v in w:
                    assert not certificate(rows, w-{v})[0]
                sizes[len(w)] += 1
                if len(w) > 2:
                    dropped = opposite if kept == 0 else 0
                    if short_exchange(border, dropped, rho, transformed) is not None:
                        shortcuts += 1
                if example is None:
                    example = (rotation, kept, sorted(w), sorted(neighbors))
    print(f'k={k}, window={len(window)}, cases={total}, '
          f'isolated={single}, deficient after dropping isolated={collective}')
    print(f'  sizes={dict(sorted(sizes.items()))}, two-point alternatives '
          f'for larger witnesses={shortcuts}/{collective-sizes[2]}')
    if example is not None:
        print('  first (rotation, kept, W, N) =',example)


def check_ring_paths(k):
    """Finite checks of the distinct family in section 9, for every t."""
    ell = k//2
    delta = 2*pi/k
    rho = 1/(2*sin(delta/2))
    middle = rho*cos(delta/2)-sqrt(3)/2-delta/10
    inner = rho-1-delta/10

    def radial(index, radius):
        return (radius*cos(index*delta), radius*sin(index*delta))

    border = [radial(i, rho) for i in range(1, k)]
    old = [radial(2*i+.5, middle) for i in range(ell)]+[radial(-1, inner)]
    prefix = []
    for j in range(ell):
        # A terminal position is used only for the current length.
        options = [(radial(0, rho-.5), {0}, True)] if not j else [
            (radial(2*j-1, inner), {j-1}, False),
            (radial(2*j-.5, middle), {j-1,j}, True)]
        for node, expected, extends in options:
            assert rho-2+EPS < dist(node,(0,0)) < rho*cos(delta/2)-EPS
            assert all(dist(node,other)>1+EPS for other in border+prefix)
            for threshold in (1-EPS,1+EPS):
                assert {i for i,y in enumerate(old) if dist(node,y)<threshold} == expected
            if extends:
                prefix.append(node)
    print(f'k={k}, ring paths checked for t=1..{ell-1}')


if __name__ == '__main__':
    exhaustive()
    for k in (101,151,201,501):
        scan(k)
        check_ring_paths(k)
