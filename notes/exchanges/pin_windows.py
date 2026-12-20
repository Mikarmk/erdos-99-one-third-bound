"""Hall witnesses on a proper subset of the two-corner example, over all rotations."""
import sys
from math import cos, dist, pi, sin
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


def scan(k):
    border, old, new, opposite, rho = polygon_test(k, verbose=False)
    # Any omitted core, including after a rotation, has radius <= rho-4.
    window = [x for x in new if dist(x,(0,0)) > rho-3+2*EPS]
    nearby = Neighbors(window)
    index = {x:i for i,x in enumerate(window)}
    assert len(index) == len(window) < len(new)
    total = single = collective = 0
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
                assert len(w) >= 2
                if example is None:
                    example = (rotation, kept, sorted(w), sorted(neighbors))
    print(f'k={k}, window={len(window)}, cases={total}, '
          f'isolated={single}, deficient after dropping isolated={collective}')
    if example is not None:
        print('  first (rotation, kept, W, N) =',example)


if __name__ == '__main__':
    exhaustive()
    for k in (101,151,201,501):
        scan(k)
