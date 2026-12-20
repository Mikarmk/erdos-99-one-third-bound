"""Extract all surplus-one witnesses when the new supply is smaller."""
from collections import Counter
import sys
sys.dont_write_bytecode = True
from hall_scan import (EPS, Neighbors, dist, inside, lattice, matching, pi,
                       without_ring)


def witness(k):
    delta, rho, apothem, kept, z, fillings = without_ring(k, .05)
    old = fillings[1]
    near = Neighbors(old)
    index = {x:i for i,x in enumerate(old)}
    sizes = Counter()
    failures = 0
    for degree in range(60):
        nodes = []
        for n2, (u, v) in lattice(2*rho, pi*degree/180):
            p = z[0]+u, z[1]+v
            if n2 and inside(p,delta,apothem) and not any(kept.within(p,1+EPS)):
                nodes.append(p)
        if len(nodes) >= len(old):
            continue
        adj = [set() for _ in old]
        for j, node in enumerate(nodes):
            for pos in near.within(node,1+EPS):
                adj[index[pos]].add(j)
        nu, reached = matching(adj, range(len(nodes)))
        if nu == len(nodes):
            failures += 1
            continue
        neighbors = {i for i,row in enumerate(adj) if row & reached}
        assert len(reached)-len(neighbors) == len(nodes)-nu == 1
        assert all(not (row & reached) for i,row in enumerate(adj) if i not in neighbors)
        sizes[len(reached)] += 1
        print(f'{k=} angle={degree} gap={len(old)-len(nodes)} W={len(reached)} '
              f'N={len(neighbors)} radius={max(dist(nodes[i],z) for i in reached):.5f}')
    print(f'{k=} wins={sum(sizes.values())}, failures={failures}, sizes={dict(sizes)}')


if __name__ == '__main__':
    for k in (101, 151, 201):
        witness(k)
