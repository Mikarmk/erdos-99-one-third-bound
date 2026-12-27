"""Конечные проверки к lattice-exchange.md. Запуск python3 notes/verify_lattice_exchange.py."""

from collections import deque
from itertools import combinations, product
from math import ceil, cos, dist, hypot, pi, sin, sqrt


def subsets(items):
    items = tuple(items)
    for size in range(len(items) + 1):
        for part in combinations(items, size):
            yield set(part)


def matching(adj, right):
    """Максимальное паросочетание и старые вершины, которые можно освободить."""
    right = set(right)
    left_match, right_match = {}, {}
    for start in range(len(adj)):
        queue = deque([start])
        parent = {}
        while queue:
            u = queue.popleft()
            for v in adj[u]:
                if v in parent:
                    continue
                parent[v] = u
                if v in right_match:
                    queue.append(right_match[v])
                    continue
                while True:
                    u = parent[v]
                    old = left_match.get(u)
                    left_match[u], right_match[v] = v, u
                    if u == start:
                        break
                    v = old
                queue.clear()
                break

    rev = {v: [] for v in right}
    for u, row in enumerate(adj):
        for v in row:
            rev[v].append(u)
    reachable = right.difference(right_match)
    queue = deque(reachable)
    while queue:
        v = queue.popleft()
        for u in rev[v]:
            if u in left_match and left_match[u] not in reachable:
                reachable.add(left_match[u])
                queue.append(left_match[u])
    assert len(set(left_match.values())) == len(left_match)
    assert all(v in adj[u] for u, v in left_match.items())
    return len(left_match), reachable


def check_matching():
    """Проверяем (8) и все удаления старой вершины прямым перебором подмножеств."""
    count = 0
    for a, b in product(range(4), repeat=2):
        right = set(range(b))
        for mask in range(1 << (a * b)):
            adj = [{v for v in right if mask & (1 << (b * u + v))} for u in range(a)]
            pairs = [(len(w), set().union(*(adj[u] for u in w)))
                     for w in subsets(range(a))]
            nu, reachable = matching(adj, right)
            assert max(s - len(n) for s, n in pairs) == a - nu
            for p in right:
                best = max(s + len(right - {p} - n) for s, n in pairs)
                assert best == b - 1 + a - nu + int(p not in reachable)
            count += 1
    return count


def norm2(i, j):
    return i * i + i * j + j * j


def lattice_disk(radius_squared):
    bound = ceil(sqrt(4 * radius_squared / 3))
    return [(i, j) for i, j in product(range(-bound, bound + 1), repeat=2)
            if norm2(i, j) <= radius_squared]


def check_hexagon():
    steps = set(lattice_disk(1)) - {(0, 0)}
    values = [norm2(sum(i for i, j in s), sum(j for i, j in s)) for s in subsets(steps)]
    assert len(values) == 64 and max(values) == 4
    for i, j in set(lattice_disk(4)) - {(0, 0)}:
        # Пересечения окружностей радиуса 1 в узлах (0,0) и (i,j).
        hits = sum(norm2(x - i, y - j) == 1 for x, y in steps)
        assert hits == (1 if norm2(i, j) == 4 else 2)


def xy(radius, angle):
    return radius * cos(angle), radius * sin(angle)


def check_example():
    k = 101
    delta = 2 * pi / k
    rho = 1 / (2 * sin(delta / 2))
    a = sqrt(3) / 2
    g = 1 + rho**-2
    limit = ((rho - 3) / g)**2
    assert 169 < limit < 170
    # Вершину p_{k-1} ставим на положительную полуось. Решётку ядра поворачиваем вместе с ней.
    boundary = [xy(rho, j * delta) for j in range(k)]
    last = (rho - 1 - delta / 10, 0)
    ring = [xy(rho * cos(delta / 2) - a - delta / 10, (2 * j + 1.5) * delta)
            for j in range(k // 2)]
    c, s = cos(delta), sin(delta)
    core = [(g * (x * c - y * s), g * (x * s + y * c))
            for x, y in ((i + j / 2, a * j) for i, j in lattice_disk(169))]
    rest = ring + core
    old = boundary + rest + [last]
    assert (len(core), len(old), len(lattice_disk(211))) == (613, 765, 769)
    assert sqrt(211) < rho * cos(delta / 2)
    assert min(dist(old[i], old[j]) for i in range(k, len(old)) for j in range(i)) > 1 + 1e-8
    print(f'k={k}, ядро {len(core)}, всего {len(old)}, узлов до нормы 211 — 769.')
    print(f'Диаметры {2*rho*cos(delta/4):.10f} и не более {2*sqrt(211):.10f}.')

    z, w = (rho - 1 / rho, 0), (rho - 1 / rho - 1, 0)
    assert abs(dist(z, w) - 1) < 1e-12
    assert all(abs(dist(z, boundary[i]) - 1) < 1e-12 for i in [1, -1])
    assert min(dist(z, p) for p in boundary[2:-1]) > 1.5
    assert min(dist(w, p) for p in boundary) > 1.05
    assert dist(last, z) < 1 and dist(last, w) < 1
    margin = min(dist(x, u) - 1 for x in rest for u in [z, w])
    assert margin > 0.3
    print(f'У пары z,w запас до прочего заполнения {margin:.8f}.')

    # Дополнительная численная проверка (10), не требуется для строгого свидетеля w.
    # Неясные расстояния до контура отбрасываем, до Y считаем конфликтами.
    normals = [xy(1, (j + 0.5) * delta) for j in range(k)]
    tol = 1e-9
    adj = []
    radial_witness = False
    for i, j in lattice_disk(ceil(4 * rho**2)):
        if (i, j) == (0, 0):
            continue
        x, y = z[0] + i + j / 2, a * j
        if hypot(x, y) >= rho or any(x*u+y*v >= rho*cos(delta/2)-tol for u, v in normals):
            continue
        if any(dist((x, y), p) <= 1 + tol for p in boundary[1:]):
            continue
        adj.append({v for v, point in enumerate(rest) if dist((x, y), point) <= 1 + tol})
        if (i, j) == (-1, 0):
            assert not adj[-1]
            radial_witness = True
    nu, _ = matching(adj, range(len(rest)))
    assert radial_witness and len(adj) > nu
    print(f'Радиальная решётка, консервативный подсчёт. Узлов {len(adj)}, '
          f'пар {nu}, дефицит {len(adj)-nu}.')


if __name__ == '__main__':
    check_hexagon()
    print('Проверены 64 суммы направлений и пересечения единичных окружностей.')
    print('Двудольных графов с проверкой каждого удаления —', check_matching())
    check_example()
