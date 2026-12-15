"""Проверка расчётов supported-model.md на конечных участках кольца.

Используем настоящий угловой шаг 2π/k, но сокращаем середину регулярной
дуги, где все столбцы одной чётности одинаковы. Удаляется чётное число
столбцов. Не вычисляем координаты в общей системе сокращённого кольца:
в проверках участвуют только местные угловые разности. От стыка радиусы
зависят на расстоянии не более 5ℓ позиций, поэтому обработаны и сам стык,
и переход к регулярной части. Численный тест не заменяет доказательство.
"""

from decimal import Decimal as F, getcontext
from functools import lru_cache
from math import atan2

getcontext().prec = 100
PI = F("3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117067")
A = F("0.75").sqrt()
TOL = F("1e-80")


@lru_cache(maxsize=None)
def sin_small(x):
    """Только малые углы, не больше 10^(-7) по модулю."""
    assert abs(x) < F("1e-7")
    total = term = x
    for j in range(1, 10):
        term *= -x * x / (2 * j * (2 * j + 1))
        total += term
    return total


def cos_small(x):
    return 1 - 2 * sin_small(x / 2) ** 2


def check_disk(vectors, radius):
    """Полуплоскости ориентированных сторон относительно начала координат."""
    # Обычная арифметика только для порядка углов. Знаки и расстояния
    # для каждой стороны затем проверяются в Decimal.
    ordered = sorted(vectors, key=lambda v: atan2(float(v[1]), float(v[0])))
    for p, q in zip(ordered, ordered[1:] + ordered[:1]):
        dx, dy = q[0] - p[0], q[1] - p[1]
        cross = p[0] * q[1] - p[1] * q[0]
        assert cross > 0 and cross**2 > radius**2 * (dx**2 + dy**2)
        for v in ordered:
            if v != p and v != q:
                assert dx * (v[1] - p[1]) - dy * (v[0] - p[0]) > 0


def check(k):
    theta = PI / k
    R = F("0.5") / sin_small(theta)
    B = R * cos_small(theta)
    D = 2 * R * cos_small(theta / 2)
    M = int(D ** (F(1) / 3) / 101)
    assert (101 * M) ** 3 <= D < (101 * (M + 1)) ** 3 and M >= 6
    m = 12 * M + 6
    ncol = 2 * m + 1
    assert k % 2 == 1 and ncol < k
    eps = D**-5
    b = 1 + eps
    eta = 1 / D
    assert eps < min(D**-4, eta / (10 * k * M))
    q = [(F(j) / D).sqrt() for j in range(M + 1)]
    t = [F(0), F("1.2") * theta] + [4 * F(j) / D for j in range(2, M + 1)]

    def base(level):
        return 0 if not level else (1 if level % 2 else 4)

    def adjust(level, j):
        if j == 0:
            return t[level] / R
        if j == 2 * m:
            return -t[level] / R
        return F(0)

    def angle(level, j, other, i):
        # Приводим только разность локальных индексов по модулю ncol.
        raw = 2 * (i - j) + base(other) - base(level)
        steps = (raw + ncol) % (2 * ncol) - ncol
        assert abs(steps) <= 3
        return steps * theta + adjust(other, i) - adjust(level, j)

    def from_parent(v, phi):
        radius = B - v
        root = (b**2 - (radius * sin_small(phi)) ** 2).sqrt()
        return v + 2 * radius * sin_small(phi / 2) ** 2 + root

    def length(x, y, phi):
        return ((x - y) ** 2 + 4 * (B - x) * (B - y) * sin_small(phi / 2) ** 2).sqrt()

    def across(level, j, other):
        # Два ближайших до поправки к углу, включая стык.
        offset = base(level) - base(other)
        return tuple((j + (offset + sign) // 2) % ncol for sign in (-1, 1))

    rows = [[B - R] * ncol]
    for level in range(1, M + 1):
        row = [None] * ncol
        for j in range(0, ncol, 2):
            if level == 1:
                row[j] = A + (F("0.9") * theta if j in (0, ncol - 1) else eps)
            else:
                parent, = [i for i in across(level, j, level - 1) if i % 2]
                row[j] = from_parent(rows[-1][parent], angle(level, j, level - 1, parent))
        for j in range(1, ncol, 2):
            row[j] = max(from_parent(row[i], angle(level, j, level, i)) for i in (j - 1, j + 1))
        assert max(abs(v - level * A) for v in row) < F("0.01")
        rows.append(row)

    def edge(level, j, other, i):
        return length(rows[level][j], rows[other][i], angle(level, j, other, i))

    def vec(level, j, other, i):
        """Касательная и внутренняя радиальная компоненты без вычитания больших чисел."""
        phi = angle(level, j, other, i)
        y = rows[other][i]
        return ((B - y) * sin_small(phi),
                y - rows[level][j] + 2 * (B - y) * sin_small(phi / 2) ** 2)

    def depth(level, j):
        # Нормали сторон имеют нечётные угловые номера.
        phi = abs(adjust(level, j))
        if base(level) % 2 == 0:
            phi = theta - phi
        v = rows[level][j]
        return v + 2 * (B - v) * sin_small(phi / 2) ** 2

    max_e = max_gap = max_slope = F(0)
    min_diag = F(1000)
    support_checked = pairs = 0
    blockers = [0] * ncol
    for level in range(1, M + 1):
        row = rows[level]
        if level + 2 <= M:
            e = max(abs(row[i] + 2 * A - rows[level + 2][i]) for i in range(0, ncol, 2))
            max_e = max(max_e, e / q[level])
            assert e < 200 * q[level]
        for j in range(ncol):
            right = (j + 1) % ncol
            d = edge(level, j, level, right)
            assert 1 < d <= 1 + 25000 * q[level] ** 2
            max_gap = max(max_gap, (d - 1) / q[level] ** 2)
            if right:
                diff = abs(row[j] - row[right])
                max_slope = max(max_slope, diff / q[level])
                assert F("1.5") * q[level] <= diff <= 215 * q[level]
            else:
                assert abs(row[j] - row[0]) <= 60 * q[level] ** 2
            previous = across(level, j, level - 1)
            for i in previous:
                pairs += 1
                d = edge(level, j, level - 1, i)
                assert 1 < d <= 1 + 1000 * q[level]
                if level == 1:
                    phi = angle(level, j, 0, i)
                    blocked = length(row[j], B - R + 1 / R, phi) < 1
                    assert blocked == (j % 2 == 0)
                    blockers[i] += int(blocked)
                elif j % 2 == 0 and i % 2:
                    assert abs(d - b) < TOL
                else:
                    min_diag = min(min_diag, (d - 1) / q[level - 1])
            if level == M:
                continue
            following = across(level, j, level + 1)
            same = [vec(level, j, level, i) for i in ((j - 1) % ncol, right)]
            lower = [vec(level, j, level - 1, i) for i in previous]
            upper = [vec(level, j, level + 1, i) for i in following]
            if j % 2:
                side = level + 1
                anchor = next(i for i in following if i % 2 == 0)
            elif level > 1:
                side = level - 1
                anchor = next(i for i in previous if i % 2)
            else:
                side, anchor = 0, previous[0]
            assert edge(level, j, side, anchor) <= 1 + 25000 * M / D
            check_disk(same + [vec(level, j, side, anchor)], q[level] / 4)
            check_disk(same + lower + upper, F("0.5"))
            support_checked += 1
    assert blockers[0] == 2 and all(count == 1 for count in blockers[1:])

    # § 8. Меняем только L_{1,m-1}. Все углы вычислены для исходного k.
    j = 2 * m - 2
    step = 20 / (R * D * D.sqrt())
    shifted = rows[1][j] + 3 / D

    def moved(other, i, reflection=False):
        y = rows[other][i] + (1 / R if reflection else 0)
        return length(shifted, y, angle(1, j, other, i) - step)

    left = (moved(1, j - 1)**2 - edge(1, j, 1, j - 1)**2) * D * D.sqrt()
    right = (moved(1, j + 1)**2 - 1) * D
    reflected = (moved(0, j, reflection=True)**2 - 1) * D
    assert left > 16 and right > 2 and reflected > F("1.6")
    assert length(rows[1][j], B - R + 1 / R, angle(1, j, 0, j)) < 1
    for level in (0, 2):
        for i in across(1, j, level):
            assert moved(level, i) > 1
    print(f"k={k}, §8: left={left:.5f}, right={right:.5f}, reflected={reflected:.5f}")

    starts = list(range(10 * M + 2, ncol - 10 * M, 2))
    assert starts
    seen = set()
    for start in starts:
        j = start
        for level in range(1, M // 2):
            direction = -1 if base(level) == 1 else 1
            u, end = j + direction, j + 2 * direction
            assert (level, j) not in seen and (level, u) not in seen
            seen.update([(level, j), (level, u)])
            assert abs(edge(level, j, level, u) - b) < TOL
            assert abs(edge(level, u, level + 1, end) - b) < TOL
            assert depth(level, j) < depth(level, u) < depth(level + 1, end)
            assert abs(abs(angle(level, j, level + 1, end)) - theta) < TOL
            direct = edge(level, j, level + 1, end)
            assert 1 < direct < 1 + 1000 * q[level]
            assert depth(level + 1, end) - depth(level, j) > F("0.8")
            j = end
        assert (M // 2, j) not in seen
        seen.add((M // 2, j))
        assert depth(M // 2, j) >= A * M / 3
    assert 2 * k * M * eps < eta
    print(f"k={k}, M={M}, columns={ncol}, pairs={pairs}, supports={support_checked}, "
          f"paths={len(starts)}, max E/q={max_e:.4f}, max Δ/q={max_slope:.4f}, "
          f"max horizontal gap/q²={max_gap:.4f}, min other diagonal gap/q={min_diag:.4f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Включите assert, запустив Python без -O")
    for sides in (10**9 + 1, 10**11 + 1, 10**12 + 1):
        check(sides)
