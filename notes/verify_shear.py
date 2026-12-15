"""Проверка геометрии и совместного сдвига из shear.md.

В каждом из трёх рядов сохраняем 1201 позицию около стыка и группы W.
Пропускаем два длинных регулярных участка с повторяющейся геометрией.
Для локальных разностей используем настоящий угловой шаг, а в формуле
(4) — индексы полного цикла. Конечная проверка не заменяет доказательство.
"""

from decimal import Decimal as F, getcontext
from functools import lru_cache

getcontext().prec = 100
PI = F("3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117067")
A = F("0.75").sqrt()
TOL = F("1e-80")


@lru_cache(maxsize=None)
def sin_small(x):
    assert abs(x) < F("1e-7")
    total = term = x
    for j in range(1, 10):
        term *= -x * x / (2 * j * (2 * j + 1))
        total += term
    return total


def cos_small(x):
    return 1 - 2 * sin_small(x / 2) ** 2


def atan_small(x):
    assert abs(x) < F("1e-7")
    return sum((-1)**n * x**(2*n + 1) / (2*n + 1) for n in range(10))


def check(k):
    theta = PI / k
    R = F("0.5") / sin_small(theta)
    B = R * cos_small(theta)
    D = 2 * R * cos_small(theta / 2)
    q = 1 / D.sqrt()
    b = 1 + D**-5
    mid, n = 600, 1201
    assert k > n and k % 2 == 1
    bases = [0, 1, 4, 1]
    depth = [[B-R] * n] + [[F(0)] * n for _ in range(3)]
    correction = [[F(0)] * n for _ in range(4)]

    def full_index(i):
        if i < 300:
            return i
        if i < 900:
            return i - mid + 2 * ((k - 1) // 4)
        return i + k - n

    def angle(level, i, other, j):
        # Приводим только разность угловых номеров, сохраняя чётность.
        steps = (2 * (j-i) + bases[other] - bases[level] + n) % (2*n) - n
        assert abs(steps) <= 8
        return steps * theta + correction[other][j] - correction[level][i]

    def distance(level, i, other, j):
        x, y = depth[level][i], depth[other][j]
        phi = angle(level, i, other, j)
        return ((x-y)**2 + 4*(B-x)*(B-y)*sin_small(phi/2)**2).sqrt()

    def across(level, i, other):
        offset = bases[level] - bases[other]
        return [(i + (offset + sign)//2) % n for sign in (-1, 1)]

    def vector(level, i, other, j):
        # Вектор ко второй точке в осях по касательной и радиусу внутрь.
        phi = angle(level, i, other, j)
        v = depth[other][j]
        return (B-v)*sin_small(phi), v-depth[level][i] + 2*(B-v)*sin_small(phi/2)**2

    def set_lower(level, i):
        if level == 1:
            depth[level][i] = A + (F("0.9")/D if i in (0, n-1) else b-1)
            return
        parent, = [j for j in across(level, i, level-1) if j % 2]
        phi = angle(level, i, level-1, parent)
        v = depth[level-1][parent]
        root = (b*b - ((B-v)*sin_small(phi))**2).sqrt()
        depth[level][i] = v + 2*(B-v)*sin_small(phi/2)**2 + root

    def seam(level, t):
        correction[level][0], correction[level][-1] = t/R, -t/R
        set_lower(level, 0)
        set_lower(level, n-1)
        return distance(level, 0, level, n-1) - b

    spreads = []
    blockers = [0] * n
    for level in (1, 2, 3):
        lo, hi = F(0), 2*level/D
        assert seam(level, lo) < 0 < seam(level, hi)
        for _ in range(300):
            t = (lo + hi) / 2
            if seam(level, t) > 0:
                hi = t
            else:
                lo = t
        assert abs(seam(level, t)) < TOL
        assert abs(D*t - A*level) < F("0.01")
        for i in range(2, n-1, 2):
            set_lower(level, i)
        for i in range(1, n-1, 2):
            # Внутреннее пересечение окружностей около соседних L.
            x, y = vector(level, i-1, level, i+1)
            chord = (x*x + y*y).sqrt()
            height = (b*b - chord*chord/4).sqrt()
            u, v = x/2 - y*height/chord, y/2 + x*height/chord
            radial = B - depth[level][i-1] - v
            correction[level][i] = atan_small(u/radial) - angle(level, i-1, level, i)
            depth[level][i] = B - (radial*radial + u*u).sqrt()

        lower = depth[level][::2]
        spreads.append((max(lower) - min(lower))/q)
        assert spreads[-1] < (F("0.001"), F("0.3"), F("0.7"))[level-1]
        assert max(abs(v) for v in correction[level])*R*D < 4
        assert max(abs(v-level*A) for v in depth[level]) < F("0.01")
        for i in range(n):
            assert abs(distance(level, i, level, (i+1) % n) - b) < TOL
            assert distance(level, i, level, (i+2) % n) > F("1.9")
            if i % 2:
                for j in (i-1, i+1):
                    assert 1 < (depth[level][i]-depth[level][j])/q < 5
            for j in across(level, i, level-1):
                d = distance(level, i, level-1, j)
                assert d > 1
                if level == 1:
                    x, y = vector(0, j, 1, i)
                    deficit = 1 - x*x - (y-1/R)**2
                    assert (deficit > 0) == (i % 2 == 0)
                    if deficit > 0:
                        assert deficit*D > F("0.9")
                        blockers[j] += 1
                elif i % 2 == 0 and j % 2:
                    assert abs(d-b) < TOL
                else:
                    assert d > 1 + q/2
    assert blockers == [2] + [1]*(n-1)

    group = {mid-1, mid, mid+1}

    def displacement(level, i, index):
        # Коэффициенты сдвига, умноженные на D. В (4) C=8, M=450, r=3.
        assert index % 2 == i % 2
        if level == 1 and i in group:
            phi = angle(1, i, 0, mid)
            return -4*sin_small(phi), 4*cos_small(phi)
        if level == 2:
            offset = F(index-k) if index >= k-3 else -F(3*index)/(k-3)
            tangent = 10 + 450*q*offset
            normal = (10 if i % 2 == 0 else -10) if index >= k-2 else (0 if i % 2 == 0 else 2)
            assert tangent*tangent + normal*normal < 15**2
            return tangent, F(normal)
        return F(0), F(0)

    min_side, min_diag = F(100), F(100)
    for level in (1, 2, 3):
        for i in range(n):
            pairs = [(level, (i+1) % n)]
            pairs.extend((level-1, j) for j in across(level, i, level-1))
            for other, j in pairs:
                if distance(level, i, other, j) > 1+40/D:
                    continue
                x, y = vector(level, i, other, j)
                phi = angle(level, i, other, j)
                if level == other == 2:
                    assert abs(y) <= 8*q and abs(phi) <= 8/D
                    if i != n-1:
                        assert (-1)**i * y > q
                # На разрыве сохранённых интервалов проверяем оба конца пропуска.
                step = (j-i+mid) % n - mid
                for index in {full_index(i), (full_index(j) - step) % k}:
                    u, v = displacement(level, i, index)
                    s, t = displacement(other, j, (index+step) % k)
                    du = s*cos_small(phi) - t*sin_small(phi) - u
                    dv = s*sin_small(phi) + t*cos_small(phi) - v
                    gain = x*du + y*dv
                    assert gain >= -TOL
                    assert (x+du/D)**2 + (y+dv/D)**2 > 1
                    if level == other == 2:
                        min_side = min(min_side, gain/q)
                    if other != level and level >= 2:
                        min_diag = min(min_diag, gain)
                    if level == 1 and other == 0 and j == mid:
                        # В осях первой точки вершина идёт к центру на 1/R.
                        rx = x + du/D - sin_small(phi)/R
                        ry = y + dv/D + cos_small(phi)/R
                        assert rx*rx + ry*ry > 1
    assert 0 < min_side < 100 and 0 < min_diag < 100
    print(f"k={k}, разбросы {[round(float(r), 6) for r in spreads]}, "
          f"минимумы по ряду и диагоналям {min_side:.6f}, {min_diag:.6f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Включите assert, запустив Python без -O")
    for size in (10**9+1, 10**11+1, 10**12+1):
        check(size)
