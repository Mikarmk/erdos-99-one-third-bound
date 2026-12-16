"""Конечные проверки разрезов, замены границы и нагрузки в кольце.

Проверяем показатели, знаки при подсчёте по орбитам, а также
непересечение интервалов абсцисс для конкретных разбиений высоты.
Эти тесты не доказывают утверждения о конфигурациях при D -> infinity.
"""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product


def check_exponents():
    # Худший случай M=1 для kappa. M*kappa не зависит от M.
    k = F(1, 100000)
    mk = F(1, 100000)
    h, q, trim = F(".002"), F(".006"), F(".89")
    small, large = F(".92"), F(".93")
    intervals, inverse = F(".0005"), F(".0002")
    angle, tol, energy = F(".007"), F(".0005"), F(".04")
    frequency = F(".001")
    assert 6 * mk < 2 * (h - frequency)
    count = intervals + 6 * mk
    length = 1 + count + inverse - frequency
    assert large + count < length == F(".99976") < 1 - k
    assert h + large - 1 < -k
    assert h + k < trim < small
    assert trim - k > F(".84") and large < F(".95")
    assert large - 1 < -angle
    assert q - min(energy, angle) < -tol < -2 * k
    assert 2 * h - q < -k
    assert 1 - small + h + trim == F(".972") < 1 - k
    bad = h + 2 * q + max(F("1.90"), 1 + energy) - small
    assert bad == F(".994") and bad + k < 1 - k
    assert intervals + inverse < angle < F(".05") - h
    assert 1 - small + h + k < 1 - k
    # log(100/99) > .01, log(5/2) < 1 by the series for exp(1).
    assert large - small > F(".009")
    assert F(".009") * F(".01") > F(".00008") > k


def check_strip():
    # Базис (1,0), (1/2,sqrt(3)/2). Координата высоты в единицах a.
    # На каждом уровне j отрезок по абсциссе [0,L) содержит L узлов.
    # У целочисленного наклона переноса по уровням границы полуоткрытые.
    total = 0
    for level, jump, width, offset in product(
        (F(0), F(1, 5), F(-7, 4)), range(-6, 7), (3, 10, 23), (F(0), F(1, 3))
    ):
        score = 0
        for j in range(-10, 11):
            sign = int(j >= level) - int(j >= level + jump)
            if sign:
                for i in range(-10, width + 10):
                    x = i + F(j, 2) + offset
                    if 0 <= x < width:
                        score += sign
        assert score == width * jump
        total += 1
    return total


def check_seams():
    # Тождество перед последней оценкой G и запас при общей поправке b.
    total = 0
    for p, slope, x, t in product(
        (F(1, 100), F(1, 1000)), (-1, 0, 1), (-50, 0, 50), (2, 5)
    ):
        gamma = p / 100
        alpha = slope * gamma / 10
        left = -t / (gamma + alpha)
        right = t / (gamma - alpha)
        flux = (-left) * (gamma * x - 4 * p) + right * (-gamma * x - 4 * p)
        assert flux == -4 * p * (right - left) - x * alpha * (right - left)
        error = p**2 / 1000
        assert 10 * p - gamma * (1 + p) > 9 * p
        assert (1 - 3 * error) ** 2 + 19 * p**2 > 1
        total += 1
    return total


def check_outer_row():
    # § 8.2. Проверяем строгую потерю < 1 при V² < 3/4.
    # На самом пороге потеря точно равна 1.
    with localcontext() as ctx:
        ctx.prec = 60
        for index in range(1, 1501):
            v2 = D(index) / 2000
            c = (1 - v2).sqrt()
            loss = 2 * v2 / (1 + c)
            assert abs(loss - 2 * (1 - c)) < D("1e-55")
            assert (loss < 1) == (index < 1500)
        assert loss == 1
        assert D(".92") ** 2 > D(".75")
        assert 1 - D(".1") ** 2 > D(".95") ** 2
        # § 9.4. Границы для разности глубин и двух шагов.
        a = D(".75").sqrt()
        assert 11 / (2 * D("3.1415")) - a < D(".886")
        assert 11 / (2 * D("3.1416")) > D("1.74")
        for vertical, horizontal in [(".886", ".463"), (".843", ".537"), (".043", ".999")]:
            assert D(vertical) ** 2 + D(horizontal) ** 2 < 1
        assert D(".886") - D(".843") == D(".043")
        assert D("1.74") / a > 2 / D(".999")


def check_half_step():
    """§ 10.3. Сравнение границ при обоих концах полушага."""
    with localcontext() as ctx:
        ctx.prec = 60
        a = D(".75").sqrt()
        assert 1 - a < D(".134")
        assert 3 / (2 + 2 * a) < 2 * a
        assert D("1.134") - D(".5") < a
        for index in range(501):
            t = D(index) / 1000
            error = 1 - (1 - t*t).sqrt()
            zero = error**2 + (1 - t)**2
            half = (D(".5") + error)**2 + (a - t)**2
            assert abs(zero - (1 + 2*error - 2*t)) < D("1e-55")
            assert abs(half - (1 + 3*error - 2*a*t)) < D("1e-55")
            if index:
                assert zero < 1 and half < 1
        for j in range(1, 1001):
            b = D(j) / 1000
            assert (1-b)**2 + b*b/3 < 1


def check_chain():
    with localcontext() as ctx:
        ctx.prec = 60

        def loss(s):
            return 1 - (1 - s * s).sqrt()

        total = 0
        for size in range(2, 7):
            for increments in product((1, 2, 4), repeat=size):
                steps = [D(t) / 1000 for t in increments]
                drop = sum(steps)
                for margin in (D(0), D(".01")):
                    delta_loss = loss(drop + margin)
                    abscissa = size - sum(map(loss, steps))
                    assert size - delta_loss < abscissa <= size
                    for j in (size - 1, size, size + 1):
                        assert not j - 2 * delta_loss <= abscissa <= j - delta_loss
                    total += 1
        return total


def check_cyclotomic_spans():
    """Проверка § 4 exterior-exchange-hypothesis.md для нечётных k до 15."""

    def divide(a, b):
        # Деление на монический многочлен. Коэффициенты от младших к старшим.
        rem = a[:]
        deg = len(b) - 1
        assert b[-1] == 1
        quotient = [0] * (len(a) - deg)
        for i in reversed(range(len(quotient))):
            factor = rem[i + deg]
            quotient[i] = factor
            for j, coeff in enumerate(b):
                rem[i + j] -= factor * coeff
        return quotient, rem[:deg]

    phi = {}
    total = 0
    for k in range(1, 16, 2):
        poly = [-1] + [0] * (k - 1) + [1]
        for j in range(1, k):
            if k % j == 0:
                poly, rem = divide(poly, phi[j])
                assert not any(rem)
        phi[k] = poly
        if k == 1:
            continue
        p = next(j for j in range(2, k + 1) if k % j == 0)
        minimum = k
        # Ненулевой многочлен со значениями коэффициентов 0,1 и a_0=1.
        # Начальные нули можно убрать без изменения размаха.
        for mask in range(1, 1 << k, 2):
            coeff = [(mask >> j) & 1 for j in range(k)]
            _, rem = divide(coeff, poly)
            total += 1
            if not any(rem):
                minimum = min(minimum, mask.bit_length() - 1)
        assert minimum == k - k // p
        assert minimum // 2 >= (k + 2) // 3
    return total


def check_turn_identity():
    """Знаки в (16a) annular-load-hypothesis.md в рациональных координатах."""
    total = 0
    for t, bx, by, fx, fy in product((F(1, 12), F(1, 20)), range(-3, 4),
                                      range(-3, 4), range(-3, 4), range(1, 5)):
        c = (1 - t * t) / (1 + t * t)
        s = 2 * t / (1 + t * t)
        # Внутренняя нормаль (0,1), касательные (c,-s) и (c,s).
        # b справа от вершины получается вычитанием J F из b слева.
        ax, ay = bx + fy, by - fx
        previous = -bx * c + by * s
        current = -ax * c - ay * s
        assert current - previous == -s * (ay + by) - c * fy
        total += 1
    return total



if __name__ == "__main__":
    check_exponents()
    check_outer_row()
    check_half_step()
    print("Проверены показатели степеней, потеря длины и сдвиг на полшага.")
    print("Проверено полос", check_strip())
    print("Проверено пар наклонных разрезов", check_seams())
    print("Проверено цепочек", check_chain())
    print("Проверено многочленов", check_cyclotomic_spans())
    print("Проверено тождеств для поворота", check_turn_identity())
