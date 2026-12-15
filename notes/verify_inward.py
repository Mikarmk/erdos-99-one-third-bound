"""Конечные проверки для inward-paths.md, all-depths.md и cone-paths.md.

Дроби проверяют запасы в неравенствах. Выборка Decimal проверяет
формулы для конуса, в том числе на длинных парах. Существование путей
и асимптотические утверждения требуют отдельного доказательства.
"""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product


def margins():
    close = F(11, 10)
    gamma = 10**9
    curvature = F(3, gamma)
    jump = F(1, 10**8)
    gain = F(1, 2 * 1000**2)
    extra = 2 * close / 50

    # Не более одного соседа с каждой стороны. Даже при b_z/b_y = 2
    # два запрещённых интервала не покрывают интервал выбора длины.
    normal, lateral = F(26, 100), F(96, 100)
    assert 1 - normal**2 > lateral**2
    assert (2 * normal)**2 + (close - lateral)**2 < 1
    assert 2 * F(4, 1000) < F(1, 50) - F(1, 100)

    # inward-paths, §§ 2–3. Скачок на границе активных точек,
    # кривизна, потери при малой разности высот и на поперечных рёбрах.
    assert 1 - (1 + F(6, 5)) / 16 >= F(3, 4)
    assert close**2 * (F(1, gamma**2) + F(1, gamma)) < curvature
    assert curvature + jump < gain
    assert curvature + jump < F(1, 8)
    assert curvature + extra < F(1, 16)

    # all-depths, §§ 3–6. Оценка для l > 1.1 после деления на l²
    # использует (l-1)/l >= 1/11 и 1/l <= 1.
    cap = F(1, 10**4)
    assert 16 - (F(1, 2) + close) >= 14
    assert 2 * close**2 / gamma < curvature
    assert (F(1, 2) - F(1, 16)) / 11 > F("1.04") * cap + 2 * cap**2 / gamma
    assert 1 / (1 - 16 * cap) < 2

    # cone-paths, §§ 2–5. Вместо sqrt(3)/2 используем нижнюю оценку 0.86.
    a = F(86, 100)
    assert a**2 < F(3, 4)
    kappa = F(1, 1000)
    scale = 10**13
    delta = F(1, 10**9)
    b = scale * delta**2
    assert b == F(1, 10**5)
    factor = (1 + 1 / a) * kappa
    coeff_s = 2 * factor / (1 - kappa)**2
    assert coeff_s < F("0.01")
    assert coeff_s + factor / kappa**2 < 3000
    assert (F(1, 4) + close * delta) / (1 - kappa) < normal
    assert F("1.01") * close < F("1.12")
    assert F("0.8") * F("1.12") < 1
    assert 3000 * close**2 / scale < F(4, 10**10) < gain
    assert F("0.79") / 16 > F("0.049") > extra + F(4, 10**10) * b
    assert F("0.01") * F("1.01")**2 + 3000 * delta**2 < F("0.02")
    assert (F(1, 2) - F("1.01") / 16) / 11 > (F("1.05") + F("0.02")) * b
    assert (2 + F(1, 2)) / (1 - 16 * b) < 3
    assert F("1.03") * (1 - a) / F("0.9") < F(1, 2)
    assert 4 * (a - F(2, 20) - F(2, 50)) > 2


def quadratic_identity():
    # Тождество (4) в inward-paths и (5) в all-depths, ось n_i = (1, 0).
    L = F(10**12)

    def data(z, t):
        return z - (z*z + t*t)/(2*L), 1 - z/L, -t/L

    count = 0
    for z, t, dz, dt, left, right in product(
        (1, F(11, 7)), (0, 10**5), (0, 1, F(-2, 3)),
        (-1, F(7, 5)), (0, F(1, 17)), (0, F(1, 19))
    ):
        h, u, v = data(z, t)
        k, w, r = data(z + dz, t + dt)
        dot = dz * (right*w - left*u) + dt * (right*r - left*v)
        assert dot == (k-h)*(right-left) - (dz*dz+dt*dt)*(left+right)/(2*L)
        count += 1
    return count


def cone_samples():
    kappa = D("0.001")
    tol = D("1e-52")
    count = 0
    for delta in (D("1e-9"), D("1e-12")):
        b = D(10**13) * delta**2

        def data(z, t):
            radius = (z*z + (delta*t/kappa)**2).sqrt()
            return z - kappa*radius, 1 - kappa*z/radius, -delta**2*t/(kappa*radius)

        for z, slope, dz, dt in product(
            (D(3).sqrt()/2, D(10), D(10**5)),
            map(D, ("-0.99", "-0.001", "0", "0.001", "0.99")),
            map(D, ("0", "1e-10", "0.25", "1", "1e6")),
            map(D, ("-1.1", "1.01", "1e8"))
        ):
            t = slope*z/delta
            h, u, v = data(z, t)
            k, w, r = data(z+dz, t+dt)
            s = k-h
            norm2 = dz*dz + dt*dt
            bound = D("0.01")*b*s*s + 3000*b*delta**2*norm2
            # Для фиксированной пары ошибка линейна по обеим амплитудам.
            for left, right in product((D(0), b*(1+z)), (D(0), b*(1+z+dz))):
                dot = dz*(right*w-left*u) + dt*(right*r-left*v)
                error = left*(dz*u+dt*v-s) + right*(s-dz*w-dt*r)
                assert abs(dot + error - s*(right-left)) <= tol
                assert -tol <= error <= bound + tol
                count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Для работы проверок запустите Python без -O.")
    margins()
    print("Точные проверки констант пройдены.")
    print("Квадратичная высота, точных проверок тождества —", quadratic_identity())
    with localcontext() as ctx:
        ctx.prec = 85
        print("Конус, выборочных проверок тождества и оценки (4) —", cone_samples())
