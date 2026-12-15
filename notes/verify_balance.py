"""Численные проверки boundary-balance.md § 6 и local-rigidity.md §§ 2–5.

Запуск через python3 verify_balance.py. Только стандартная библиотека.
Конечные вычисления с плавающей точкой иллюстрируют аналитические оценки.
"""
from cmath import exp
from math import acos, asin, cos, fsum, hypot, pi, sin, sqrt


SIGNS = (1, -1, -1, 1, -1, 1, 1, -1)


def double_arcs(k, xi):
    """Решаем уравнение для половины обхода K-K делением пополам."""
    def gamma(beta, value):
        ell = asin(-value * sin(beta / 2))
        return 2 * asin(2 * sin(beta / 2) * cos(ell))

    left, right = 0.9 * pi / k, 1.1 * pi / k
    for _ in range(60):
        beta = (left + right) / 2
        if (k - 4) * beta + sum(gamma(beta, x) for x in xi) < pi:
            left = beta
        else:
            right = beta
    beta = (left + right) / 2
    return beta, tuple(gamma(beta, x) for x in xi)


def check_balance(m):
    length = 8 * m
    k = 2 * length + 4
    beta, (gamma1, _) = double_arcs(k, (-.8, -.8))
    alpha = acos(.8)
    swaps = []
    for angle, first in ((pi / 4 - alpha, -1), (pi / 4, 1), (pi / 4 + alpha, -1)):
        options = [j for j in range(length - 1)
                   if SIGNS[j % 8] == first and SIGNS[(j + 1) % 8] == -first]
        index = min(options, key=lambda j: abs(gamma1 / 2 + (j + 1) * beta - angle))
        swaps.append((index, first))
    assert len({i + offset for i, _ in swaps for offset in (0, 1)}) == 6

    def closure(values):
        beta, (g1, g2) = double_arcs(k, values)
        # Суммируем неизменённые блоки по факторизации, чтобы избежать потери точности.
        poly = (1 - exp(1j * beta)) * (1 - exp(2j * beta)) * (1 - exp(4j * beta))
        start = (g1 + beta) / 2
        other = (pi + g2 + beta) / 2
        terms = [1j * poly * exp(1j * (base + 8 * j * beta))
                 for base in (start, other) for j in range(m)]
        terms += [-4 * sign * sin(beta / 2) * exp(1j * (g1 / 2 + (j + 1) * beta))
                  for j, sign in swaps]
        signed = complex(fsum(t.real for t in terms), fsum(t.imag for t in terms))
        answer = -signed / (2 * sin(beta / 2))
        return answer.real, answer.imag

    xi = (-.8, -.8)
    for _ in range(10):
        xi = closure(xi)
    residual = hypot(*(x - y for x, y in zip(closure(xi), xi)))
    assert residual < 1e-10
    assert all(-.95 < x < -.75 for x in xi)
    norm2 = sum(x*x for x in xi)
    assert norm2 > 1
    print(f"{k:8d} {xi[0]:11.7f} {xi[1]:11.7f} {norm2:12.8f} {residual:12.2e}")


def check_row(k, m):
    """Величины в единицах 1/D. Середина диаметра взята за центр расширения."""
    assert k % 2 and 0 < k - pi*m < 2/m
    radius = 1 / (2 * sin(pi / k))
    diameter = 1 / (2 * sin(pi / (2 * k)))
    delta = diameter - m
    shift = radius * sin(pi / (2 * k))
    stretch = 1 / (1000 * diameter**2)
    outermost = hypot(shift, (m/2 - 1) * (1 + stretch))
    apex = hypot(shift + sqrt(3)/2, (m/2 - 1.5) * (1 + stretch))
    margin = diameter * (radius - 1 - max(outermost, apex))
    endpoint_gap = delta / 2 - (m - 2) * stretch / 2
    total_gap = (m - 2) * stretch + 2 * endpoint_gap
    assert endpoint_gap > stretch and margin > 1/200
    assert 1/30 <= delta * diameter <= .75
    assert abs(total_gap - delta) < 1e-14
    print(f"{k:8d} {m:8d} {diameter * total_gap:13.8f} {margin:12.8f}")


if __name__ == "__main__":
    print("Контуры с двумя двойными переходами")
    print("       k        xi_1        xi_2    сумма кв.      невязка")
    for blocks in (25, 100, 1000, 10000):
        check_balance(blocks)
    print("Строгое заполнение правильного контура")
    print("       k        m           D*G      D*запас")
    for size, steps in ((355, 113), (377, 120), (8165, 2599), (104703, 33328), (312689, 99532)):
        check_row(size, steps)
