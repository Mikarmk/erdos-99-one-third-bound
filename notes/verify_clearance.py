"""Проверки для § 4.1 clearance-gap.md. Запуск через python3 verify_clearance.py.

Полиномиальное тождество проверяется точно. Запасы в конечных примерах
считаются с плавающей точкой и не доказывают асимптотическую оценку.
"""

from cmath import exp
from fractions import Fraction
from math import cos, pi, sin, sqrt


def profile(e):
    a = Fraction(1, 2) - e / 8
    b = Fraction(1, 2) + e
    return [x + e**2 / 8 for x in (a, -a, a, b, 0, 0, b, a, -a, a)]


def side_budget(chain):
    extended = [0, *chain, 0]
    return sum((y - x)**2 for x, y in zip(extended, extended[1:])) - 2 * sum(chain)


def verify_identity():
    # Обе части имеют степень не выше четырёх. Достаточно пяти значений.
    for i in range(-2, 3):
        e = Fraction(i)
        y = profile(e)
        expected = 5 * e / 8 + 9 * e**2 / 16 + e**4 / 32
        assert side_budget(y[::2]) == side_budget(y[1::2]) == expected


def margins(k):
    """Минимальные запасы для квадратов сторон и двух самых длинных хорд."""
    assert k % 2 == 1 and k > 25
    delta = 2 * pi / k
    radius = 1 / (2 * sin(delta / 2))
    values = profile(sqrt(delta))
    tangent = {}

    def y(j):
        return values[j] if 0 <= j < len(values) else 0.0

    for start in (0, 1):
        share = side_budget(values[start::2]) / 6
        v = 0.0
        for j in range(start - 2, len(values), 2):
            v += (share + y(j) + y(j + 2) - (y(j) - y(j + 2))**2) / 2
            if j + 2 < len(values):
                tangent[j + 2] = v
        assert abs(v) < 1e-12

    def displacement(j):
        radial = (-1)**j * exp(1j * j * delta / 2)
        return radial * (-delta * y(j) + 1j * delta**2 * tangent.get(j, 0.0))

    def margin(j, step):
        # Считаем изменение квадрата напрямую, без вычитания двух больших чисел.
        direction = (-1)**j * exp(1j * (2 * j + step) * delta / 4)
        chord = direction * (1j if step == 2 else -2 * radius * cos(step * delta / 4))
        change = displacement(j + step) - displacement(j)
        diff = 2 * (chord.conjugate() * change).real + abs(change)**2
        if step == 2:
            return diff
        original_gap = 0 if step == 1 else 4 * radius**2 * sin(delta) * sin(delta / 2)
        return original_gap - diff

    return tuple(min(margin(j, step) for j in range(-step, len(values)))
                 for step in (2, 1, 3))


if __name__ == "__main__":
    verify_identity()
    print("Тождество для обеих цепей выполнено точно.")
    print("       k       сторона       диаметр      хорда 3")
    for size in (501, 1001, 2001, 5001, 10001, 50001, 100001, 1000001):
        gaps = margins(size)
        assert min(gaps) > 0
        print(f"{size:8d}", *(f"{value:13.6e}" for value in gaps))
