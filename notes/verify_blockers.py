"""Проверки §§ 8–9 essential-blockers.md и численных констант §§ 10–11 capacity-increments.md.

Запуск через python3 verify_blockers.py. Только стандартная библиотека.
Конечные проверки отдельных конфигураций не доказывают утверждения о всех упаковках.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction


def check_constants():
    # Границы для π следуют из формулы Мэчина и знакопеременного ряда arctan.
    def bounds(m):
        terms = [Fraction((-1) ** j, (2 * j + 1) * m ** (2 * j + 1))
                 for j in range(9)]
        return sum(terms[:-1]), sum(terms)

    p, q = bounds(5)
    r, s = bounds(239)
    pi_lo, pi_hi = 16 * p - 4 * s, 16 * q - 4 * r
    lo, hi = Fraction(1732050, 10**6), Fraction(1732051, 10**6)
    assert lo**2 < 3 < hi**2
    assert (pi_lo - Fraction(1, 4)) * lo > 5
    assert (pi_hi + Fraction(1, 4)) * hi < 6
    rho = Fraction(1, 50)
    a = lo / 2
    lower_bound = pi_lo/(3*hi) - Fraction(1, 2) - (2*rho*(2-a) + 4*rho**2)/a
    assert lower_bound > Fraction(1, 20)
    print("Нижняя оценка доли вне решёток при допуске 1/50", float(lower_bound))


def distance_squared(p, q):
    return sum((x-y)**2 for x, y in zip(p, q))


def angle(parameter):
    """Синус и косинус по тангенсу половины угла."""
    return 2*parameter/(1+parameter**2), (1-parameter**2)/(1+parameter**2)


def check_disks(left, right):
    a, half = D(3).sqrt()/2, D("0.5")
    b, cb = angle(left)
    g, cg = angle(right)
    height = b + g
    tolerance = D("1e-81")

    def interval(t):
        # Между правым краем левого диска и левым краем правого диска.
        return (half - cb + (1 - (t-b)**2).sqrt(),
                half + cg - (1 - (t-g)**2).sqrt())

    for j in range(17):
        x1, x2 = interval(height*j/16)
        if j in (0, 16):
            assert abs(x1-x2) < tolerance
        else:
            assert x1 > x2

    checked = 0
    for extra in (D("1e-20"), D("1e-8"), D(".01"), D(".5")):
        t = height*(1+extra)
        x1, x2 = interval(t)
        assert x1 < x2
        u = min((x2-x1)/32, b/16, g/16)
        A, B, C, E = (-cb, b), (0, 0), (1, 0), (1+cg, g)
        Bs, Cs = (1-cb, b), (cg, g)
        L = (half-cb+u, a+b+u/5)
        R = (half+cg-u, a+g-u/5)
        for blocker, first, second, reflected in ((L, A, B, Bs), (R, E, C, Cs)):
            assert distance_squared(blocker, reflected) < 1
            assert min(distance_squared(blocker, first),
                       distance_squared(blocker, second)) > 1
        for j in (1, 2, 3):
            x = x1 + j*(x2-x1)/4
            M = (x, a+t)
            assert min(distance_squared(M, L), distance_squared(M, R)) > 1
            assert distance_squared(M, Bs) > 1+2*a*g
            assert distance_squared(M, Cs) > 1+2*a*b
            assert min(distance_squared(M, B), distance_squared(M, C)) > 1+2*a*height
            assert abs(x-half) < 1-(1-t*t).sqrt()
            checked += 1
    return checked


if __name__ == "__main__":
    check_constants()
    with localcontext() as context:
        context.prec = 100
        values = [D(10)**(-k) for k in range(2, 29)]
        count = sum(check_disks(x, y) for x in values for y in values)
        print("Проверено положений между двумя дисками", count)
