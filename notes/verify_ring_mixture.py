"""Целочисленная проверка неравенств из §§ 3 и 6 ring-mixture.md.

Запуск из каталога проекта командой python3 verify_ring_mixture.py
Требуется Python 3.8 или новее. Используется стандартная библиотека.
"""
from collections import defaultdict
from math import comb, prod


# Ключ (i,j,k) задаёт моном s^i t^j u^k.
class P(dict):
    def __init__(self, values):
        if isinstance(values, int):
            values = {(0, 0, 0): values}
        super().__init__((k, v) for k, v in values.items() if v)

    def __add__(a, b):
        result = defaultdict(int, a)
        for k, v in P(b).items():
            result[k] += v
        return P(result)

    def __neg__(a):
        return P({k: -v for k, v in a.items()})

    def __sub__(a, b):
        return a + (-b)

    def __rsub__(a, b):
        return (-a) + b

    def __mul__(a, b):
        if isinstance(b, int):
            return P({k: v*b for k, v in a.items()})
        result = defaultdict(int)
        for (i, j, k), v in a.items():
            for (p, q, r), w in b.items():
                result[i+p, j+q, k+r] += v*w
        return P(result)

    __radd__ = __add__
    __rmul__ = __mul__

    def __pow__(a, n):
        if n == 0:
            return P(1)
        if n == 1:
            return a
        half = a**(n//2)
        square = half*half
        return square*a if n % 2 else square

    def transform(a, axis, degree):
        result = defaultdict(int)
        for k, v in a.items():
            i = k[axis]
            if not 0 <= i <= degree:
                raise ValueError((k, axis, degree))
            for j in range(i, degree+1):
                key = k[:axis] + (j,) + k[axis+1:]
                result[key] += v*comb(degree-i, j-i)
        return P(result)


s = P({(1, 0, 0): 1})
t = P({(0, 1, 0): 1})
u = P({(0, 0, 1): 1})


def Q(x):
    # 10 * 6^4 * q(x/6).
    d, r = x-6, 18-x
    return 10*6**4 - 70*36*d**2 + (4*36+24*d*r-30*d)*d*r


def corrected_Q(x):
    b = x-12
    return Q(x) + (x-6)*(18-x)*(3*36+12*b-b**2)


def U(x):
    # 6^5 * U(x/6).
    return (x**5 - 11*6*x**4 + 44*6**2*x**3
            - 77*6**3*x**2 + 55*6**4*x - 11*6**5)


def term5(x, y, z, q):
    d, p = z-x-y, x*y
    cross = d**5 - 5*p*d**3 + 5*p**2*d
    return q(x)**2*(y*z)**5 + q(x)*q(y)*z**5*cross


def term11(x, y, z):
    d, p = z-x-y, x*y
    cross = (d**11 - 11*p*d**9 + 44*p**2*d**7
             - 77*p**3*d**5 + 55*p**4*d**3 - 11*p**5*d)
    return U(x)**2*x*(x*y*z)**5 + U(x)*U(y)*z**5*cross


# l, r, A, B, C из таблицы в § 3.
CASES = (
    (0, 2, 1, 43, 0),
    (2, 3, 31, 17, 0),
    (3, 4, 17, 3, 0),
    (4, 5, 3, 1, 16),
    (5, 9, 1, 15, 19),
    (9, 18, 6, 6, 0),
)
# В § 6 таблица задаёт 20p.
CORRECTED_CASES = (
    (0, 2, 1, 300, 0),
    (2, 5, 120, 120, 0),
    (5, 9, 120, 120, 0),
    (9, 18, 120, 120, 0),
)
DEGREES = (40, 40, 68)


def polynomial(lo, hi, a, b, c, corrected):
    m = lo + (hi-lo)*s
    d = m*t if hi <= 9 else (18-m)*t
    x, y = 6+m-d, 6+m+d
    top = 18+3*m if hi <= 2 else 24
    z = y + (top-y)*u
    h = 4*x*y - (x+y-z)**2
    q = corrected_Q if corrected else Q
    w5 = term5(x,y,z,q) + term5(y,z,x,q) + term5(z,x,y,q)
    w11 = term11(x,y,z) + term11(y,z,x) + term11(z,x,y)
    p = a + (b-a)*s + c*u**2
    if corrected:
        return (600*577**2*5*p*(2000-p)*6**8*(x*y*z)**5*(h-108)**2*(h+108)
                - 8*50**2*(3*h**2+1080*h+27*36**2)
                * (94**2*p*6**8*w5 + 6**2*(2000-p)*100*w11))
    return (600*110*100*p*(100-p)*6**8*(x*y*z)**5*(h-108)**2*(h+108)
            - 8*(3*h**2+1080*h+27*36**2)
            * (87**2*p*6**8*w5 + 13**2*(100-p)*100*w11))


def verify(cases, corrected):
    total = prod(n+1 for n in DEGREES)
    limit = 2000 if corrected else 100
    for case in cases:
        lo, hi, a, b, c = case
        if not (min(a, b) > 0 and c >= 0 and max(a, b) + c < limit):
            raise ValueError(case)
        poly = polynomial(*case, corrected)
        for axis in (2, 1, 0):
            poly = poly.transform(axis, DEGREES[axis])
        for k, v in poly.items():
            if v < 0:
                raise ValueError((lo, hi, k, v))
        print((lo, hi), len(poly), total-len(poly), min(poly.values()), flush=True)
    print("Проверено коэффициентов", total*len(cases))


if __name__ == "__main__":
    print("Сертификат 1 из 2, § 3, веса 87/100 и 13/100", flush=True)
    verify(CASES, corrected=False)
    print("Сертификат 2 из 2, § 6, веса 94/100 и 6/100", flush=True)
    verify(CORRECTED_CASES, corrected=True)
