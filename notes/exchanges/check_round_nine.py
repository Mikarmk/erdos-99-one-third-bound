"""Reproduce the finite estimates of round 009. Add --tables for the nine strip graphs."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import exp, isqrt, pi, sqrt
from pathlib import Path
import subprocess


def check_bounds():
    """Directed rounding in 04, with a different scale and twice as many intervals."""
    scale, n = 10**12, 2000

    def leg(x):
        return isqrt(scale**2 - x**2)

    a0 = leg(scale // 2)

    def integral(t, m, upper=False):
        y, z = t * scale // 1000, m * scale // 1000
        assert (2 * scale - 2 * z)**2 + (y - 2 * a0)**2 <= 4 * scale**2
        total = 0
        for j in range(n):
            pos = j * scale // (2 * n)
            if upper:
                arg = y - 2 * (a0 + 1) - (leg(pos) + 1)
                den = scale - leg(arg) - 1
                total += (scale**2 + den - 1) // den
            else:
                h = y - 2 * leg(pos + scale // (2 * n))
                radius = 9 * scale**2 // 4 + h**2
                if h >= leg(scale - z) + leg(scale // 2 + z):
                    den = z
                else:
                    radicand = h**2 * (4 * scale**2 - radius) // (4 * radius)
                    den = scale // 4 - isqrt(radicand)
                total += scale**2 // den
        return F(total, n * scale)

    for lo, hi, margin in [(3030, 3046, 76), (3046, 3058, 85),
                           (3058, 3066, 92), (3066, 3070, 96)]:
        j = integral(hi + 5, 270)
        g = integral(lo, 270, True)
        assert 2 / (j - 1) < F(margin, 1000) < 2 / (F(31, 20) * g - 1)

    start = F(3070, 1000)
    total = F(0)
    for t, m, gap in [(3100, 271, 87), (3150, 295, 80), (3180, 311, 74),
                      (3200, 321, 70), (3223, 334, 62)]:
        assert 1 - 2 / (integral(t, m) - 1) > F(gap, 100)
        stop = F(t - 5, 1000)
        total += (stop - start) / F(gap, 100)
        start = stop
    for t, _, _, k, length, count in TABLES[:7]:
        stop = F(t - 5, 1000) if t != 3470 else F(3464102, 10**6)
        total += (stop - start) / (3 - F(count, length - k))
        start = stop
    assert total == F(150805293721, 174630750000)
    assert total < F(864, 1000) and F(864, 1000)**2 < F(3, 4)
    assert F(3464102, 10**6)**2 > 12
    assert F(44, 15) < 3 and (1 + F(34, 11))**2 * F(3, 4) < F(3545, 1000)**2
    assert (F(360015, 100000) + F(485, 100000)) == F(3605, 1000)
    assert 3 * (120 * F(485, 100000))**2 > 1
    print("04: 9 directed integral bounds, weighted sum", total)


TABLES = [
    # height, final states, grid size, first period, last period, gain
    (3260, 3048, 36, 4, 8, 10), (3300, 3523, 36, 4, 19, 38),
    (3340, 4106, 36, 6, 13, 18), (3380, 4814, 36, 3, 19, 42),
    (3420, 5721, 36, 6, 9, 8), (3450, 6518, 36, 2, 13, 30),
    (3470, 7160, 36, 6, 14, 22), (3550, 32797, 52, 2, 17, 44),
    (3605, 44960, 52, 4, 15, 34),
]


def check_tables():
    """Use exactly the reviewed JavaScript routine in the note, via Node.js."""
    note = Path(__file__).resolve().parents[1] / "rounds/009/04-triangle.md"
    code = note.read_text().split("~~~javascript\n")[1].split("~~~")[0]
    if sha256(code.encode()).hexdigest() != (
        "3782316cb37178a13760eacd47e146205cb39659fb9e726cb211dd6d36fedeb3"
    ):
        raise ValueError("Check the updated strip routine before running it")
    run = subprocess.run(["node", "-"], text=True, input=code, stdout=subprocess.PIPE, check=True)
    assert [tuple(map(int, row.split())) for row in run.stdout.splitlines()] == [
        row[:2] for row in TABLES
    ]
    print("04: all 9 finite graphs agree with the reported sizes and inequalities")


def rank(rows):
    a = [list(map(F, row)) for row in rows]
    i = 0
    for col in range(len(a[0])):
        j = next((j for j in range(i, len(a)) if a[j][col]), None)
        if j is None:
            continue
        a[i], a[j] = a[j], a[i]
        for j in range(i + 1, len(a)):
            factor = a[j][col] / a[i][col]
            a[j] = [x - factor * y for x, y in zip(a[j], a[i])]
        i += 1
    return i


def check_arcs():
    """Test 10 on rational unit steps and a second copy rotated by one step."""
    for den in (35, 54, 100, 203):
        c, s = F(den**2 - 1, den**2 + 1), F(2 * den, den**2 + 1)
        x, y = F(0), F(0)
        a, b = F(1), F(0)
        chain = [(x, y)]
        for _ in range(24):
            assert a**2 + b**2 == 1
            x, y = x + a, y + b
            a, b = c * a - s * b, s * a + c * b
            chain.append((x, y))

        for ids in ((0, 2, 4, 6, 8, 10, 12), (0, 3, 6, 8, 12, 16, 23)):
            coords = [(1, i, *chain[i]) for i in ids]
            for four in combinations(coords, 4):
                assert rank(four) == 4
            assert rank([[x * y for x in v for y in v] for v in coords]) == 7
            for i, j in combinations(ids, 2):
                def loss(shift):
                    x0, y0 = chain[i + shift]
                    x1, y1 = chain[j + shift]
                    return (j - i)**2 - (x1 - x0)**2 - (y1 - y0)**2
                assert loss(0) == loss(1) > 0
            for _, _, x, y in coords:
                assert (1 + (c - 1)*x - s*y)**2 + (s*x + (c - 1)*y)**2 == 1
    print("10: 8 rational chains, 280 affine minors, 168 repeated chord losses")


def check_constants():
    assert 1.4099567 < 4 / (3 - exp(-pi / sqrt(3))) < 1.4099568
    eta = F(1, 1000)
    assert (15 * 4 + 9 * 95) * eta < 1 - 2 * eta
    records = 21 * 4
    conics = 2 * (9 * 4 + 2 * 95 + 4) + 3 * 4
    assert conics == 472
    assert 1 + F(1, 8) + (2 * records + 530) * eta < 2 - eta
    assert (1 - F(1, 50000)) / (3 - eta) > F(1, 3) + F(1, 10000)
    assert F(165, 100) > 1 + (2 * records + conics) * eta
    assert 1 / (2 - 2 * eta) == F(500, 999)
    print("05, 10, 14: load constant and exponent margins OK")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--tables", action="store_true", help="rebuild strip graphs with Node.js")
    args = parser.parse_args()
    check_bounds()
    check_arcs()
    check_constants()
    if args.tables:
        check_tables()
    print("Round 009 finite checks passed")
