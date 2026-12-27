"""Finite checks for round 010. Use --tables to recompute the strip graphs with Node.js."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
import subprocess


TABLES = [
    # grid, height in thousandths, two times, increase, number of final states
    (40, 3280, 5, 9, 10, 4323), (36, 3300, 4, 19, 38, 3523),
    (40, 3345, 4, 11, 18, 5584), (44, 3365, 5, 17, 31, 7909),
    (36, 3380, 3, 19, 42, 4814), (40, 3400, 4, 18, 37, 7066),
    (40, 3430, 9, 12, 8, 8088), (44, 3465, 5, 16, 30, 12603),
]


def strip_graphs():
    note = Path(__file__).resolve().parents[1] / 'rounds/009/04-triangle.md'
    js = note.read_text().split('~~~javascript\n')[1].split('~~~')[0]
    js = js.split('for (const row of')[0]
    digest = 'f9bfc6e4f8e7cc12989d39d785e3b4b75a8671b6fb9ab798615b54842f24c340'
    if sha256(js.encode()).hexdigest() != digest:
        raise ValueError('Review the updated JavaScript routine before running it')
    for *args, _ in TABLES:
        js += 'test(' + ','.join(map(str, args)) + ');\n'
    run = subprocess.run(['node', '-'], text=True, input=js, stdout=subprocess.PIPE, check=True)
    assert [tuple(map(int, row.split())) for row in run.stdout.splitlines()] == [
        (t, count) for _, t, _, _, _, count in TABLES
    ]
    print('04: 8 strip graphs, final sizes and coordinatewise bounds OK')


def upper(t, scale, n):
    def leg(x):
        return isqrt(scale**2 - x**2)
    height = t * scale // 1000
    m = scale // 4
    while (2 * scale - 2 * m)**2 + (height - 2 * leg(scale // 2))**2 > 4 * scale**2:
        m += scale // 1000
    assert m <= 348 * scale // 1000
    total = 0
    for i in range(1, n + 1):
        h = height - 2 * leg(i * scale // (2 * n))
        if h >= leg(scale - m) + leg(scale // 2 + m):
            den = m
        else:
            p = 9 * scale**2 // 4 + h**2
            den = scale // 4 - isqrt(h**2 * (4 * scale**2 - p) // (4 * p))
        total += scale**2 // den
    return Q(2 * scale * n, total - n * scale)


def weights():
    rows = []
    for t in range(3075, 3247, 9):
        bound = upper(t, 10**10, 1000)
        assert upper(t, 10**12, 2000) <= bound
        rows.append((t, bound))
    rows.extend((t, Q(b, last - first) - 2) for _, t, first, last, b, _ in TABLES)
    z = [Q(t, 1000) - Q(1, 10000) for t, _ in rows]
    z[-1] = Q(3464102, 10**6)
    u = [Q(-(-1000 * b // 1), 1000) for t, b in rows]
    a0 = Q(866025, 10**6)
    assert a0**2 < Q(3, 4) and z[-1]**2 > 12
    assert u[0] == Q(96, 1000) and u[12] == Q(255, 1000)
    assert all(u[i] > rows[i][1] for i in range(12))
    assert all(x < y < 1 for x, y in zip(u, u[1:]))
    tail = Q(0)
    for i in reversed(range(len(rows) - 1)):
        tail += (z[i + 1] - z[i]) / (1 - u[i + 1])
        c = (a0 - tail) * (1 - u[i + 1])
        assert c > Q(52, 1000)
        if i >= 12:
            assert c > 1 - a0
    print('04: 20 integral bounds at both resolutions, 27 rational inequalities OK')


def columns():
    """Enumerate local markings in 14. A row is absent, unanchored, single or double."""
    states = [(lead, r, t) for lead, r, t in product(range(2), range(4), range(4))
              if (r, t)[lead] != 3]
    zero = []
    checked = 0
    for prev, cur in product(states, repeat=2):
        old, *left = prev
        lead, *right = cur
        row = 1 - lead
        double = int(3 in right)
        if double and old != lead:  # previous leading shift cannot drop to zero
            continue
        x = sum(bool(a) for a in right)
        for z, h in product(range(2), repeat=2):
            if h and not (left[row] and right[row]):
                continue
            if h and left[row] == right[row] == 3:  # two consecutive turns
                continue
            limits = [int(z and a != 0) + 1 for a in left + right]
            for a, b, c, d in product(*(range(k) for k in limits)):
                if a and b and (double or (h and row != old)):
                    continue
                count = a + b + c + d
                checked += 1
                assert x + 2 * z >= count + double
                deficit = 1 - h + right.count(1) + x + 2 * z - count - double
                if deficit == 0:
                    assert h and x and 1 not in right
                    if not double:
                        assert z and a and b and c + d == x and lead != old
                    zero.append((prev, cur, count))
    # At ordinary equality both shifts are positive by transfer along the
    # horizontal and by growth in the other row, if the preceding column
    # also has equality. A horizontal cannot transfer that shift to a double.
    triples = 0
    for (p, q, _), (r, s, _), (t, u, _) in product(zero, repeat=3):
        if q != r or s != t:
            continue
        triples += 1
        if 3 in u[1:]:
            assert 3 not in s[1:] and s[0] == u[0] and q[0] != s[0]
            assert s[2 - s[0]] == 2  # zero at u contradicts the preceding transfer
    assert triples
    # Interior with doubles ruled out. A following ordinary column makes
    # both marks mandatory and a preceding one gives the two single anchors.
    regular = [(p, q, n) for p, q, n in zero if 3 not in p[1:] + q[1:]]
    paths = [(p, q, n) for p, q, n in regular if p[1:] == q[1:] == (2, 2)]
    assert len(paths) == 2 and all(p[0] != q[0] and n == 4 for p, q, n in paths)
    print(f'14: {checked} local states, {len(zero)} equality transitions, '
          f'{triples} compatible triples, 2 alternating interior transitions OK')


def gate_bounds():
    # 15, (4): squared values at the four corners, with rational arithmetic.
    for cos_sum_sq, cos_diff_sq, sin_sq in [
        (1, 1, Q(1, 4)), (Q(3, 4), Q(3, 4), Q(3, 4)),
        (Q(3, 4), Q(3, 4), Q(3, 4)), (Q(1, 4), 1, 1),
    ]:
        assert 16 * cos_sum_sq * cos_diff_sq * sin_sq >= 4
    lo, hi = Q(8660254, 10**7), Q(8660255, 10**7)
    assert lo**2 < Q(3, 4) < hi**2
    assert (Q(41299, 10000) - 2 * lo)**2 < Q(23, 4) < (Q(413, 100) - 2 * hi)**2
    assert Q(40980, 10000) < 3 * lo + Q(3, 2) < 3 * hi + Q(3, 2) < Q(40981, 10000)
    print('15: gate constants OK')


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--tables', action='store_true')
    if parser.parse_args().tables:
        strip_graphs()
    weights()
    columns()
    gate_bounds()
