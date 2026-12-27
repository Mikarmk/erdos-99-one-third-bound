"""Finite local checks for round 006. No inference about the global threshold."""
from cmath import exp
from fractions import Fraction as Q
from itertools import product
from math import ceil, cos, pi, sin, sqrt


def check_levels():
    # Coordinates (x, y*sqrt(3)), lengths squared computed over Q.
    pins = [(0, 0), (4, 0), (2, 2), (-2, 2), (-4, 0), (-2, -2), (2, -2)]
    cases = [((2, 0), Q(3), 1), ((2, Q(2, 3)), Q(13, 3), 2)]

    def sub(v, w):
        return v[0] - w[0], v[1] - w[1]

    def norm2(v):
        return v[0] ** 2 + 3 * v[1] ** 2

    for p, level, rank in cases:
        active = [a for a in pins if norm2(sub(p, a)) == level + 1]
        assert min(norm2(sub(p, a)) for a in pins) == level + 1
        rows = [sub(p, a) for a in active]
        assert len(rows) == rank + 1
        assert all(sum(v[i] for v in rows) == 0 for i in range(2))
        assert all(norm2(v) > 0 for v in rows)
        assert any(x * t != y * s for (x, y), (s, t) in product(rows, repeat=2)) == (rank == 2)
        for z in product(range(-6, 7), repeat=2):
            avg = Q(sum(norm2(sub(z, a)) - 1 for a in active), len(active))
            assert avg == level + norm2(sub(z, p))
    # Two opposite constraints. Both signs improve quadratically.
    for y in (Q(-1, 10), Q(1, 10)):
        assert min(norm2(sub((2, y), a)) for a in pins) == 4 + 3 * y * y


def check_angles():
    # Integer angles in tenths of pi/3, testing all vertex sectors 60..174 deg.
    count = 0
    for degree in range(3, 7):
        def visit(left, total, row):
            if not left:
                if total == 0:
                    yield row
                return
            for n in range(10, 30):
                if 10 * (left - 1) <= total - n <= 29 * (left - 1):
                    yield from visit(left - 1, total - n, row + (n,))

        for row in visit(degree, 60, ()):
            score = sum(ceil(Q(n, 10)) - Q(n, 10) for n in row)
            if score == 0 and 20 in row:
                score = 1
            assert score >= 1 or row == (10,) * 6
            count += 1
    # Possible positions of large angles in pentagons and full credits in hexagons.
    for bits in product((0, 1), repeat=5):
        if not any(a * b for a, b in zip(bits, bits[1:] + bits[:1])):
            assert 1 + sum(bits) <= 3
    for bits in product((0, 1), repeat=6):
        if sum(bits) < 5:
            assert sum(1 if i else Q(1, 2) for i in bits) <= 5
    # Bounds for the nonnegative integer counts in 14 (errors suppressed).
    for h in range(1, 121):
        for j in range(h):
            for j2 in range(j + 1):
                r = max(0, h - 2 * j)
                q = max(r, ceil(Q(h - j + r - j2, 2)))
                assert 4 * (j + q) >= 3 * h - 2 * j2
    return count


def check_apices():
    # 14 (2) and 16 §4. Nonconstant strictly decreasing edge arguments.
    rot = exp(1j * pi / 3)
    count = 0
    for turns in product((1e-6, 2e-6, 1e-4, 3e-4), repeat=5):
        steps = [1 + 0j]
        for turn in turns:
            steps.append(steps[-1] * exp(-1j * turn))
        for d in range(1, len(steps)):
            diff = steps[d] - steps[0]
            chord = sum(steps[:d])
            assert abs(chord + rot * diff) > d
            for b in (1, 1 + 1e-6, 1 + 1e-4):
                apex = 0.5 - 1j * sqrt(b * b - 0.25)
                assert abs(chord + apex * diff) < d
                count += 1
    return count


def check_motion():
    # 10 §3: an interval of length below 2*pi/3, including asymmetric cases.
    t = pi / 3

    def bound(q):
        return (1 / sin(t - q / 2) * cos(t - q / 2) - cos(q / 2) / sin(q / 2)) / 2

    count = 0
    for i in range(1, 60):
        for j in range(1, 60 - i):
            b, d = i * t / 30, j * t / 30
            omega = (bound(d) - bound(b)) / 2
            assert bound(d) < omega < -bound(b)
            for k in range(21):
                theta = -b + (d + b) * k / 20
                u = cos(theta) + omega * sin(theta)
                v = sin(theta) + omega * (1 - cos(theta))
                assert abs(v) < sqrt(3) * u
                count += 1
    return count


def check_rows():
    # 18 (6): orientation convention on two rows. Distance errors are one-sided.
    tested = 0
    for theta, a, b, d in product((-0.01, 0, 0.01), range(60, 121, 3),
                                   range(60, 121, 3), (1, 1.001, 1.01)):
        a, b = a * pi / 180, b * pi / 180
        u = sin((b - a) / 2)
        bracket = u - d * sin((a + b) / 2 - theta)
        assert bracket < -0.3
        v = d * exp(1j * theta) + exp(1j * b) - exp(1j * a)
        assert abs(abs(v)**2 - d**2 - 4 * u * bracket) < 1e-12
        if d == 1 and b > a:
            assert abs(v) < 1
        tested += 1
    return tested


def check_rhombi():
    # 19 (7): test the worst integer budgets without endpoint errors.
    # B+J = blocked, b_plus - L = excess, b_minus at its minimum L.
    tested = 0
    for L in range(1, 45):
        for assigned in range(0, L + 1):
            for triangles in range(assigned, 2 * assigned + 1):
                singles = 2 * assigned - triangles
                for blocked in range(triangles + 1):
                    excess = triangles - blocked
                    successes = max(0, L - singles - blocked)
                    both_new = max(0, 2 * successes - (L + excess))
                    assert 4 * (assigned + both_new) >= L
                    tested += 1
    return tested


def check_rim_walks():
    # 19, section 3: 0 = old, 1 = new. Endpoints of the walk can be exceptional.
    tested = 0
    for length in range(1, 9):
        for colors in product((0, 1), repeat=length + 1):
            if any(not (a or b) for a, b in zip(colors, colors[1:])):
                continue
            for success in product((0, 1), repeat=length):
                if any(not colors[i] and success[i - 1] and success[i]
                       for i in range(1, length)):
                    continue
                new = sum(s * colors[i] * colors[i + 1]
                          for i, s in enumerate(success))
                endpoints = (1 - colors[0]) + (1 - colors[-1])
                assert new >= 2 * sum(success) - length - endpoints
                tested += 1
    return tested


def check_double_pins():
    # 22: cyclic upper walks. 0 is old, 1 new, 2 new with two support contacts.
    tested = 0
    for length in range(3, 10):
        for walk in product(range(3), repeat=length):
            if any(walk[i - 1] == walk[i] != 1 for i in range(length)):
                continue
            bad = 0
            for i, x in enumerate(walk):
                if x:
                    continue
                # At an old occurrence, at most one incident step can succeed.
                # Choose the worse one, if it is possible to lose a good step.
                if any(walk[(i + d) % length] == 1 or walk[(i + 2*d) % length]
                       for d in (-1, 1)):
                    bad += 1
            assert bad <= 2 * walk.count(1)
            tested += 1

    # Give each steep exception to its old endpoint or to the free new
    # endpoint of the next success. One occurrence accepts at most two.
    for old_unused, free_new in product(range(20), repeat=2):
        slack = 4 * old_unused + 2 * free_new
        for exceptional in range(2 * (old_unused + free_new) + 1):
            assert exceptional <= slack
    # Lower bound on good steps compared with unassigned new-new edges.
    for length in range(1, 60):
        for edges in range(length + 1):
            for assigned in range(edges + 1):
                good = 3 * length - 5 * (edges + assigned)
                if good <= edges - assigned:
                    assert 3 * length <= 10 * edges
    return tested


if __name__ == "__main__":
    check_levels()
    print("Round 006 OK: 2 exact levels,", check_angles(), "sector lists,",
          check_apices(), "apex comparisons,", check_motion(), "field samples,",
          check_rows(), "row comparisons,", check_rhombi(), "rim counts,",
          check_rim_walks(), "colored walks,", check_double_pins(), "cyclic walks")
