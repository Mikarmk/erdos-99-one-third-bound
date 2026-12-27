"""Finite checks for research round 007. Run with python3 -B."""
from cmath import exp
from fractions import Fraction as Q
from math import cos, pi


def ball(start):
    # 10 (2)-(4). The center is new if start=1. Sphere colors alternate.
    n, x = 1, start
    sizes = [1]
    for i in range(1, 34):
        c = (i + start) % 2
        for step in range(3 if i == 1 else 1, 10000):
            b = 2
            while 272 * (n + step - 1 - b // 2) > 25 * b * b:
                b += 2
            if 4 * step >= 6 + max(b, x + c * step + b // 2):
                break
        else:
            raise AssertionError("no feasible sphere size in test range")
        n += step
        x += c * step
        sizes.append(n)
    return sizes


def check_balls():
    # Rational bounds for pi and sqrt(3).
    lower, upper = Q(314159, 100000), Q(355, 113)
    root = Q(173205, 100000)
    assert root * root < 3 and 2 * lower * root > Q(272, 25)
    upper_33 = 1 + 33 * upper + 2 * upper * 33**2 / root
    assert 4055 < upper_33 < 4056
    old, new = ball(0), ball(1)
    assert old[30:] == [2643, 3114, 3587, 4220]
    assert new[30:] == [2678, 3087, 3634, 4183]
    assert min(new[-1], old[-1]) > upper_33
    return old[-1], new[-1], int(upper_33)


def check_sockets():
    # 11, section 4.2. Verify both parametrizations and the distance bound.
    def e(t):
        return exp(1j * t)

    count = 0
    T = pi / 3
    for i in range(1, 151):
        delta = i / 1000
        u, p1 = e(-T), e(T + delta)
        p2 = p1 + 1
        for j in range(601):
            t = delta * j / 600
            r = 2 * max(cos(T + t), cos(T + delta - t))
            z = r * e(t)
            assert 0 < r <= 1 + 1e-14
            if j <= 300:
                assert abs(z - (u + e(T + 2*t))) < 1e-14
            if j >= 300:
                assert abs(z - (p1 + e(-T + 2*t - delta))) < 1e-14
            assert abs(z - p2) <= 1 + 1e-14
            assert (p2 * e(-t)).real > 1
            count += 1
    return count


def check_budgets():
    # Lower estimate versus upper estimate in 11 (5)-(6) with no end errors.
    # After elimination, 4*(m-assigned) >= 6*L - 4*q - 6*assigned.
    count = 0
    for length in range(1, 54):
        for pins in range(length + 1):
            for m in range(length + 1):
                for assigned in range(m + 1):
                    if 4 * (m-assigned) >= 6*length - 4*pins - 6*assigned:
                        assert 3*m >= 2*m + assigned >= length
                    count += 1
    return count


def check_strip():
    # 09, section 7. Try all height orders, including coincident abscissae.
    from itertools import combinations_with_replacement, permutations
    from math import sqrt
    size = 120
    f = [sqrt(1 - (i/size)**2) for i in range(size+1)]
    a = f[size//2]
    h = a + f[20] + f[40]
    assert 2.79484774 < h < 2.79484775
    assert (5/6)**2 + .54**2 < 1 and h-2*a < 1.08
    coords = range(20, 141)
    wall = {i: f[min(i % size, size - (i % size))] for i in coords}
    count = 0
    best = 4
    for triple in combinations_with_replacement(coords, 3):
        for i,j,k in permutations(triple):
            middle = max(wall[j], wall[i]+f[abs(i-j)])
            high = max(wall[k], wall[i]+f[abs(i-k)], middle+f[abs(j-k)])
            best = min(best, high+wall[k])
        count += 1
    assert abs(best-h) < 1e-12
    x = (1/6, 2/3, 7/6)
    y = (f[20], f[20]+a, f[20])
    for i, t in enumerate((20,80,140)):
        assert min(y[i], h-y[i]) >= wall[t] - 1e-14
        for j in range(i):
            assert abs((x[j]-x[i])**2 + (y[j]-y[i])**2-1) < 1e-14
    return count, round(best, 10)


def check_rims():
    # 02 sections 1-2, 05 section 1 and 15 section 1 on regular rims.
    from math import sin, sqrt
    count = 0
    for k in (21, 33, 71, 151, 501, 1201):
        angle = pi/k
        radius = .5/sin(angle)
        d = 2*radius*cos(angle/2)
        b = .5/d
        dia = d-b-sqrt(3)*sqrt(1-b*b)
        assert abs(2*(radius*cos(angle)-sqrt(3)/2)*cos(angle/2)-dia)<1e-11
        half = pi/6-angle
        rot = exp(2j*angle)
        def gamma(t):
            shift = int((t+half)//(2*half))
            return (radius-exp(1j*(t-2*half*shift)))*rot**(-shift)
        for i in range(101):
            t = half*(2*i/100-1)
            u = gamma(t)
            ends = []
            for sign in (-1,1):
                lo, hi = 0, 3.2*half
                assert abs(gamma(t+sign*hi)-u)>1
                for _ in range(50):
                    mid = (lo+hi)/2
                    if abs(gamma(t+sign*mid)-u)<1:
                        lo = mid
                    else:
                        hi = mid
                ends.append(gamma(t+sign*hi))
            flip = sum(ends)-u
            assert all(abs(abs(flip-y)-1)<1e-11 for y in ends)
            for j in range(-2,3):
                reflected = radius*(rot+1/rot-1)*rot**j
                assert abs(flip-reflected)>=1-1e-11
            count += 1
        for g in range(2,k//2):
            chord = sin(g*angle)/sin(angle)
            turn = 2*angle*(g-1)
            diff = g*g-chord*chord
            assert 0 < diff <= (g*turn/2)**2 + 1e-10
    return count


def check_wall():
    # 16 section 3: check sqrt(A)+sqrt(B) < sqrt(3) with rational squares.
    count = 0
    for i in range(2, 42):
        u = Q(1, 10**(3*i))
        for t in (Q(1, 10**i)-u, u-u**3):
            a = 1-(Q(1,2)-u)**2
            b = 1-(Q(1,2)+t)**2
            assert min(a,b,3-a-b) > 0 and 4*a*b < (3-a-b)**2
            count += 1
    return count


def check_spikes():
    # 17: first feasible integer and the turning angle of the closing arc.
    from math import asin, sin, sqrt
    samples = (21, 31, 51, 71, 91, 111, 151, 201)
    for m in samples:
        n = m**3
        r = .5/sin(pi/(m*n))-3*sqrt(3)/2
        step = 2*asin(.5/r)
        def chord(j):
            return 2*r*sin(pi/m - (n-1-j)*step/2)
        lo, hi = 0, n-1
        assert chord(lo) > 0 and chord(hi) < hi
        while hi-lo>1:
            j = (hi+lo)//2
            if chord(j)<j:
                hi = j
            else:
                lo = j
        j = hi
        assert chord(j-1)>=j-1 and chord(j)<j
        assert 0<j-chord(j)<2*r**(-2/3)
        left, right = 0, step
        for _ in range(60):
            turn = (left+right)/2
            if sin(j*turn/2)/sin(turn/2)>chord(j):
                left = turn
            else:
                right = turn
        assert 0<turn<step
        assert abs(sin(j*turn/2)/sin(turn/2)-chord(j)) < 1e-8
    return len(samples)


if __name__ == "__main__":
    print("Round 007 OK:", check_balls(), "ball counts,",
          check_sockets(), "angular samples,", check_budgets(), "rim counts,",
          check_strip(), "strip triples and height,", check_rims(), "rim positions,",
          check_wall(), "wall inequalities,", check_spikes(), "spike examples")
