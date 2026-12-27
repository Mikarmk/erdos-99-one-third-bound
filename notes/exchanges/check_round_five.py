"""Finite examples and rational margins from round 005. No global capacity oracle."""
from cmath import exp
from fractions import Fraction as Q
from itertools import product
from math import pi, sin, sqrt


def check_bounds():
    a, upper = Q("0.8660254"), Q("0.8660255")
    assert a*a < Q(3, 4) < upper*upper
    assert (1+a)**2 + a*a > 4
    t = Q("0.2836")
    sine = t-t**3/6+t**5/120
    cosine = 1-t*t/2+t**4/24-t**6/720
    assert 1-(upper+Q(1, 2)-cosine)**2 > (Q(3, 2)-a+sine)**2
    assert Q(355, 113)/6-t < Q("0.24")
    assert 26*Q("0.24") < 2*Q(333, 106)
    assert 256*upper < 225
    # 05, § 3. C is between the rational endpoints. The expansion of
    # w, the root 3/4 of its derivative and w(1) use affine identities in C.
    lo, hi = Q("1.1547005"), Q("1.1547006")
    assert lo**2 < Q(4, 3) < hi**2
    assert (lo-1)*Q("3.14159")/4 > Q("0.1215")
    assert (lo-1)/4 > Q("0.0386")
    assert Q(3, 4)*Q("0.1215") > Q("0.0911")
    assert (hi-1)**2 + hi**2/36 < Q(1, 16)
    for c in (lo, hi):
        b = (c-1)/2
        q = c/b
        assert (1+b)*(q-2) == q-1
        w3, w5, w7 = 9-8*c/3, 40*c/3-24, 16-32*c/3
        assert (w3, w5, w7) == (-18*b+38*c/6, 48*b-64*c/6, -32*b+32*c/6)
        assert w3+w5+w7 == 1 and w7 > 0 and w5+2*w7 < 0
        t = Q(3, 4)
        assert 3*w3+5*w5*t+7*w7*t*t == 0
        assert t*(w3+w5*t+w7*t*t) == c
        assert 0 < (84-56*c)*t < 27-8*c < 84-56*c


def dot(x, y):
    return (x.conjugate()*y).real


def check_flip():
    # 10, § 4. In the limit both angular inequalities are equalities.
    cases = 0
    for d in (0.08, 0.02, 0.001):
        A, B, C = -exp(-1j*d), 0j, 1+0j
        pins = [A-exp(-2j*d), A, B, C, C+exp(1j*d)]
        star = A+C
        for sign in (-1, 0, 1):
            unit = exp(1j*(pi/2+sign*0.25))
            for ratio in (0.1, 0.01, 0.001, 0.0001):
                eps = ratio*d
                b = star+(1-eps)*unit
                L, R = b-exp(-2j*eps), b+exp(1j*(-d+2*eps))
                low = R+L-b
                outward = -1j*(R-L)/abs(R-L)
                x = b-0.25*eps*outward
                assert abs(b-star) < abs(x-star) < 1
                assert all(abs(y-p) > 1 for y in (L, R, x, low, low+eps*0.1*outward) for p in pins)
                assert all(abs(y-p) > 1 for y in (x, low+eps*0.1*outward)
                           for p in (L, R))
                assert low.imag < x.imag
                cases += 1
    return cases


def check_ring(k, switches):
    # 08, §§ 2–3. One side per site, including the intervening higher sites.
    a = sqrt(3)/2
    V = 0.5+1j*a
    W = V-1
    radius = 0.5/sin(pi/k)
    p = [radius*exp(2j*pi*i/k) for i in range(k)]
    e = [p[(i+1) % k]-p[i] for i in range(k)]
    x, speed = [None]*k, [None]*k
    pairs, triples, gaps = [], [], []
    blocks = [size for _ in switches for size in (2, 3)]
    blocks += [2]*((k-sum(blocks))//2)
    assert sum(blocks) == k
    i = 0
    for size in blocks:
        if size == 2:
            x[i], speed[i] = p[i]+V*e[i], 1j*e[i]
            pairs.append(i)
        else:
            leg = e[i+switches[len(triples)]]
            x[i], x[i+1] = p[i]+V*leg, p[i+2]+W*leg
            speed[i], speed[i+1] = (1j-0.1)*e[i], (1j+0.1)*e[i]
            triples.append(i)
        i += size
        gaps.append(i-1)
    for j in gaps:
        l, r = x[j-1], x[(j+1) % k]
        d = r-l
        h = sqrt(1-abs(d)**2/4)
        assert h*abs(d) > 0.01
        x[j] = (l+r)/2+1j*h*d/abs(d)
        speed[j] = 3j*d/(h*abs(d))
    # Every active row lengthens. Check all distances, including across index 0.
    anchors, cycle, triangles = 0, 0, 0
    eps = 1e-9
    for i, y in enumerate(x):
        hits = 0
        for j, q in enumerate(p):
            length = abs(y-q)
            assert length > 1-eps
            if length < 1+eps:
                assert dot(y-q, speed[i]) > 0.05
                assert j in (i, (i+1) % k)
                hits += 1
        anchors += hits
        triangles += hits == 2
        for j in range(i):
            length = abs(y-x[j])
            assert length > 1-eps
            if length < 1+eps:
                assert dot(y-x[j], speed[i]-speed[j]) > 0.05
                assert i-j in (1, k-1)
                cycle += 1
    assert (anchors, cycle, triangles) == (k, k, len(pairs)+len(triples))
    for i in triples:
        l, r = p[i]+V*e[i+1], p[i+2]+W*e[i]
        star = p[i]+e[i+1]
        assert abs(l-r) > 1+eps
        assert abs(abs(l-star)-1) < eps and abs(abs(r-star)-1) < eps
    return 1


if __name__ == "__main__":
    check_bounds()
    flips = check_flip()
    rings = sum(check_ring(k, bits) for k in (51, 101, 301)
                for n in (1, 3, 5) for bits in product(range(2), repeat=n))
    print(f"005: rational bounds, {flips} strict flips, {rings} rings OK")
