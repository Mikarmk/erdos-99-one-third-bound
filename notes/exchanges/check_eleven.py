"""Integer covering certificate for round 002, test 05. No external packages."""
from fractions import Fraction as F
from itertools import combinations
from math import factorial

# Coordinates are in thousandths. These lists are exact.
O = (0, 0)
Y = [(460, 510), (460, -510), (-580, 510), (-580, -510)]
Y_alt = [(565, 490)] + Y[1:]
W = [(1200, 0), (420, 650), (420, -650)]
X = W + [(-1140, 335), Y[3]]


def d2(a, b):
    return (a[0]-b[0])**2 + (a[1]-b[1])**2


def atan_inv(n):
    return sum(F((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(12))


# Machin identity and alternating remainders.
pi = F(3141592653589793, 10**15)
assert abs(pi-16*atan_inv(5)+4*atan_inv(239)) + F(20, 25*5**25) < F(1, 10**15)


def trig(t, first):
    # Taylor polynomial through degree 25. Input angles differ from their
    # intended values by <1e-15, so each sine/cosine error is <1e-10.
    assert abs(t) < F(22, 7)
    assert F(22, 7)**26/factorial(26) + F(1, 10**15) < F(1, 10**10)
    return sum((-1)**(n//2)*t**n/factorial(n) for n in range(first, 26, 2))


s, c = trig(pi/11, 1), trig(pi/11, 0)
rho = 1/(2*s)
assert F(28, 100) < s < F(29, 100)
assert F(1702, 1000) < rho*c < F(17029, 10000)
assert rho-2*s < F(12119, 10000)
assert F(1674, 1000)*trig(pi/5, 1) < F(99, 100)


def rounded(x, y):
    # Even including trig/radius errors, the Euclidean error is below 1 unit.
    return round(x), round(y)


P = []
rotations = []
for j in range(11):
    t = 2*pi*(j if j <= 5 else j-11)/11
    u, v = trig(t, 0), trig(t, 1)
    P.append(rounded(1000*rho*u, 1000*rho*v))
    rotations.append((u, v))

for loc, skip in ((Y, set()), (Y_alt, set()), (W, {0}), (X, {0, 5})):
    assert all(d2(z, O) <= 1200**2 for z in loc)
    assert all(d2(z, w) > 1001**2 for z, w in combinations(loc, 2))
    assert all(d2(z, p) > 1002**2 for z in loc for i, p in enumerate(P) if i not in skip)
assert d2(P[0], X[0]) < 999**2 and d2(P[5], X[3]) < 999**2

# Every point of radius <1212 has a grid point of radius <=1228 within 15.
def near(v, centers):
    return {i for i, z in enumerate(centers) if d2(v, z) < 984**2}


grid = []
total = 0
for a in range(-1220, 1221, 20):
    for b in range(-1220, 1221, 20):
        v = (a, b)
        if d2(v, O) > 1228**2:
            continue
        total += 1
        pins = near(v, P)
        assert pins - {0, 5} or near(v, X)
        if len(pins) <= 1:
            grid.append((v, pins))
assert total == 11841


def diagonal2(points):
    x, y = zip(*points)
    return (max(x)-min(x))**2 + (max(y)-min(y))**2


def check_filling(filling, expected_diag, expected_sizes, expected_hits):
    print('First point:', filling[0])
    boxes = {(i, j): [] for i in range(11) for j in range(4)}
    for point, pins in grid:
        old = near(point, filling)
        assert old  # no insertion without a deletion
        if len(old) == 1:
            for i in pins or range(11):
                boxes[i, next(iter(old))].append(point)
    diag = max(map(diagonal2, boxes.values()))
    assert diag == expected_diag < 970**2
    print('Grid points, boxes, maximum squared diagonal:', total, len(boxes), diag)

    sizes = []
    hits = [0]*4
    for j, (u, v) in enumerate(rotations):
        old = [rounded(x*u-y*v, x*v+y*u) for x, y in filling]
        assert all(d2(z, w) < 999**2 or d2(z, w) > 1001**2 for z in W for w in old)
        adj = [{i for i, w in enumerate(old) if d2(z, w) < 1000**2} for z in W]
        assert all(adj) and all(len(a | b) >= 2 for a, b in combinations(adj, 2))
        if j == 0:
            assert adj == [{0, 1}, {0}, {1}]
        neighbors = set.union(*adj)
        sizes.append(len(neighbors))
        for i in neighbors:
            hits[i] += 1
        print('Rotation', j, 'neighbors of each candidate:', *(sorted(a) for a in adj))
    assert sizes == expected_sizes and hits == expected_hits
    print('Rotations per old point:', hits, 'total:', sum(hits))


check_filling(Y, 538000, [2] + [3]*10, [8, 8, 8, 8])
check_filling(Y_alt, 788800, [2, 3, 3, 4] + [3]*7, [9, 8, 8, 8])
