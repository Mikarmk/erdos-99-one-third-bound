"""Reproduce the two tables in all-on-lattice.tex with exact arithmetic."""

from fractions import Fraction
from itertools import combinations


def norm2(i, j):
    return i * i + i * j + j * j


def distance2(p, q):
    return norm2(p[0] - q[0], p[1] - q[1])


def row_bound(k, s):
    total = 0
    for start in range(0, k + 1, 2):
        sites = sorted(
            ((i, j) for j in range(start, min(start + 2, k + 1))
             for i in range(k + 1) if s <= i + j <= s + k),
            key=lambda p: 2 * p[0] + p[1],
        )
        if start == k:
            total += len(sites)
            continue
        for t in range(2, len(sites)):
            for p, q in combinations(sites[t - 2:t + 1], 2):
                if distance2(p, q) != 1:
                    raise ValueError((k, s, p, q))
        total += (2 * len(sites) + 2) // 3
    return total


def check_tables():
    expected = [
        ([2], 1), ([5, 6], 3), ([7, 9], 7), ([11, 13, 14], 12),
        ([15, 18, 19], 19), ([20, 24, 26, 27], 27),
        ([25, 29, 32, 33], 37), ([32, 37, 40, 43, 44], 48),
    ]
    for k, target in enumerate(expected, 1):
        bounds = [row_bound(k, s) for s in range(k // 2 + 1)]
        floor_d2 = (3 * k * k + 3) // 4
        if (bounds, floor_d2) != target:
            raise ValueError((k, bounds, floor_d2))
        print(k, bounds, floor_d2)

    patches = [
        (6, -2, [(0, 3), (-1, 3), (-2, 3), (-2, 2), (-2, 1), (-2, 0)],
         Fraction(1, 3), Fraction(76, 3), 25),
        (8, -3, [(0, 3), (-1, 4), (-2, 4), (-3, 3), (-3, 3), (-3, 2),
                 (-3, 1), (-2, -1)], Fraction(1, 4), Fraction(183, 4), 43),
    ]
    for k, start, rows, u, target_radius, target_d2 in patches:
        points = [(i, j) for j, (lo, hi) in enumerate(rows, start)
                  for i in range(lo, hi + 1)]
        four_r2 = max(4 * norm2(i - u, j - u) for i, j in points)
        squares = [distance2(p, q) for p, q in combinations(points, 2)]
        bounds, floor_d2 = expected[k - 1]
        if not (len(points) == max(bounds) and min(squares) >= 1
                and max(squares) == target_d2 < floor_d2
                and four_r2 == target_radius < floor_d2):
            raise ValueError((k, len(points), four_r2, min(squares), max(squares)))
        print(k, len(points), four_r2, max(squares))


if __name__ == "__main__":
    check_tables()
