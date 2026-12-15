"""Проверка таблицы и формулы (16) в cycle-density.md.

Выполните python3 verify_cycle.py
Смещения, координаты и квадраты расстояний проверяются целочисленно.
Проверка конечной цепи не заменяет доказательства о предельной плотности.
"""
import re
from fractions import Fraction
from itertools import combinations
from pathlib import Path


SCALE = 10_000
A_LOWER = 8_660
TOP = 3_180
PERIOD = 41 * SCALE
NOTE = Path(__file__).with_name("cycle-density.md")


def check(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    source = NOTE.read_text(encoding="utf-8").split("## 6.")[1].split("## 7.")[0]
    rows = [tuple(map(int, row)) for row in re.findall(
        r"^\|\s*(\d+)\s*\|\s*(\d+)\s*\|\s*(\d+)\s*\|\s*(\d+)\s*\|$",
        source, re.MULTILINE)]
    check([row[0] for row in rows] == list(range(11)), "Ошибка индексов таблицы")
    check(4 * A_LOWER**2 < 3 * SCALE**2, "Неверное округление a")
    points = []
    for i, u, v, b in rows:
        points.extend([(2*i*SCALE-u, b), ((2*i+1)*SCALE-v, TOP)])
    check(2*points[21][0] == PERIOD, "Центр отражения")
    points += [(PERIOD-x, y) for x, y in reversed(points[1:21])]
    check(len(points) == 42 and points[0][0] == 0, "Длина периода")
    check(0 < min(y for _, y in points) <= max(y for _, y in points) == TOP,
          "Высоты цепи")
    chain = [(x+shift*PERIOD, y) for shift in (-1, 0, 1) for x, y in points]
    min_step = min(q[0]-p[0] for p, q in zip(chain, chain[1:]))
    check(min_step == 9485, "Минимальный горизонтальный шаг")
    wall = min((x % SCALE - SCALE//2)**2 + (A_LOWER+y)**2 - SCALE**2
               for x, y in chain)
    pair = min((x-u)**2 + (y-v)**2 - SCALE**2
               for (x, y), (u, v) in combinations(chain, 2))
    forward = min((SCALE+u-v)**2 + (TOP-b)**2 - SCALE**2 for i, u, v, b in rows)
    backward = min((SCALE+rows[i-1][2]-u)**2 + (TOP-b)**2 - SCALE**2
                   for i, u, v, b in rows[1:])
    check((wall, forward, backward) == (116889, 22149, 22714), "Формула (16)")
    check(pair == min(forward, backward) > 0, "Расстояния между новыми точками")
    check(Fraction(3181, SCALE) * Fraction(22, 7) < 1, "Требуется H < 1/π")
    relative_gain = Fraction(len(points)*SCALE, PERIOD) - 1
    density = relative_gain/(1+relative_gain)
    check(density == Fraction(1, 42), "Итоговый коэффициент")
    print(f"Проверено {len(chain)} точек, {len(chain)*(len(chain)-1)//2} пар")
    print(f"Минимумы в (16) равны {wall}, {forward}, {backward}")
    print(f"Выигрыш на единицу длины равен {relative_gain}")
    print(f"Коэффициент в оценке плотности равен {density}")


if __name__ == "__main__":
    main()
