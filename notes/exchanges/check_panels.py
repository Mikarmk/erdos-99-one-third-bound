"""Float checks of three adjacent blocks in §§ 1–2 of local-obstruction.md."""
from math import cos, dist, pi, sin, sqrt
import sys
sys.dont_write_bytecode = True
from hall_scan import HEIGHT as a, Neighbors


def check(length):
    period = length+8
    k = length**4 * period
    delta = 2*pi/k
    b = 2*sin(delta/2)
    eps = a/(16*length)

    def vertex(index):
        return sin(index*delta)/b, 2*sin(index*delta/2)**2/b

    def normal(index):
        return -sin(index*delta), cos(index*delta)

    def rotate(block, x, y):
        dx, dy = vertex(block*period)
        phi = delta*block*period
        return dx+x*cos(phi)-y*sin(phi), dy+x*sin(phi)+y*cos(phi)

    def block_points(block):
        for j in range(1, length+1):
            for m in range(-2*length, 1):
                if not ((j == 1 and -length <= m <= 0) or
                        (j >= 2 and -length+2 <= m+j/2 <= -2)):
                    continue
                ux = eps*m
                uy = (a*(m*m/2+.75)+eps*(j-1)-ux/2)/a
                yield rotate(block, m+j/2+b*ux, a*j+b*uy)
        for i in [2, 4, 6]:
            pt, end = vertex(i), vertex(i+1)
            u = normal(i+.5)
            yield rotate(block, *((x+y)/2+(a+b/4)*e for x,y,e in zip(pt,end,u)))

    def depth(point):
        x,y = point
        # Stable form of radius - distance to center.
        return (2*y-b*(x*x+y*y))/(1+sqrt((b*x)**2+(1-b*y)**2))

    border = Neighbors(vertex(i) for i in range(-length-period-3, 11+period))
    occupied = Neighbors()
    minimum = float('inf')
    for block in [-1,0,1]:
        for point in block_points(block):
            assert b < depth(point) < a*length+1
            for other in (border, occupied):
                for neighbor in other.within(point,1.1):
                    minimum = min(minimum,dist(point,neighbor)-1)
            occupied.add(point)
    assert minimum > 0
    for i in range(-length, 8):
        reflected = tuple(x+b*t for x,t in zip(vertex(i),normal(i)))
        close = list(occupied.within(reflected,1.00000000001))
        assert len(close) == 1 and dist(reflected,close[0]) < 1-1e-11
    print(f'L={length}, k={k}, nearest excess={minimum:.4g}, unique blockers={period}')


if __name__ == '__main__':
    for length in (11, 21, 41):
        check(length)
