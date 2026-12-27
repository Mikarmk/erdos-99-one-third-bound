"""Rational endpoint checks for notes/disk-bound.md. No sampling."""
from fractions import Fraction as Q


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


a0, a1 = Q(".866"), Q(".866026")
c0, theta = Q(".994"), Q(".108")
f0, f1 = Q("2.48"), Q("2.55")
lo, hi = Q(".0165"), Q(".0274")
radius = 100000
check(a0**2 < Q(3, 4) < a1**2, 'sqrt(3)/2')
check(1-theta**2/2 > c0, 'cosine')
check(f0**2 < a0*c0/(1-a0*c0) and a1/(1-a1) < f1**2, 'f')
check(c0/2-f1*theta/2 > Q(".35") and (1+f1*theta)/2 < Q(".64"), 'abscissas')
check(f0*(a0-Q(".5"))-(1+theta)/2 > Q(".35"), 'lower ordinate')
check(f1*(a1-c0/2)-(1-theta)/2 < Q(".5"), 'upper ordinate')
check((1-Q(".0693"))**2 > a1, 'height at 0')
check(f0*(a0+(a0*c0-Q(".5"))/(2*(1-a0*c0)))-1 > Q("4.35"), 'derivative')
check(Q("4.35")*(Q(".5")-theta**2/24) > Q("2.15"), 'quadratic term')


def width(t):
    return Q(".0693") - Q(".867")*t + Q("2.15")*t*t


def integral(t):
    return Q(".0693")*t - Q(".867")*t*t/2 + Q("2.15")*t**3/3


check(Q("4.30")*theta < Q(".867"), 'width decreases')
check(width(theta) > Q(1, radius), 'positive width')
check(Q("1.70")*hi < width(hi), 'middle band')
check(lo*(2*a0*(1-hi**2/6)-Q("1.70")) > Q(".0002"), 'middle spacing')
check(2*a0*(hi-hi**3/6)-width(hi) > Q(".0002"), 'last spacing')
check(Q(14, radius) < Q(".0002"), 'curvature error')
check(Q(9, 2*(radius-1)) < Q(5, radius), 'radial error')
check(2*(radius-1)*(Q(2,radius)-Q(2,radius)**3/6) > 3, 'angle change')
check(24*Q(".07")+theta+theta*Q(".07") < Q("2.1"), 'trimming losses')
area = integral(lo)/2+Q(".85")*(hi**2-lo**2)+integral(theta)-integral(hi)
bound = 6*(Q(".0026637")-Q("2.1")/radius)/Q(".867")
check(area > Q(".0026637") and bound > Q(".0182"), 'capacity')
check(Q(".0182")*2*a0/Q(22,7) > Q(".01"), 'diameter')
print(f'I = {area}, slope >= {bound} > 0.0182')
