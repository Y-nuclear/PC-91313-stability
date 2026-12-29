"""Symbolic and scalar cross-checks for Sections 8 to 10. Run with Python -I -B."""
from sympy import symbols, Rational as F, simplify, series, integrate, sqrt

def check(test, what):
    if not test:
        raise ArithmeticError(what)


def identity(expr, what):
    check(simplify(expr) == 0, what)


h, d, v, q, f, g, t, s = symbols("h d v q f g t s")
# f and g stand for the integrals of f_* and t f_* over [0,1].
a = (2+h)/3 + 2*f/3
b = 2*a - F(1,3) + 2*(2*f/3 - g)
identity(3*a/2-1-h/2-f, "a identity")
identity(b-1-2*h/3-8*f/3+2*g, "b identity")
N = (1-2*h)*(1+q)**2 - b
N1 = -5*h/3 + 2*g-2*f/3-4*h*q+(1-2*h)*q*q
identity((N-N1).subs(q,h/2+f), "forcing cancellation")
# d=L^2(b-1) has mean zero, as does the derivative of sqrt(Y).
D, L = 1+v, 1+h
twice_rate = (1-2*h)*D-(L**2+d)/D
rhs = ((1+2*h)*v*v+h*h-v*d)/D-2*h*h
identity(2*(D-L**2)-twice_rate-d-rhs, "averaged identity")
print("PASS moment relations, forcing cancellation and averaged energy identity")

e, F0 = F(".01"), F(".73")
check((1+e)**2/(1-e)**2/2 < F0**2, "history norm")
kernel_b = integrate((F(8,3)-2*t)**2,(t,0,1))
kernel_n = integrate((2*t-F(2,3))**2,(t,0,1))
check(F(2,3)+sqrt(kernel_b)*F0 < 2, "b estimate")
q0 = F("1.23")
check(F(1,2)+F0 == q0, "a estimate")
bound = F(5,3)+F0*sqrt(kernel_n)+4*e*q0+e*(1+2*e)*q0**2
check(bound < F("2.22"), "forcing estimate")
rate = (1+e)*(1+e*q0)/((1-e)*(1-e*q0)*(1-2*e))
check(rate*F("2.22") < F("2.4"), "energy estimate")
check(1-F("2.4")*e >= F(".98")**2, "root barrier")
check((1+(1+e)*q0+F("2.4")/F("1.98"))/F(".98") < F("3.6"), "D estimate")
check(1-F("3.6")*e >= F(".96") and 2*(1+e)**2 < F("2.05"), "denominator")
upper = ((F("1.02")*F("3.6")**2+1+F("3.6")*F("2.05"))/F(".96")-2)/F("1.98")
check(upper < 11, "local upper bound")
print("PASS local upper coefficient",upper,"< 11")

r = e/(1-e)
check(2/(1-e)<3 and (1+1/(1-e))/(1-e)<3, "arc comparison")
check(F(1,100)*(1-e)/(1+r/2)**2 > F(".009"), "filtered norm lower")
check(11*(1+e)/(1-r/2)**2 < 12, "filtered norm upper")
C = sqrt((1+s)**F(3,2)/(3*sqrt(1+s)-2))
identity(series(C,s,0,3).removeO()-1-F(3,8)*s**2,"constant profile series")
print("PASS interval constants, filtered norm and constant-profile expansion")

