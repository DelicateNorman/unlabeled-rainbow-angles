"""Exact test: two different profiles with four identical consecutive labeled bows."""

import sympy as sp

s = sp.Symbol("s")
A = sp.Rational(16, 9)
R = sp.Rational
N = 4
nodes = [(p * p - A) / (p * p - 1) for p in range(2, N + 2)]
F = sp.prod(((s - r) / 2) ** 2 for r in nodes) * R(1, 10**6)


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def recover(F):
    # (A-s)^j eigenvalues of the radial averaging map.
    coeff = sp.Poly(F.subs(s, A - s), s)
    slope = 0
    for j in range(coeff.degree() + 1):
        beta = 2 * sp.prod(R(2 * i, 2 * i + 1) for i in range(1, j + 1))
        slope += coeff.nth(j) * (A - s) ** j / beta
    return sp.integrate(slope, s) - sp.integrate(slope, s).subs(s, A)


def certify(g):
    check(g.subs(s, A) == 0, "boundary")
    slope = g.diff(s)
    majorant = sum(
        abs(c) * 2 ** i[0] for i, c in sp.Poly(slope.subs(s, 1 + s), s).terms()
    )
    check(majorant <= R(1, 1000), "analytic prior")
    check(abs(g.subs(s, 0)) > R(1, 10**12), "different center")
    u = sp.Symbol("u")
    G = sp.integrate(2 * slope.subs(s, s + (A - s) * u**2), (u, 0, 1))
    for node in nodes:
        check(G.subs(s, node) == 0, "critical value")
        check(G.diff(s).subs(s, node) == 0, "stationarity")
    return majorant, G


g = recover(F)
bound, G = certify(g)
check(sp.expand(F - G) == 0, "inverse transform")
print("orders", 2, N + 1, "squared impacts", nodes)
print("analytic bound", bound.evalf(12), "g(0)", g.subs(s, 0).evalf(12))
print("center index", sp.N(sp.sqrt(A) * sp.exp(-g.subs(s, 0)), 22))
print("all values and first derivatives of perturbation vanish exactly")
for test in [
    g + 1,
    g * 10**8,
    g + (s - A) * R(1, 10**8),
    recover(sp.prod((s - r) / 2 for r in nodes) * R(1, 10**6)),
    0 * s,
]:
    try:
        certify(test)
    except ArithmeticError as err:
        print("rejected:", str(err))
    else:
        raise RuntimeError("bad control passed")
