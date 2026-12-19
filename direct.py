"""Diagnostic: direct ray integration in the local incidence variable."""

import mpmath as m
from demo import bows

m.mp.dps = 58
A = m.mpf(16) / 9
D = (A + 2) / 3
w = (1 + m.sqrt(5)) / 2
for n in (7, 1, 2, 4, 0):
    w = n + 1 / w
h = (m.pi * w - m.acos(m.mpf(3) / 4)) / (2 * m.sqrt(A - 1))


def turn(t, k):
    b = m.cos(t)

    def integrand(u):
        s = (b / m.cos(u)) ** 2
        return 1 + 2 * s * (h + k * (s - D))

    return m.quad(integrand, [0, m.acos(b / m.sqrt(A))])


def calc(p, k):
    def y(t):
        return 2 * p * turn(t, k) - 2 * t

    t0 = m.asin(m.sqrt((A - 1) / (p * p - 1)))
    t = m.findroot(lambda t: m.diff(y, t), t0, solver="newton", tol=m.mpf("1e-40"))
    return m.acos(m.cos(y(t))), m.cos(t) ** 2


for k in (m.mpf(".0004"), m.mpf("-.0004")):
    alpha, x, _ = bows(128, float(k))
    for p in (2, 3, 10, 129):
        val, r = calc(p, k)
        err = abs(val - alpha[p - 2])
        if err > m.mpf("5e-12") or abs(r - x[p - 2]) > m.mpf("1e-13"):
            raise ArithmeticError("disagreement")
        print(
            "sign",
            int(m.sign(k)),
            "p",
            p,
            "folded",
            m.nstr(val, 17),
            "absolute difference",
            m.nstr(err, 4),
        )
