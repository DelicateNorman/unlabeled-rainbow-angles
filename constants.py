"""Ball arithmetic audit of the profile and analytic estimates."""

from flint import arb as A, ctx

ctx.prec = 136
n = A(4) / 3
a = n * n
pi = A.pi()
x = (A(3) / 4).acos()


def require(ok):
    if not ok:
        raise ArithmeticError("bound")


require(A(".72273424") < x < A(".72273426"))
require((a - 1) / A(2).sqrt() / (a - A(".5")) ** A("1.5") > A(".37"))
require(1 / (2 * a - 1).sqrt() > A(".62"))
u = 1 / (2 * (a - 1).sqrt())
v = 1 / (a - 1).sqrt() + 1 / (4 * (a - 1) * (a - 1).sqrt())
require(u < A(".57") and v < A("1.51"))
E = A(".002")
d1 = E * (n + u) + n * E
d2 = E * (n + 2 * u + v) + 2 * E * (n + u) + 4 * E * n
require(d1 < A(".007") and d2 < A(".03"))
require(
    (x - (a - 1).sqrt() * E) / pi > A(".229")
    and (x + (a - 1).sqrt() * E) / pi < A(".231")
)
print("first/second derivative error bounds", d1.str(10), d2.str(10))
z = (1 + A(5).sqrt()) / 2
for j in [7, 1, 2, 4, 0]:
    z = j + 1 / z
h = (pi * z - x) / (2 * (a - 1).sqrt())
D = (2 + a) / 3
c = A(".0004")
require(abs(h) < A(".000007"))
require(abs(h) + c * (2 + abs(1 - D)) < A(".001"))
centers = [n * (a * (h + k * (a / 2 - D))).exp() for k in [c, -c]]
require(abs(centers[0] - centers[1]) > A(".0007"))
print("rotation", z.str(17), "slope constant", h.str(14))
print("center gap", abs(centers[0] - centers[1]).str(14))
