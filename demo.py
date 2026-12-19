"""Sorted rainbow lists for two fixed, distinct analytic profiles. Exploratory."""

from math import acos, pi, sqrt
import numpy as np

A = 16 / 9
kc = 4e-4
D = (2 + A) / 3
omega = (1 + sqrt(5)) / 2
for a in (7, 1, 2, 4, 0):
    omega = a + 1 / omega
h = (pi * omega - acos(0.75)) / (2 * sqrt(A - 1))


def g(s, k):
    return (s - A) * (h + k * ((s + A) / 2 - D))


def angle(t, k):
    b = np.cos(t)
    return np.arccos(b / np.sqrt(A)) + b * np.sqrt(A - b * b) * (
        2 * h + 4 * k / 3 * (b * b - 1)
    )


def slope(t, k):
    b = np.cos(t)
    s = b * b
    return (
        np.sin(t)
        / np.sqrt(A - s)
        * (
            1
            - (A - 2 * s) * (2 * h + 4 * k / 3 * (s - 1))
            - 2 * s * (A - s) * 4 * k / 3
        )
    )


def bows(count, k):
    p = np.arange(2, count + 2, dtype=float)
    lft = 0 * p
    rt = 0 * p + pi / 4
    for _ in range(44):
        mid = (lft + rt) / 2
        low = slope(mid, k) < 1 / p
        lft = np.where(low, mid, lft)
        rt = np.where(low, rt, mid)
    t = (lft + rt) / 2
    b2 = np.cos(t) ** 2
    # Evaluate small correction without subtracting two large phases.
    correction = 2 * p * (angle(t, k) - pi * omega) - 2 * t
    phase = np.remainder(2 * pi * np.remainder(p * omega, 1) + correction, 2 * pi)
    return np.minimum(phase, 2 * pi - phase), b2, correction


if __name__ == "__main__":
    print("rotation number", omega, "h", h)
    print("center indices", *[float(np.sqrt(A) * np.exp(-g(0, k))) for k in (kc, -kc)])
    counts = [32, 256, 2048, 16384, 65536, 262144]
    x = bows(counts[-1], kc)[0]
    y = bows(counts[-1], -kc)[0]
    for n in counts:
        ix = np.argsort(x[:n])
        iy = np.argsort(y[:n])
        print(
            n,
            "labeled",
            f"{max(abs(x[:n] - y[:n])):.9g}",
            "sorted",
            f"{max(abs(x[ix] - y[iy])):.9g}",
            "moved",
            sum(ix != iy),
        )
