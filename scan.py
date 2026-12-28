"""Midpoint discretization of the limiting layer equations (exploratory)."""

import numpy as np


def moments(p, length, tail=12):
    n = len(p)
    d = length / n
    u = np.ones(n)
    v = np.zeros(n)
    mom = np.zeros(n)
    j = np.zeros(n)
    a = np.sqrt(p)
    c = np.cosh(d * a)
    s = np.sinh(d * a)
    order = np.arange(n)

    def add(order, factor):
        nonlocal u, v, mom, j
        C, S, A = c[order], s[order], a[order]
        if factor != 1:
            C, S = np.cosh(factor * d * A), np.sinh(factor * d * A)
        # Integrate 1/u^2 and 1/u^4 using tanh(A t)/A and linear fractional variable.
        h = S / (A * C)
        t = h / (1 + (v / u) * h)
        mom += t / u**2
        j += (t - v / u * t**2 + ((v / u) ** 2 - A**2) * t**3 / 3) / u**4
        u, v = C * u + S / A * v, S * A * u + C * v

    add(order, 0.5)
    for _ in range(int(tail / d)):
        order = (order - 1) % n
        add(order, 1)
    return mom, j


def ratio(p, length, tail=12):
    d = length / len(p)
    mom, j = moments(p, length, tail)
    f = p * (3 - 2 * mom)
    a = np.exp(-d / j)
    r = 0
    for ai, bi in zip(a, (1 - a) * j * f):
        r = ai * r + bi
    r = r / (1 - np.prod(a))
    w = np.empty_like(p)
    for i in range(len(a)):
        w[i] = j[i] * f[i] + np.sqrt(a[i]) * (r - j[i] * f[i])
        r = a[i] * r + (1 - a[i]) * j[i] * f[i]
    return (p * np.sqrt(j / w)).mean()


if __name__ == "__main__":
    for left, right in [(3, 6), (3, 9), (3, 12), (2.1, 9), (2.1, 18), (2.1, 60)]:
        print("layer pair", left, right)
        x = np.arange(360) / 360
        p = np.where(x < (right - 4.5) / (right - left) - 1e-10, left, right) / 4.5
        for length in [0.4, 1, 1.5, 2, 4, 8]:
            print("L", length, "time ratio %.9f" % ratio(p, length, 9), flush=True)
