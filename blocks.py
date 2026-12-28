"""Direct discrete equations, per-head phase sampled by Gauss quadrature."""

import numpy as np
from numpy.polynomial.legendre import leggauss


def speed(p, length, depth=12, m=4):
    n = p.size
    step = length / n
    d = np.sqrt(2 * step / 3)
    gaps = 4.5 * d**3 * p
    angles = np.arcsin(gaps)
    x, w = leggauss(m)
    x = (x + 1) / 2
    w = w / 2
    # First m points integrate time, the rest integrate the energy to
    # each of those points. Last point is the start of a step.
    z = np.r_[x, (x[:, None] * x).ravel(), 0]
    phi = angles[:, None] * z
    slope = np.ones_like(phi)
    inertia = slope**2
    G = np.sin(phi) - d * np.cos(phi)
    for i in range(1, int(np.ceil(depth / step)) + 1):
        width = d + np.roll(gaps, i)[:, None]
        c, s = np.cos(phi), np.sin(phi)
        lag = width * c - d
        slope *= 1 - width * s / np.sqrt(1 - lag * lag)
        phi += np.arcsin(lag)
        inertia += slope**2
        G += slope * (np.sin(phi) - d * np.cos(phi))
    drop = angles * (G[:, :m] @ w)
    # K_{i+1}=q_{i+1}(K_i+drop_i); solve for its periodic value
    q = np.roll(1 - 1 / inertia[:, -1], -1)
    K = 0.0
    for f, a in zip(drop, q):
        K = (K + f) * a
    K = K / (1 - np.prod(q))
    trace = []
    for f, a in zip(drop, q):
        trace.append(K)
        K = (K + f) * a
    assert abs(K - trace[0]) < 1e-12
    partial = G[:, m:-1].reshape(n, m, m) @ w
    energy = np.array(trace)[:, None] + angles[:, None] * x * partial
    t = angles * (np.sqrt(inertia[:, :m] / energy) @ w)
    return d * np.mean(d + gaps) / np.mean(t) / np.sqrt(2 / 27)


if __name__ == "__main__":
    for n in (60, 120, 240, 480):
        p = np.ones(n)
        v = speed(p, 6)
        p[: n // 2] = 2 / 3
        p[n // 2 :] = 4 / 3
        print(n, "uniform", v, "layer pair", speed(p, 6), flush=True)
