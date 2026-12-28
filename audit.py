"""Separate numerical checks: direct quadrature and transfer of low-order moments."""

import numpy as np
import mpmath as mp
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline


def response(k):
    # Linearize the initial-value solution, without the reduced kernel.
    mp.mp.dps = 52
    z = k * mp.j

    def u(t):
        # Convolution of sinh(t-v) cosh(v) exp(-z v)
        def e(w):
            return mp.expm1(w * t) / w

        return (mp.exp(t) * (e(-z) + e(-2 - z)) - mp.exp(-t) * (e(2 - z) + e(-z))) / 4

    def slope(m):
        return -m * mp.quad(
            lambda t: u(t) * mp.sech(t) ** (m + 1), [0, 1, 2, 4, 8, 16, 32, 64]
        )

    L, J = slope(2), slope(4)
    assert abs(L + 1 / (2 + z)) < mp.mpf("1e-45")
    Y = (1 - 2 * L - z * J) / (1 + 2 * z / 3)
    D = -(abs(L) ** 2) / 4 - Y.real / 4 + 3 * abs(Y) ** 2 / 16
    print(k, "direct response", mp.nstr(D, 22), flush=True)


def numerical(p, n):
    # Propagate backward using a finite closed system for the integrals:
    # u'=v, v'=pu, L'=u^-2, J'=u^-4. Here x denotes the front position.
    length = 6 / len(p)
    grid = np.linspace(0, length, n + 1)

    def moment(i, t):
        s = np.array([1.0, 0.0, 0.0, 0.0])
        while s[0] < 1e7:

            def rhs(tt, z):
                u, v = z[:2]
                return v, p[i] * u, u**-2, u**-4

            if t > 0:
                sol = solve_ivp(rhs, (0, t), s, method="DOP853", rtol=1e-12, atol=2e-14)
                assert sol.success
                s = sol.y[:, -1]
            i = (i - 1) % len(p)
            t = length
        return s[2:]

    moments = [
        CubicSpline(grid, np.stack([moment(i, t) for t in grid])) for i in range(len(p))
    ]

    def run(value):
        state = [value, 0.0]
        for i, m in enumerate(moments):

            def rhs(x, z):
                L, J = m(x)
                return p[i] * (3 - 2 * L) - z[0] / J, p[i] * np.sqrt(J / z[0])

            sol = solve_ivp(
                rhs,
                (0, length),
                state,
                max_step=length / (2 * n),
                rtol=2e-12,
                atol=1e-14,
                method="DOP853",
            )
            assert sol.success
            state = sol.y[:, -1]
        return state

    a = run(0.5)[0]
    b = run(1.5)[0] - a
    v = (a - 0.5 * b) / (1 - b)
    end, c = run(v)
    assert abs(v - end) < 1e-10
    print(p, n, "C %.10f" % (c / 6), "closure", abs(v - end), flush=True)


if __name__ == "__main__":
    for p in [[2 / 3, 4 / 3], [2 / 3, 1, 4 / 3], [4 / 3, 1, 2 / 3]]:
        for n in (28, 56):
            numerical(p, n)
    for k in (1, 4, 10):
        response(k)
