"""Arb certificate for the compact frequency interval of the modulation test."""

from flint import acb, arb, ctx


def test(left, right):
    mid = (left + right) / 2
    rad = (right - left) / 2
    t = acb(0, mid)
    # Fourier transform of sech^2 on the positive half-line
    S = 1 - t * ((1 + t / 4).digamma() - ((2 + t) / 4).digamma()) / 2
    J = (S - 4 / (2 + t)) / 3
    eps = arb(0, rad * (1 - arb(2).log()) / 3)
    J += acb(eps, eps)
    k = mid + arb(0, rad)
    z = acb(0, k)
    y = (1 + 2 / (2 + z) - z * J) / (1 + 2 * z / 3)
    h = (
        -1 / (4 * (4 + k * k))
        - y.real / 4
        + 3 * (y.real * y.real + y.imag * y.imag) / 16
    )
    return (1 + k * k) * h


def cover():
    ctx.prec = 112
    stack = [(arb(0), arb(32), 0)]
    count = depth = 0
    while stack:
        a, b, d = stack.pop()
        if test(a, b) > arb(1) / 32:
            count += 1
            depth = max(depth, d)
        elif d < 25:
            m = (a + b) / 2
            stack.extend([(a, m, d + 1), (m, b, d + 1)])
        else:
            raise ArithmeticError((a, b))
    print(
        "interval [0,32]:", count, "boxes; max depth", depth, "scaled response > 1/32"
    )
    for k in (0, 1, 2, 4, 6, 10, 20, 32):
        print(k, "response", (test(arb(k), arb(k)) / (1 + k * k)).str(14))


if __name__ == "__main__":
    cover()
