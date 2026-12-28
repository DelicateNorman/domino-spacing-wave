"""Rigorous enclosures of C for rational piecewise constant profiles."""

from flint import arb as R, ctx


def moments(p, i, lag, width, root_min):
    u, v = R(1), R(0)
    L = J = R(0)
    # lag into block i, then trace backwards through whole blocks
    for _ in range(161):
        a = p[i].sqrt()
        C, S = (lag * a).cosh(), (lag * a).sinh()
        z = v / u
        w = S / (a * C + z * S)
        L += w / (u * u)
        J += (w - z * w * w + (z * z - p[i]) * w**3 / 3) / (u**4)
        u, v = C * u + S / a * v, S * a * u + C * v
        if u > 100000:
            return L + R(0, (1 / root_min / u**2).upper()), J + R(
                0, (1 / root_min / u**4).upper()
            )
        i = (i - 1) % len(p)
        lag = width
    raise ArithmeticError("history cap")


def cost(length, values, steps, prec=140):
    ctx.prec = prec
    p = [R(a) / b for a, b in values]
    a = min(x.lower() for x in p)
    b = max(x.upper() for x in p)
    if not a > R(4) / 9:
        raise ArithmeticError("gap range")
    width = R(length[0]) / length[1] / len(p)
    dt = width / steps
    err = R(0, ((b / a - 1) * dt / 2).upper())
    layers = []
    for i, x in enumerate(p):
        for j in range(steps):
            L, J = moments(p, i, (2 * j + 1) * dt / 2, width, a.sqrt())
            f = x * (3 - 2 * (L + err))
            J += err
            if not (f > 0 and J > 0):
                raise ArithmeticError("refine mesh")
            layers.append((x, f, J))

    def compare(upper):
        side = R.upper if upper else R.lower
        A, B = R(1), R(0)
        coeff = []
        for _, f, J in layers:
            z = side(J)
            e = (-dt / z).exp()
            q = side(f) * z * (1 - e)
            coeff.append((e, q))
            A, B = e * A, e * B + q
        w = B / (1 - A)
        edges = []
        for e, q in coeff:
            end = w * e + q
            edges.append(side(w.union(end)))
            w = end
        return edges

    low = compare(False)
    high = compare(True)
    total = R(0)
    for (x, _, J), lo, hi in zip(layers, low, high):
        if not lo > 0:
            raise ArithmeticError("energy sign")
        total += x * (J / lo.union(hi)).sqrt()
    return total / len(layers)


def verdict(length, values, steps):
    def pair(x):
        return (
            type(x) in (tuple, list)
            and len(x) == 2
            and all(type(k) is int and 1 <= k <= 100000 for k in x)
        )

    if not (
        pair(length)
        and type(values) in (tuple, list)
        and 1 <= len(values) <= 128
        and all(pair(x) and 9 * x[0] > 4 * x[1] for x in values)
        and type(steps) is int
        and 1 <= steps
        and steps * len(values) <= 50000
    ):
        return "invalid"
    try:
        c = cost(length, values, steps)
        if not c.is_finite():
            return "unresolved"
        print("C:", c.lower().str(11), c.upper().str(11))
        if c < 1:
            return "faster"
        if c > 1:
            return "slower"
    except ArithmeticError:
        pass
    return "unresolved"


if __name__ == "__main__":
    a, b, c = (2, 3), (4, 3), (1, 1)
    for p in [[a, b], [a, c, b], [b, c, a], [(1, 2), (3, 2)], [(3, 2)]]:
        result = verdict((6, 1), p, 7200)
        print(p, result)
        if result != "slower":
            raise ValueError("not separated")
    for args in [((6, 1), [c], 12), ((6, 1), [a, b], 40), ((1, 1000), [a, b], 4)]:
        if verdict(*args) != "unresolved":
            raise ValueError("inconclusive control")
    for args in [
        ((1, 0), [a], 1),
        ((1, 1), [], 1),
        ((1, 1), [(4, 9)], 2),
        ((1, 1), [a], -2),
        ((1, 1), [a], True),
        ((1, 1), [(0, 1)], 1),
    ]:
        if verdict(*args) != "invalid":
            raise ValueError("invalid control")
    print("3 inconclusive and 6 invalid controls; none accepted as faster")
