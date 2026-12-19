"""Arb checks of the annular controls and necessary inequalities, not an existence test."""

from flint import arb, acb, ctx

ctx.prec = 180
pi = arb.pi()
r0 = arb(3) / 5
p0 = arb(4) / 5
L = 4 * pi * r0


def checked(z):
    assert z.imag.contains(0) and z.real.rad() < arb("1e-36")
    return z.real


def enclose(u):
    H = (arb(8) + u) / 6
    F = -arb(3) * u / 50

    def val(x, ana, j):
        p = (1 - x * x).sqrt(analytic=ana)
        r = (p + (p * p - 4 * H * F).sqrt(analytic=ana)) / (2 * H)
        k = H - F / r**2
        w = r / (p * k)
        # half height, half length, area/(4pi), K integral/(4pi),
        # volume of the solid of revolution/(2pi), mode-one bulk Q/(2pi)
        return (
            1 / k,
            1 / (p * k),
            w,
            w * (p / r) * k,
            r**2 / k,
            w * ((x * k) ** 2 + p**2 / r**2 - ((p / r) ** 2 + k**2) * p**2),
        )[j]

    z, s, m, kg, vol, bulk = [
        checked(acb.integral(lambda x, ana: val(x, ana, j), 0, r0)) for j in range(6)
    ]
    a = z + p0
    V = 2 * pi * (vol - (1 - p0) ** 2 * (2 + p0) / 3)
    W = 4 * pi * m * H**2
    Q = 2 * pi * (bulk + r0 * p0**2)
    assert a > 1 and V > 0 and s > z
    assert (4 * pi * kg).overlaps(L)
    assert Q.overlaps(4 * pi * p0 * F)
    assert W.overlaps(L) if u == 0 else W > L
    assert Q.contains(0) if u == 0 else u * Q < 0
    print(f"u={u:+d}: a, half length, liquid volume, W, integral K, Q[p cos]")
    print("  " + "  ".join(t.str(14) for t in (a, s, V, W, 4 * pi * kg, Q)))
    return a, V, W, 4 * pi * kg, Q


def check(u, row):
    a, V, W, K, Q = row
    assert a > 1 and V > 0
    assert W.overlaps(L) if u == 0 else W > L
    assert K.overlaps(L) and K.rad() < arb("1e-30")
    assert Q.overlaps(-4 * pi * p0 * 3 * u / 50) and Q.rad() < arb("1e-30")


def main():
    assert __debug__
    alpha = r0.asin()
    gap = (r0 / (arb(43) / 50)) * (3 * pi / (7 * alpha)) ** 2 - 2 * (1 + arb(1) / 49)
    assert gap > 0
    print("uniform m=0 gap / H^2 at least", gap.str(14))
    rows = {}
    for u in (-1, 0, 1):
        rows[u] = enclose(u)
        check(u, rows[u])
    a, V, W, K, Q = rows[-1]
    bad = [
        (1, V, W, K, Q),
        (a, -V, W, K, Q),
        (a, V, L - 1, K, Q),
        (a, V, W, -K, Q),
        (a, V, W, K, Q - 4 * pi * r0 * p0**2),
        (a, V, W, K, -Q),
        (a, V, W, K, arb(0, 100)),
        (a, V, W, arb(0, 100), Q),
    ]
    for row in bad:
        try:
            check(-1, row)
        except AssertionError:
            continue
        raise RuntimeError("bad control accepted")
    print(len(bad), "corrupt control rows rejected (including reversed Robin sign)")
    # Check only the non-strict coverage bound and the strict energy upper bound here.
    for h in (arb(1) / 20, arb(3) / 5, arb(19) / 20):
        length = 4 * pi * h
        W = 4 * pi * h
        assert W.overlaps(length) and W < 2 * pi + 3 * length / 4
    print("W=L and 2 pi-L/4>0 alone do not identify a handle")


if __name__ == "__main__":
    main()
