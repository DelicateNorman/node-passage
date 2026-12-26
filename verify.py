"""Frozen half-period propagator for the Gaussian node problem. See proof.md."""

from flint import acb as C, arb as R, acb_series, ctx

if not __debug__:
    raise RuntimeError("run with assertions enabled")
ctx.prec = 115
ORDER = 45
STEPS = 26
ctx.cap = ORDER
pi = R.pi()
u = R(2) / 7
b = R(93) / 100
peak = R(13) / 10
nu = b / (1 + u**2).sqrt()
dt = pi / STEPS
rad = R(37) / 100
ratio = dt / rad
eps = (10 * rad).exp() * ratio ** (ORDER + 1) / (1 - ratio)
times = [acb_series([j * dt, dt]).cos() for j in range(STEPS)]


def constants():
    # Complex time disks for local Taylor steps.
    q = R(14) / 10 * rad.cosh()
    d = R(32) / 100 * rad.cosh() + R(14) / 10 * rad.sinh()
    assert d < 1 and (b + q * (q + u) / b) / (1 - d * d).sqrt() < 10
    # Complex ellipses for the interpolation remainder.
    semiminor = (rho - 1 / rho) / 2
    semimajor = (rho + 1 / rho) / 2
    strip = R(9) / 40 + R(2) / 5 * semiminor
    assert strip < R(1) / 2
    q = R(167) / 100
    d = R(72) / 100
    assert peak * (R(1) / 4).exp() < q and q / (2 * R(1).exp()).sqrt() < d
    assert peak * (1 + semimajor) / 2 < q and peak * semiminor / 2 < d
    assert (b + q * (q + u) / b) / (1 - d * d).sqrt() < 7 and (14 * pi).exp() < R(
        10
    ) ** 20
    # Tail of integrated exponent on the two rays.
    assert 10 * 2 * peak * (R(9) ** 2 / 40**2 - 16).exp() / 8 < R(1) / 10**6
    print("time disks, Chebyshev ellipses, Gaussian tails", flush=True)


def frozen(a):
    assert abs(a) < R(14) / 10 and abs(a.imag) < R(32) / 100
    x = y = C(1)
    z = w = C(0)
    for cos in times:
        q = cos * a
        g = dt * (1 + (q - u) ** 2).rsqrt()
        up = (b * g).coeffs() + [C(0)] * ORDER
        down = (((q - u) * q / b - b) * g).coeffs() + [C(0)] * ORDER
        U = [C(1)]
        V = [C(0)]
        W = [C(0)]
        Y = [C(1)]
        for n in range(1, ORDER + 1):
            aa = bb = cc = dd = C(0)
            for k in range(n):
                j0 = n - 1 - k
                aa += up[k] * W[j0]
                bb += up[k] * Y[j0]
                cc += down[k] * U[j0]
                dd += down[k] * V[j0]
            U.append(aa / n)
            V.append(bb / n)
            W.append(cc / n)
            Y.append(dd / n)
        e = R(0, eps)
        m, j, k, h = [sum(t) + C(e, e) for t in (U, V, W, Y)]
        x, z, w, y = m * x + j * w, m * z + j * y, k * x + h * w, k * z + h * y
    return x, z, w, y


rho = R(19) / 10
N = 121
delta = 4 * R(10) ** 20 * rho ** (-N) / (1 - 1 / rho)
d2delta = 4 * R(10) ** 20 * N**4 * rho ** (-N) / (1 - (1 + R(1) / N) ** 4 / rho)


def samples(center, half, shift=None):
    vals = []
    for k in range(N):
        v = center + half * (pi * (2 * k + 1) / (2 * N)).cos()
        a = C(v) if shift is None else peak * (-(C(v, shift) ** 2)).exp()
        x, z, w, y = frozen(a)
        vals.append(2 * x * y - 1)
    ab = C.dft(vals + vals[::-1])
    coef = [(ab[k] * C(0, -pi * k / (2 * N)).exp()) / N for k in range(N)]
    coef[0] /= 2
    return coef


def make_poly(coef):
    # Direct Chebyshev evaluation with certified high-order tail
    cutoff = 52
    extra = sum(abs(t) for t in coef[cutoff:]) + delta
    curvature = d2delta + sum(k**4 * abs(t) for k, t in enumerate(coef))

    def D(s):
        return sum(v * s.chebyshev_t(k) for k, v in enumerate(coef[:cutoff]))

    return D, extra.abs_upper(), curvature.abs_upper()


def real_band(approx, grid=5200):
    assert grid == 5200
    D, e, M = approx
    h = R(2) / grid
    v = [D(-1 + i * h).real for i in range(grid + 1)]
    for n in (1011, 1173):
        x, y = v[4 * n], v[4 * (n + 1)]
        assert (x + 1) * (y + 1) < 0 and abs(x + 1) > e and abs(y + 1) > e
        print("edge", n, float(x + 1), float(y + 1), flush=True)
    for i, (x, y) in enumerate(zip(v, v[1:])):
        z = x.union(y) + R(0, e + M * h * h / 8)
        assert z < 1
        j = i // 4
        if j in (1011, 1173):
            slope = (y - x + R(0, 2 * e)) / h + R(0, M * h)
            if j == 1011:
                assert slope < 0
            else:
                assert slope > 0
        elif 1012 <= j < 1173:
            assert z < -1
        else:
            assert z > -1
    print("two simple edges in (1.011,1.012) and (1.173,1.174)", flush=True)


eta = R(9) / 40


def check_budget(parts, gap):
    assert len(parts) == 5
    assert sum(parts) + R(1) / 10**6 < (3 - 2 * nu) * eta - gap


def reject(f, *args):
    try:
        f(*args)
    except AssertionError:
        return
    raise ArithmeticError("bad input accepted")


def complex_strip(grid=2048):
    h = R(2) / grid
    parts = []
    total = R(0)
    for k in range(5):
        D, e, M = make_poly(samples(R(4 * k + 2) / 5, R(2) / 5, eta))
        err = e + M * h * h / 8

        def maj(x):
            z = D(x)
            return ((abs(z - 1) + abs(z + 1)) / 2 + err).abs_upper().acosh()

        v = [maj(-1 + i * h) for i in range(grid + 1)]
        parts.append(sum(x.max(y) for x, y in zip(v, v[1:])) * h * R(2) / 5 / pi)
        total += parts[-1]
        print(
            "panel",
            k,
            "tail",
            float(e),
            "curvature",
            float(M),
            "cumulative",
            float(total),
            flush=True,
        )
    total += R(1) / 1000000
    print("excess", (3 - 2 * nu) * eta - total)
    check_budget(parts, R(1) / 200)
    reject(check_budget, parts[:-1], R(1) / 200)
    reject(check_budget, parts, R(6) / 1000)
    print("rejected omitted panel and excessive margin")


if __name__ == "__main__":
    constants()
    poly = make_poly(samples(peak / 2, peak / 2))
    real_band(poly)
    D, e, M = poly
    reject(real_band, (lambda x: D(x) + R(1) / 100, e, M))
    reject(real_band, poly, 5199)
    print("rejected shifted discriminant and incomplete grid", flush=True)
    complex_strip()
