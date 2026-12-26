"""Independent structural checks on reflection, the harmonic cutoff and cosine transform."""

from flint import arb as R, acb as C
from verify import pi, N
import sympy as s


def reflection():
    x, y, z, w = s.symbols("x y z w", real=True)
    U = s.Matrix([[x, z], [w, y]])
    K = s.diag(1, -1)
    M = K * U.adjugate() * K * U
    S = U * K * U.adjugate() * K
    assert s.expand(M.trace() / 2 - 2 * x * y + 1) == 1 - U.det()
    # w=x+i p, inverse basis has a common factor 1/2.
    Q = s.Matrix([[1, s.I], [1, -s.I]])
    B = (Q * S * Q.inv()).expand()
    assert s.expand(B[0, 1] - s.I * (U.T * U)[0, 1]) == 0
    h = s.symbols("h", nonzero=True)
    W = s.diag(h, 1 / h)
    assert s.expand((W * B * W.inv())[0, 1] - h**2 * B[0, 1]) == 0
    print("monodromy, reversal and phase factors")


def laurent():
    a0, a1, c1, c2, v = s.symbols("a0 a1 c1 c2 v")
    a = a0 + a1 * (v + 1 / v)
    c = c1 * v + c2 * v * v

    def square(p):
        return s.expand(p * s.conjugate(p).subs(s.conjugate(v), 1 / v))

    z = square(a) - square(c)
    assert z.coeff(v, 2) == a1 * s.conjugate(a1)
    assert z.coeff(v, 1) == a1 * s.conjugate(a0) + a0 * s.conjugate(
        a1
    ) - c2 * s.conjugate(c1)
    print("two determinant harmonics")


def cosine():
    # Deliberately complex values: sign and factor of two matter.
    vals = [
        C(2, 3)
        + C(-1, 2) * ((2 * k + 1) * pi * 31 / (2 * N)).cos()
        + C(1, 4) * ((2 * k + 1) * pi * (2 * N - 13) / (2 * N)).cos()
        for k in range(N)
    ]
    d = C.dft(vals + vals[::-1])
    for k in range(N):
        v = d[k] * C(0, -pi * k / (2 * N)).exp() / N
        if k == 0:
            v /= 2
        exact = {0: C(2, 3), 13: C(-1, -4), 31: C(-1, 2)}.get(k, C(0))
        assert v.contains(exact) and abs(v - exact) < R(1) / 10**25
    print("complex cosine transform including a negative alias")


if __name__ == "__main__":
    reflection()
    laurent()
    cosine()
