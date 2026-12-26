"""Floating-point diagnostics only; long pulses run out of precision."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

b = 0.93
u = 2 / 7


def pulse(s):
    return 1.30 * np.exp(-s * s)


def prop(A, T=np.pi, tol=2e-12, phase=0):
    def g(t, y):
        c = A(t) * np.cos(t + phase)
        z = (1 + (u - c) ** 2) ** -0.5
        force = b - (c * c - u * c) / b
        return y[2] * b * z, y[3] * b * z, -force * z * y[0], -force * z * y[1]

    sol = solve_ivp(g, [0, T], [1, 0, 0, 1], method="DOP853", rtol=tol, atol=tol * 0.02)
    assert sol.success
    return sol.y[:, -1]


def h(T, phase=0, tol=1e-11, L=6.3):
    a, v, c, d = prop(lambda t: pulse(t / T), L * T, tol, phase)
    return np.array([[a, v], [c, d]])


def crit(T, tol=1e-11):
    m = h(T, tol=tol)
    return m[:, 0] @ m[:, 1]


def test(T, phase, tol=1e-11):
    a, v, c, d = h(T, phase, tol).ravel()
    x, y, w, z = h(T, -phase, tol).ravel()
    return np.hypot(a * z + v * w - c * y - d * x, a * y + v * x + c * z + d * w) / 2


def run(tol):
    for left, right in [(2, 5), (30, 40), (70, 80), (120, 130), (160, 180), (210, 230)]:
        T = brentq(lambda t: crit(t, tol), left, right)
        print(
            "root",
            "%.10f" % T,
            "column product, phase offsets pi/4, pi/2, pi",
            *(f"{test(T, p, tol):.4g}" for p in [0, np.pi / 4, np.pi / 2, np.pi]),
            flush=True,
        )


if __name__ == "__main__":
    for tol in [1e-11, 3e-13]:
        print("tol", tol, flush=True)
        run(tol)
