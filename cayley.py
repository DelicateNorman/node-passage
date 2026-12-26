"""Independent floating-point check. Uses Cayley factors over a full period."""

import numpy as np
from scipy.integrate import simpson
from scipy.optimize import brentq


def cayley(a, n):
    # Use (x, gamma dx/dt), without momentum normalization.
    x = y = 1.0
    z = w = 0.0
    h = np.pi / n
    for t in (2 * np.arange(n) + 1) * h:
        q = a * np.cos(t)
        g = h / np.sqrt(1 + (2 / 7 - q) ** 2)
        p = (q * (q - 2 / 7) - 0.93**2) * g
        d = g * p
        m = (1 + d) / (1 - d)
        j = 2 * g / (1 - d)
        k = 2 * p / (1 - d)
        x, z, w, y = m * x + j * w, m * z + j * y, k * x + m * w, k * z + m * y
    return (x + y) / 2


def compare(n):
    def D(a):
        return (4 * cayley(a, 2 * n) - cayley(a, n)) / 3

    edges = [
        brentq(lambda a: D(a) + 1, left, right)
        for left, right in [(1.0, 1.1), (1.1, 1.25)]
    ]
    s = np.linspace(0, 5, 1025)
    c = D(1.30 * np.exp(-((s + 0.225j) ** 2)))
    L = simpson(abs(np.arccos(c).imag), x=s) / np.pi
    print(n, edges, L, (3 - 2 * 0.93 / np.hypot(1, 2 / 7)) * 0.225 - L, flush=True)
    assert 1.011 < edges[0] < 1.012 and 1.173 < edges[1] < 1.174 and 0.265 < L < 0.26708


if __name__ == "__main__":
    for n in [128, 512, 1024]:
        compare(n)
