"""One set of curves, two measurements.

Nystrom quadrature diagonalizes the Airy kernel on a moving half-line.
A second calculation integrates Painleve II itself above the real axis.
Contours are closed by complex conjugation. No matrix eigenvalue is used
to start or guide the ODE integration. The fixed, integer-aligned strips
happen to isolate the poles for the three chosen thresholds.
"""

import csv
from functools import lru_cache

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.linalg import eigvalsh
from scipy.optimize import brentq
from scipy.special import airy


@lru_cache(maxsize=8)
def quadrature(n):
    x, w = leggauss(n)
    return (x + 1) / 2, w / 2


def eigenvalues(s, n=80, end=16., hankel=False):
    a, w = quadrature(n)
    w = np.sqrt((end - s) * w)
    if hankel:  # Airy kernel on translated half-line equals H_s squared.
        x = (end - s) * a
        H = airy(x[:, None] + x[None, :] + s)[0]
        lam = np.sort(eigvalsh(H * w[:, None] * w[None, :]) ** 2)[::-1]
    else:
        x = s + (end - s) * a
        A, B, _, _ = airy(x)
        delta = x[:, None] - x[None, :]
        np.fill_diagonal(delta, 1)
        K = (A[:, None] * B[None, :] - B[:, None] * A[None, :]) / delta
        np.fill_diagonal(K, B * B - x * A * A)
        lam = eigvalsh(K * w[:, None] * w[None, :])[::-1]
    return lam


def levels(s):
    # The Hankel version keeps the tiny positive eigenvalues positive.
    lam = eigenvalues(s, hankel=True)[:6]
    if min(lam) <= 0 or max(lam) >= 1:
        raise ArithmeticError("Increase precision for the plotted range.")
    return np.log1p(-lam) - np.log(lam)


def crossings(energy, **kwargs):
    # Use occupation numbers to bracket a crossing. Energies of modes
    # far above the threshold can exceed the direct quadrature range.
    target = 1 / (1 + np.exp(energy))
    n = np.count_nonzero(eigenvalues(-7., **kwargs) > target)
    def value(x, j):
        return eigenvalues(x, **kwargs)[j] - target
    return np.array([brentq(value, -7, 1, args=(j,)) for j in range(n)])


def contour_poles(energy, height=.24, start=10.):
    """Use residues of H and x H. Each pole of q has residue +1 in H."""
    m = np.sqrt(1 + np.exp(energy))
    ai, aip, _, _ = airy(start)
    initial = np.array([m * ai, m * aip, 0, 0], dtype=complex)

    def advance(a, b, values):
        def rhs(t, u):
            x = a + (b - a) * t
            q, v = u[:2]
            H = v*v - x*q*q - q**4
            return (b-a)*np.array([v, x*q+2*q**3, H, x*H])
        sol = solve_ivp(rhs, [0., 1.], values, method="DOP853", rtol=3e-14,
                        atol=[1e-26, 1e-26, 4e-17, 4e-17])
        if not sol.success:
            raise ArithmeticError(sol.message)
        return sol.y[:, -1]

    p = start + height*1j
    u = advance(start, p, initial)
    moments = []
    for x in range(1, -8, -1):
        z = x + height*1j
        u = advance(p, z, u)
        p = z
        m0 = advance(p, x, u)
        moments.append(np.imag(m0[2:]) / np.pi)
    counts, first = np.array(moments).T
    np.testing.assert_allclose(counts, np.rint(counts), rtol=0, atol=1e-8)
    jumps = np.diff(np.rint(counts))
    if counts[0] > .5 or np.any((jumps < 0) | (jumps > 1)):
        raise ArithmeticError("Use narrower strips for these parameters.")
    return np.diff(first)[jumps == 1]


def main():
    with open("edge-poles.csv", "w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["E", "level", "Airy", "PII", "absolute_difference"])
        for E, expected in [(-2, 3), (0, 4), (2, 5)]:
            p = crossings(E)
            p2 = crossings(E, n=112, end=18., hankel=True)
            ode = contour_poles(E)
            ode2 = contour_poles(E, height=.18, start=9.)
            if len(p) != expected:
                raise ArithmeticError("Check bracketing and energy convention.")
            np.testing.assert_allclose(p, p2, atol=1e-10, rtol=0)
            np.testing.assert_allclose(p, ode, atol=1e-9, rtol=0)
            np.testing.assert_allclose(p, ode2, atol=1e-9, rtol=0)
            print("E =", E, "crossings", p, "max discrepancy", max(abs(p-ode)))
            for j, (a, b) in enumerate(zip(p, ode), 1):
                writer.writerow([E, j, a, b, abs(a-b)])
    with open("edge-curves.csv", "w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["s"] + ["e%d" % k for k in range(1, 7)])
        for s in np.linspace(-7, 1, 321):
            writer.writerow([round(s, 5), *np.round(levels(s)[:6], 9)])


if __name__ == "__main__":
    main()
