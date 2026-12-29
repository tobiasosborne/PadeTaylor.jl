"""Compare continuum predictions to lattice data and stress-test a simple fit.

No fitted parameters enter the CFT values. The finite-size exponents are
empirical. A small extrapolation discrepancy is NOT an error estimate.
"""

import csv
import numpy as np
import mpmath as mp
from scipy.optimize import least_squares


def torus(tau):
    """Diagonal bosonic Ising partition function from three spin structures."""
    q = mp.exp(mp.pi*1j*tau)
    eta = q**(mp.mpf(1)/12)*mp.qp(q**2)
    return sum(abs(mp.jtheta(j, 0, q)) for j in [2, 3, 4])/(2*abs(eta))


def prediction():
    with mp.workdps(40):
        zi = torus(mp.j)
        values = [torus((mp.j-b)/m)/zi**m for m, b in [(2, 0), (3, 0), (2, 1), (3, 1)]]
        assert abs(values[0]-torus(2*mp.j)/zi**2) < mp.mpf("1e-32")
        assert abs(values[1]-torus(3*mp.j)/zi**3) < mp.mpf("1e-32")
        assert abs(values[2]*zi-1) < mp.mpf("1e-32")
        return np.array([float(v) for v in values])


def fit(n, y, degree=3, window=6, exponent=.25):
    x = n[-window:]**(-exponent)
    return np.polynomial.polynomial.polyfit(x, y[-window:], degree)


def read(name):
    data = np.loadtxt(name+".csv", delimiter=",", skiprows=1)
    return data[:, 0], data[:, 3:7]


def compare(name, expected):
    n, y = read(name)
    print(name, "largest finite system", y[-1])
    print("Cubic on six sizes", fit(n, y)[0])
    x = n[-1]**(-.25)
    holdout = np.polynomial.polynomial.polyval(x, fit(n[:-1], y[:-1]))
    print("Max holdout error for last size", np.max(abs(holdout-y[-1])))

    def residual(p):
        u = n**(-p[0])
        coef = fit(n, y, window=len(n), exponent=p[0])
        return (np.vander(u, 4, increasing=True)@coef-y).ravel()

    res = least_squares(lambda p: 1e6*residual(p), [.25], bounds=([.16], [.45]))
    if not res.success:
        raise ArithmeticError(res.message)
    print("Common fitted exponent with all sizes", res.x[0])
    print("Free-exponent intercepts", fit(n, y, window=len(n), exponent=res.x[0])[0])
    with open("fits-"+name+".csv", "w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow("degree window exponent R20 R30 R21 R31 largest_discrepancy".split())
        for degree in (2, 3, 4, 5):
            for window in range(degree+2, min(len(n), degree+4)+1):
                for p in (.22, .24, .25, .26, .28, 1/3):
                    val = fit(n, y, degree, window, p)[0]
                    writer.writerow([degree, window, p, *val, max(abs(val-expected))])
    return fit(n, y)


if __name__ == "__main__":
    np.set_printoptions(precision=10)
    expected = prediction()
    print("Ising (2,0), (3,0), (2,1), (3,1)", expected)
    coeff = compare("equal", expected)
    compare("unequal", expected)
    n, y = read("equal")
    n2, alt = read("alt-rank")
    diffs = alt - y[np.searchsorted(n, n2)]
    print("Largest projection-change shift", np.max(abs(diffs)))
    np.testing.assert_allclose(diffs, 0, atol=1e-9, rtol=0)
    with open("fit-curve.csv", "w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow("x R20 R30 R21 R31".split())
        for x in np.linspace(0, n[-6]**(-.25), 90):
            writer.writerow([x, *np.polynomial.polynomial.polyval(x, coeff)])
