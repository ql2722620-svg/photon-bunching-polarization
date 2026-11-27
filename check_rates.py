"""Numerically cross-check the fixed-polarization curve from the integral definition.

Each interior maximum is located via its integrated derivative. The figure
instead uses a closed antiderivative and derivative-free maximization.
"""
from math import e, exp, isclose, log

from scipy.integrate import quad
from scipy.optimize import brentq

from figure import matched_base


def integral_base(v):
    alpha, beta = (1 + v) / 2, (1 - v) / 2

    def value(u, s):
        return alpha * s * u + beta * (1 - s) * (1 - u)

    def derivative(s):
        def integrand(u):
            return (alpha * u - beta * (1 - u)) / value(u, s)
        return quad(integrand, 0, 1, epsabs=1e-12, epsrel=1e-12)[0]

    optimum = brentq(derivative, 0.05, 0.9999, xtol=1e-13)
    mean_log = quad(lambda u: log(value(u, optimum)), 0, 1,
                    epsabs=1e-12, epsrel=1e-12)[0]
    return alpha / (2 * exp(mean_log))


def main():
    for v in (0.0, 0.1, 0.25, 0.5, 0.75, 1.0):
        expected = 1.0 if v == 0 else e / 2 if v == 1 else integral_base(v)
        plotted = matched_base(v)
        if not isclose(plotted, expected, rel_tol=1e-10, abs_tol=1e-12):
            raise ArithmeticError(f"Mismatch at v={v}: {plotted} vs {expected}")
        print(f"v={v:.2f}  equal-purity base={expected:.10f}  "
              f"pure-reference base={e * (1 + v) / 4:.10f}")


if __name__ == "__main__":
    main()
