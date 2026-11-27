"""Reproduce the finite-photon certificates for the mixed-polarization paper.

Run with Python 3.10+ and SymPy: python verify.py
All probability calculations and all comparisons below use exact arithmetic.
"""

from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod

import sympy as sp
from sympy.polys.domains import ZZ_I
from sympy.polys.rings import ring


PAULI = (
    sp.Matrix([[0, 1], [1, 0]]),
    sp.Matrix([[0, -sp.I], [sp.I, 0]]),
    sp.diag(1, -1),
)
IDENTITY = sp.eye(2)


def scaled_states(visibility, aligned):
    """The six matrices 4d (|x><x| tensor rho), for visibility p/d."""
    p, d = visibility.numerator, visibility.denominator
    states = []
    for axis in PAULI:
        for sign in (1, -1):
            spatial = IDENTITY + sign * axis
            nominal_axis = PAULI[2] if aligned else sign * axis.conjugate()
            internal = d * IDENTITY + p * nominal_axis
            states.append(sp.kronecker_product(spatial, internal))
    return states


def inverse_determinant_terms(states):
    """Positive-degree coefficients of 1 - det(I - sum_j t_j A_j)."""
    polynomial_ring, *variables = ring("t0,t1,t2,t3,t4,t5", ZZ_I)
    one, zero = polynomial_ring.one, polynomial_ring.zero
    matrix = []
    for row in range(4):
        entries = []
        for col in range(4):
            value = one if row == col else zero
            for variable, state in zip(variables, states):
                value = value - variable * ZZ_I.from_sympy(state[row, col])
            entries.append(value)
        matrix.append(entries)
    determinant = zero
    for order in permutations(range(4)):
        inversions = sum(a > b for i, a in enumerate(order) for b in order[i+1:])
        term = prod((matrix[i][j] for i, j in enumerate(order)), start=one)
        determinant += (-1 if inversions % 2 else 1) * term
    terms = []
    for powers, coefficient in (one - determinant).items():
        if coefficient.y != 0 or not any(powers):
            raise ArithmeticError("Non-real coefficient or non-unit constant.")
        terms.append((powers, int(coefficient.x)))
    return terms


def moments(states, multiplicities):
    """Extract Gaussian moments using the reciprocal-determinant identity."""
    terms = inverse_determinant_terms(states)

    @cache
    def coefficient(target):
        if not any(target):
            return 1
        total = 0
        for powers, weight in terms:
            if all(a <= b for a, b in zip(powers, target)):
                previous = tuple(b - a for a, b in zip(powers, target))
                total += weight * coefficient(previous)
        return total

    return [coefficient(m) * prod(factorial(a) for a in m) for m in multiplicities]


def direct_six_photon_moment(states):
    """Independent permutation sum over the cycle traces of tensor factors."""
    @cache
    def cycle_trace(cycle):
        matrix = sp.eye(4)
        for i in cycle:
            matrix = matrix * states[i]
        return sp.expand(matrix.trace())

    total = 0
    for order in permutations(range(len(states))):
        unseen = set(range(len(states)))
        term = 1
        while unseen:
            i = min(unseen)
            cycle = []
            while i in unseen:
                unseen.remove(i)
                cycle.append(i)
                i = order[i]
            term *= cycle_trace(tuple(cycle))
        total += term
    total = sp.expand(total)
    if not total.is_Integer:
        raise ArithmeticError("The permutation sum is not an integer.")
    return int(total)


def equal(actual, expected):
    if actual != expected:
        raise ArithmeticError(f"Expected {expected}, obtained {actual}.")


def polarized_moment(states, counts):
    """Inclusion-exclusion on labelled photons, with equal summands grouped.

    For each subset sum A, integrate (z* A z)^n/n! in its eigenbasis.
    The resulting complete homogeneous polynomial follows from the four
    characteristic coefficients. No multivariate determinant is formed.
    """
    n = sum(counts)
    total = 0
    for k in product(*(range(m + 1) for m in counts)):
        matrix = sum((a * state for a, state in zip(k, states)), sp.zeros(4))
        recurrence = [-int(c) for c in matrix.charpoly().all_coeffs()[1:]]
        homogeneous = [1]
        for j in range(1, n + 1):
            homogeneous.append(sum(recurrence[i - 1] * homogeneous[j - i]
                                   for i in range(1, min(j, 4) + 1)))
        ways = prod(comb(m, a) for m, a in zip(counts, k))
        total += (-1) ** (n - sum(k)) * ways * homogeneous[n]
    return total


WITNESS_COUNTS = (2, 2, 2, 2, 3, 3)
WITNESS_COEFFICIENTS = (
    156485, 3619980, 1161160, 8636544, 3526831, 7277904, 2156822,
    2647440, 338889, 321972, 33882, 0, 1611,
)


def check_polynomial():
    # The probability difference has degree at most 14 by multilinearity.
    # At integer interpolation points the state matrices are scaled by 4.
    for t in range(15):
        v = Fraction(t)
        steered = moments(scaled_states(v, False), [WITNESS_COUNTS])[0]
        aligned = moments(scaled_states(v, True), [WITNESS_COUNTS])[0]
        predicted = 37748736 * t**2 * sum(a * t**j for j, a in enumerate(WITNESS_COEFFICIENTS))
        equal(steered - aligned, predicted)
    print("All 15 interpolation identities for the all-visibilities witness agree.")
    # Independently test the same degree-14 polynomial entirely inside the
    # physical interval, with inclusion-exclusion instead of coefficient extraction.
    for k in range(15):
        v = Fraction(k, 14)
        steered = polarized_moment(scaled_states(v, False), WITNESS_COUNTS)
        aligned = polarized_moment(scaled_states(v, True), WITNESS_COUNTS)
        polynomial = sum(a * v**j for j, a in enumerate(WITNESS_COEFFICIENTS))
        expected = 37748736 * v.denominator**14 * v**2 * polynomial
        equal(steered - aligned, expected)
    print("Inclusion-exclusion independently reproduces the full degree-14 "
          "polynomial at v=0/14, 1/14, ..., 14/14.")


def check_reversed(positive_states, positive_moment):
    """Compare separately reversing every nominal axis at polarization 1/2."""
    negative_states = scaled_states(Fraction(-1, 2), aligned=False)
    negative_moment = moments(negative_states, [WITNESS_COUNTS])[0]
    equal(negative_moment, polarized_moment(negative_states, WITNESS_COUNTS))
    n = sum(WITNESS_COUNTS)
    physical_scale = Fraction(1, 4 * n) ** n
    p = positive_moment * physical_scale
    q = negative_moment * physical_scale
    equal(p, Fraction(656070096069, 1422336873671426048))
    equal(q, Fraction(193308271173, 1422336873671426048))
    equal(p / q, Fraction(24298892447, 7159565599))

    def pair_overlaps(states):
        tags = []
        for state, count in zip(states, WITNESS_COUNTS):
            # At denominator d=2 the spatial partial trace is 8 times rho.
            tag = (state[:2, :2] + state[2:, 2:]) / 8
            equal(tag.trace(), 1)
            equal((tag * tag).trace(), sp.Rational(5, 8))
            tags.extend([tag] * count)
        return [(a * b).trace() for a, b in combinations(tags, 2)]

    overlaps = pair_overlaps(positive_states)
    equal(overlaps, pair_overlaps(negative_states))
    equal(len(overlaps), 91)
    for value, expected in ((sp.Rational(3, 8), 17), (sp.Rational(1, 2), 64),
                            (sp.Rational(5, 8), 10)):
        equal(overlaps.count(value), expected)
    print(f"14 photons, individually reversed axes: all 91 overlaps agree, "
          f"P_plus={p}, P_minus={q}, ratio={p/q} ({float(p/q):.9f})")


def main():
    samples = [(1,) * 6, (2,) * 6, WITNESS_COUNTS]
    visibilities = (Fraction(0), Fraction(1, 6), Fraction(1, 2), Fraction(1))
    for v in visibilities:
        steer_states = scaled_states(v, aligned=False)
        aligned_states = scaled_states(v, aligned=True)
        steered = moments(steer_states, samples)
        aligned = moments(aligned_states, samples)
        equal(steered[0], direct_six_photon_moment(steer_states))
        equal(aligned[0], direct_six_photon_moment(aligned_states))
        ratios = [Fraction(a, b) for a, b in zip(steered, aligned)]
        if not v:
            equal(ratios, [Fraction(1)] * len(samples))
        if v == 1:
            equal(ratios[:2], [Fraction(14, 15), Fraction(62731, 28800)])
        if v == Fraction(1, 2):
            equal(ratios[1], Fraction(80716641, 57392704))
            equal(ratios[2], Fraction(24298892447, 13811592285))
            for states, raw in ((steer_states, steered), (aligned_states, aligned)):
                for i in (1, 2):
                    equal(raw[i], polarized_moment(states, samples[i]))
            check_reversed(steer_states, steered[2])
        for m, numerator, denominator, ratio in zip(samples, steered, aligned, ratios):
            n = sum(m)
            # Opposite spatial directions are paired. The physical frame is
            # tight, with common squared column norm 2/n.
            scale = Fraction(1, 2 * n * v.denominator) ** n
            p, q = numerator * scale, denominator * scale
            if not (0 < p <= 1 and 0 < q <= 1 and p / q == ratio):
                raise ArithmeticError("Invalid optical probabilities.")
            print(f"n={n:2}, axis pairs={m[::2]}, v={str(v):>3}, "
                  f"ratio={ratio} ({float(ratio):.8f}), "
                  f"P={float(p):.8g}, P_aligned={float(q):.8g}")
    check_polynomial()


if __name__ == "__main__":
    main()
