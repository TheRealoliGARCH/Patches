"""Exact real-root counting and rational isolation for univariate polynomials."""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction
from typing import Sequence

ExactScalar = int | Fraction
Polynomial = tuple[Fraction, ...]

@dataclass(frozen=True)
class RealRootInterval:
    """A certified interval containing exactly one distinct real root."""
    lower: Fraction
    upper: Fraction
    exact: bool = False

def _coerce(coefficients: Sequence[ExactScalar]) -> Polynomial:
    if not coefficients:
        raise ValueError("a polynomial coefficient sequence cannot be empty")
    values = []
    for value in coefficients:
        if isinstance(value, bool) or not isinstance(value, (int, Fraction)):
            raise TypeError("coefficients must be integers or Fraction values")
        values.append(Fraction(value))
    while values and values[-1] == 0:
        values.pop()
    return tuple(values)

def _evaluate(poly: Polynomial, point: Fraction) -> Fraction:
    value = Fraction(0)
    for coefficient in reversed(poly):
        value = value * point + coefficient
    return value

def _derivative(poly: Polynomial) -> Polynomial:
    return tuple(Fraction(i) * poly[i] for i in range(1, len(poly)))

def _divmod_poly(dividend: Polynomial, divisor: Polynomial):
    if not divisor:
        raise ZeroDivisionError("polynomial division by zero")
    remainder = list(dividend)
    quotient = [Fraction(0)] * max(0, len(dividend) - len(divisor) + 1)
    while remainder and len(remainder) >= len(divisor):
        shift = len(remainder) - len(divisor)
        factor = remainder[-1] / divisor[-1]
        quotient[shift] = factor
        for index, coefficient in enumerate(divisor):
            remainder[shift + index] -= factor * coefficient
        while remainder and remainder[-1] == 0:
            remainder.pop()
    return tuple(quotient), tuple(remainder)

def _monic(poly: Polynomial) -> Polynomial:
    return tuple(value / poly[-1] for value in poly) if poly else poly

def _gcd(first: Polynomial, second: Polynomial) -> Polynomial:
    left, right = first, second
    while right:
        _, remainder = _divmod_poly(left, right)
        left, right = right, remainder
    return _monic(left)

def _squarefree_part(poly: Polynomial) -> Polynomial:
    if len(poly) <= 1:
        return poly
    quotient, remainder = _divmod_poly(poly, _gcd(poly, _derivative(poly)))
    if remainder:
        raise ArithmeticError("exact square-free division had a remainder")
    return _monic(quotient)

def _sturm_sequence(poly: Polynomial) -> tuple[Polynomial, ...]:
    sequence = [poly, _derivative(poly)]
    while sequence[-1]:
        _, remainder = _divmod_poly(sequence[-2], sequence[-1])
        if not remainder:
            break
        sequence.append(tuple(-value for value in remainder))
    return tuple(sequence)

def _variations(sequence: tuple[Polynomial, ...], point: Fraction) -> int:
    signs = []
    for poly in sequence:
        value = _evaluate(poly, point)
        if value:
            signs.append(1 if value > 0 else -1)
    return sum(a != b for a, b in zip(signs, signs[1:]))

def _root_count(sequence, lower: Fraction, upper: Fraction) -> int:
    return _variations(sequence, lower) - _variations(sequence, upper)

def _nonroot_split(poly: Polynomial, lower: Fraction, upper: Fraction) -> Fraction:
    denominator = 2
    while True:
        for numerator in range(1, denominator):
            point = lower + (upper - lower) * Fraction(numerator, denominator)
            if _evaluate(poly, point) != 0:
                return point
        denominator += 1

def isolate_real_roots(
    coefficients: Sequence[ExactScalar],
    lower: ExactScalar = 0,
    upper: ExactScalar = 1,
) -> tuple[RealRootInterval, ...]:
    """Certify all distinct real roots in a closed rational interval.

    Uses square-free reduction and a Sturm sequence. Endpoint roots are exact
    singleton intervals; every other interval has non-root rational endpoints
    and contains exactly one distinct real root.
    """
    poly = _coerce(coefficients)
    if not poly:
        raise ValueError("the zero polynomial has no finite isolated-root list")
    if isinstance(lower, bool) or not isinstance(lower, (int, Fraction)):
        raise TypeError("interval bounds must be integers or Fraction values")
    if isinstance(upper, bool) or not isinstance(upper, (int, Fraction)):
        raise TypeError("interval bounds must be integers or Fraction values")
    left, right = Fraction(lower), Fraction(upper)
    if left >= right:
        raise ValueError("the lower interval bound must be less than the upper bound")
    if len(poly) <= 1:
        return ()
    squarefree = _squarefree_part(poly)
    roots = []
    if _evaluate(squarefree, left) == 0:
        roots.append(RealRootInterval(left, left, True))
        squarefree, remainder = _divmod_poly(squarefree, (-left, Fraction(1)))
        if remainder:
            raise ArithmeticError("failed to remove lower endpoint root")
    if squarefree and _evaluate(squarefree, right) == 0:
        roots.append(RealRootInterval(right, right, True))
        squarefree, remainder = _divmod_poly(squarefree, (-right, Fraction(1)))
        if remainder:
            raise ArithmeticError("failed to remove upper endpoint root")
    if len(squarefree) <= 1:
        return tuple(sorted(roots, key=lambda item: item.lower))
    sturm = _sturm_sequence(squarefree)
    isolated = []
    def subdivide(a: Fraction, b: Fraction, count: int) -> None:
        if count == 0:
            return
        if count == 1:
            isolated.append(RealRootInterval(a, b, False))
            return
        split = _nonroot_split(squarefree, a, b)
        left_count = _root_count(sturm, a, split)
        right_count = _root_count(sturm, split, b)
        if left_count + right_count != count:
            raise ArithmeticError("Sturm counts failed to partition interval")
        subdivide(a, split, left_count)
        subdivide(split, b, right_count)
    subdivide(left, right, _root_count(sturm, left, right))
    roots.extend(isolated)
    return tuple(sorted(roots, key=lambda item: item.lower))


def polynomial_gcd(
    first: Sequence[ExactScalar], second: Sequence[ExactScalar]
) -> Polynomial:
    """Return the monic exact gcd; the zero polynomial is represented by ()."""
    return _gcd(_coerce(first), _coerce(second))
