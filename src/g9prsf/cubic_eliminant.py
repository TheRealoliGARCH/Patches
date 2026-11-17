"""Exact same-parameter eliminants for two-dimensional cubic splines.

Coefficients are supplied in ascending power order. The paper's
(a, b, c, d) for a*t**3 + b*t**2 + c*t + d is supplied as (d, c, b, a).
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Sequence

from .real_roots import RealRootInterval, isolate_real_roots, polynomial_gcd

ExactScalar = int | Fraction
Polynomial = tuple[Fraction, ...]


@dataclass(frozen=True)
class SameParameterEliminant:
    """Exact resultant, coordinate differences, and algebraic-root status."""

    x_difference: Polynomial
    y_difference: Polynomial
    resultant: Fraction
    status: str


def _coerce_polynomial(coefficients: Sequence[ExactScalar]) -> Polynomial:
    if not coefficients:
        raise ValueError("a polynomial coefficient sequence cannot be empty")
    values: list[Fraction] = []
    for coefficient in coefficients:
        if isinstance(coefficient, bool) or not isinstance(coefficient, (int, Fraction)):
            raise TypeError("coefficients must be integers or Fraction values")
        values.append(Fraction(coefficient))
    while values and values[-1] == 0:
        values.pop()
    return tuple(values)


def _subtract_polynomials(
    left: Sequence[ExactScalar], right: Sequence[ExactScalar]
) -> Polynomial:
    first = _coerce_polynomial(left)
    second = _coerce_polynomial(right)
    size = max(len(first), len(second))
    difference = [
        (first[index] if index < len(first) else Fraction(0))
        - (second[index] if index < len(second) else Fraction(0))
        for index in range(size)
    ]
    while difference and difference[-1] == 0:
        difference.pop()
    return tuple(difference)


def _determinant(matrix: list[list[Fraction]]) -> Fraction:
    """Compute a determinant by exact Gaussian elimination."""
    size = len(matrix)
    if size == 0:
        return Fraction(1)
    work = [row[:] for row in matrix]
    determinant = Fraction(1)
    for column in range(size):
        pivot_row = next(
            (row for row in range(column, size) if work[row][column] != 0),
            None,
        )
        if pivot_row is None:
            return Fraction(0)
        if pivot_row != column:
            work[column], work[pivot_row] = work[pivot_row], work[column]
            determinant = -determinant
        pivot = work[column][column]
        determinant *= pivot
        for row in range(column + 1, size):
            if work[row][column] == 0:
                continue
            factor = work[row][column] / pivot
            for entry in range(column + 1, size):
                work[row][entry] -= factor * work[column][entry]
            work[row][column] = Fraction(0)
    return determinant


def polynomial_resultant(
    first: Sequence[ExactScalar], second: Sequence[ExactScalar]
) -> Fraction:
    """Return the exact univariate resultant; coefficients are low-to-high.

    Leading zero coefficients are trimmed, so lower-degree inputs use their
    actual degrees. Identically zero polynomials are handled explicitly:
    zero versus a nonconstant polynomial has resultant zero; zero versus a
    nonzero constant has no common root and returns one; two zero polynomials
    share every parameter and return zero.
    """
    p = _coerce_polynomial(first)
    q = _coerce_polynomial(second)
    if not p and not q:
        return Fraction(0)
    if not p:
        return Fraction(0) if len(q) > 1 else Fraction(1)
    if not q:
        return Fraction(0) if len(p) > 1 else Fraction(1)

    degree_p = len(p) - 1
    degree_q = len(q) - 1
    if degree_p == 0 and degree_q == 0:
        return Fraction(1)

    descending_p = list(reversed(p))
    descending_q = list(reversed(q))
    size = degree_p + degree_q
    sylvester: list[list[Fraction]] = []
    for shift in range(degree_q):
        row = [Fraction(0)] * size
        row[shift : shift + degree_p + 1] = descending_p
        sylvester.append(row)
    for shift in range(degree_p):
        row = [Fraction(0)] * size
        row[shift : shift + degree_q + 1] = descending_q
        sylvester.append(row)
    return _determinant(sylvester)


def same_parameter_cubic_eliminant(
    first_x: Sequence[ExactScalar],
    first_y: Sequence[ExactScalar],
    second_x: Sequence[ExactScalar],
    second_y: Sequence[ExactScalar],
) -> SameParameterEliminant:
    """Eliminate t from first_x(t)=second_x(t) and first_y(t)=second_y(t).

    Each coordinate is supplied in ascending coefficient order and may have
    degree below three. This is the same-parameter problem, not the general
    two-parameter intersection problem for curves C1(t) and C2(s).
    """
    x_difference = _subtract_polynomials(first_x, second_x)
    y_difference = _subtract_polynomials(first_y, second_y)
    resultant = polynomial_resultant(
        x_difference or (0,), y_difference or (0,)
    )
    if not x_difference and not y_difference:
        status = "all_parameters"
    elif resultant == 0:
        status = "common_root"
    else:
        status = "no_common_root"
    return SameParameterEliminant(
        x_difference=x_difference,
        y_difference=y_difference,
        resultant=resultant,
        status=status,
    )


@dataclass(frozen=True)
class SameParameterRealRootAnalysis:
    """Exact common-factor and real in-domain root analysis for spline pairs."""

    x_difference: Polynomial
    y_difference: Polynomial
    common_factor: Polynomial
    roots: tuple[RealRootInterval, ...]
    status: str


def same_parameter_real_roots(
    first_x: Sequence[ExactScalar],
    first_y: Sequence[ExactScalar],
    second_x: Sequence[ExactScalar],
    second_y: Sequence[ExactScalar],
    lower: ExactScalar = 0,
    upper: ExactScalar = 1,
) -> SameParameterRealRootAnalysis:
    """Certify shared real parameters by isolating roots of the coordinate gcd.

    The common factor is the exact polynomial gcd of x1-x2 and y1-y2.
    Roots are isolated only after both coordinate equalities have been
    enforced algebraically. If both differences vanish identically, every
    parameter is shared and the status is all_parameters.
    """
    x_difference = _subtract_polynomials(first_x, second_x)
    y_difference = _subtract_polynomials(first_y, second_y)
    if not x_difference and not y_difference:
        isolate_real_roots((1,), lower, upper)
        return SameParameterRealRootAnalysis((), (), (), (), "all_parameters")
    common_factor = polynomial_gcd(
        x_difference or (0,), y_difference or (0,)
    )
    roots = isolate_real_roots(common_factor or (0,), lower, upper)
    status = "real_common_roots" if roots else "no_real_common_root_in_interval"
    return SameParameterRealRootAnalysis(
        x_difference, y_difference, common_factor, roots, status
    )
