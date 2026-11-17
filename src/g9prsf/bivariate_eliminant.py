"""Exact bivariate elimination for independent-parameter curve equations.

Bivariate polynomials are supplied as coefficients in ascending powers of s;
each coefficient is itself a univariate polynomial in t, also ascending.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import permutations
from typing import Sequence

from .real_roots import RealRootInterval, isolate_real_roots

ExactScalar = int | Fraction
Polynomial = tuple[Fraction, ...]
BivariatePolynomial = tuple[Polynomial, ...]


@dataclass(frozen=True)
class IndependentParameterEliminant:
    """Projection eliminant and its certified real t-roots.

    A projection root is necessary for a finite common (t,s) root when the
    resultant is nonzero, but it is not sufficient to certify a real s.
    """

    first_equation: BivariatePolynomial
    second_equation: BivariatePolynomial
    resultant: Polynomial
    projection_roots: tuple[RealRootInterval, ...]
    status: str


def _poly(values: Sequence[ExactScalar]) -> Polynomial:
    if not values:
        raise ValueError("a polynomial coefficient sequence cannot be empty")
    result = []
    for value in values:
        if isinstance(value, bool) or not isinstance(value, (int, Fraction)):
            raise TypeError("coefficients must be integers or Fraction values")
        result.append(Fraction(value))
    while result and result[-1] == 0:
        result.pop()
    return tuple(result)


def _trim(poly: Sequence[Fraction]) -> Polynomial:
    result = list(poly)
    while result and result[-1] == 0:
        result.pop()
    return tuple(result)


def _add(left: Polynomial, right: Polynomial) -> Polynomial:
    size = max(len(left), len(right))
    return _trim(tuple(
        (left[i] if i < len(left) else Fraction(0))
        + (right[i] if i < len(right) else Fraction(0))
        for i in range(size)
    ))


def _neg(poly: Polynomial) -> Polynomial:
    return tuple(-value for value in poly)


def _mul(left: Polynomial, right: Polynomial) -> Polynomial:
    if not left or not right:
        return ()
    result = [Fraction(0)] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i + j] += a * b
    return _trim(result)


def _bivariate(coefficients: Sequence[Sequence[ExactScalar]]) -> BivariatePolynomial:
    if not coefficients:
        raise ValueError("a bivariate coefficient sequence cannot be empty")
    values = [_poly(coefficient) for coefficient in coefficients]
    while values and not values[-1]:
        values.pop()
    return tuple(values)


def _determinant_polynomial(matrix: list[list[Polynomial]]) -> Polynomial:
    """Determinant over Q[t], via exact permutation expansion."""
    size = len(matrix)
    if size == 0:
        return (Fraction(1),)
    total: Polynomial = ()
    for ordering in permutations(range(size)):
        inversions = sum(
            ordering[i] > ordering[j]
            for i in range(size) for j in range(i + 1, size)
        )
        term: Polynomial = (Fraction(-1 if inversions % 2 else 1),)
        for row, column in enumerate(ordering):
            term = _mul(term, matrix[row][column])
            if not term:
                break
        total = _add(total, term)
    return total


def _resultant_in_s(first: BivariatePolynomial, second: BivariatePolynomial) -> Polynomial:
    if not first and not second:
        return ()
    if not first:
        return () if len(second) > 1 else (Fraction(1),)
    if not second:
        return () if len(first) > 1 else (Fraction(1),)
    m, n = len(first) - 1, len(second) - 1
    if m == 0 and n == 0:
        raise ValueError("degree-zero equations require a polynomial gcd, not a Sylvester resultant")
    size = m + n
    matrix: list[list[Polynomial]] = []
    descending_first = list(reversed(first))
    descending_second = list(reversed(second))
    for shift in range(n):
        row = [()] * size
        row[shift:shift + m + 1] = descending_first
        matrix.append(row)
    for shift in range(m):
        row = [()] * size
        row[shift:shift + n + 1] = descending_second
        matrix.append(row)
    return _determinant_polynomial(matrix)


def independent_parameter_eliminant(
    first_equation: Sequence[Sequence[ExactScalar]],
    second_equation: Sequence[Sequence[ExactScalar]],
    t_interval: tuple[ExactScalar, ExactScalar] = (0, 1),
) -> IndependentParameterEliminant:
    """Eliminate s from two bivariate equations and isolate real t projections.

    Input coefficient arrays are low-to-high in s; each nested sequence is
    low-to-high in t. For example, ( (0, 1), (-1,) ) represents t-s.

    The returned Sturm intervals certify distinct real roots of the resultant
    in the requested t interval. They are only projection candidates: a real
    t-root can correspond solely to complex s-roots, or to a degree-drop
    artifact. Every pair must eventually be checked against both original
    equations. If the resultant vanishes identically, the routine reports
    degenerate_resultant rather than asserting a common component.
    """
    first = _bivariate(first_equation)
    second = _bivariate(second_equation)
    lower, upper = t_interval
    if isinstance(lower, bool) or not isinstance(lower, (int, Fraction)):
        raise TypeError("t interval bounds must be integers or Fraction values")
    if isinstance(upper, bool) or not isinstance(upper, (int, Fraction)):
        raise TypeError("t interval bounds must be integers or Fraction values")
    if Fraction(lower) >= Fraction(upper):
        raise ValueError("t interval must have positive length")

    if len(first) <= 1 and len(second) <= 1:
        raise ValueError("both equations are independent of s; use a univariate gcd")
    resultant = _resultant_in_s(first, second)
    if not resultant:
        return IndependentParameterEliminant(
            first, second, (), (), "degenerate_resultant"
        )
    roots = isolate_real_roots(resultant, lower, upper)
    status = "real_projection_roots" if roots else "no_real_projection_root_in_interval"
    return IndependentParameterEliminant(first, second, resultant, roots, status)
