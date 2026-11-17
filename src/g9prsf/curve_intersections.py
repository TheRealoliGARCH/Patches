"""Exact verification of supplied rational parameter pairs for planar curves.

This module verifies candidates; it does not discover all intersections or
isolate algebraic (irrational) parameter pairs.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Sequence

ExactScalar = int | Fraction
Polynomial = tuple[Fraction, ...]


@dataclass(frozen=True)
class RationalCurveIntersection:
    """A verified rational-parameter intersection and tangent diagnostic."""

    first_parameter: Fraction
    second_parameter: Fraction
    x: Fraction
    y: Fraction
    tangent_cross_product: Fraction
    contact: str


def _polynomial(coefficients: Sequence[ExactScalar]) -> Polynomial:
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


def _parameter(value: ExactScalar, name: str) -> Fraction:
    if isinstance(value, bool) or not isinstance(value, (int, Fraction)):
        raise TypeError(f"{name} must be an integer or Fraction")
    return Fraction(value)


def _evaluate(poly: Polynomial, parameter: Fraction) -> Fraction:
    value = Fraction(0)
    for coefficient in reversed(poly):
        value = value * parameter + coefficient
    return value


def _derivative(poly: Polynomial) -> Polynomial:
    return tuple(Fraction(index) * poly[index] for index in range(1, len(poly)))


def _curve(
    x_coefficients: Sequence[ExactScalar],
    y_coefficients: Sequence[ExactScalar],
) -> tuple[Polynomial, Polynomial]:
    x_poly = _polynomial(x_coefficients)
    y_poly = _polynomial(y_coefficients)
    if len(x_poly) > 4 or len(y_poly) > 4:
        raise ValueError("each coordinate polynomial must have degree at most three")
    return x_poly, y_poly


def verify_rational_parameter_pairs(
    first_x: Sequence[ExactScalar],
    first_y: Sequence[ExactScalar],
    second_x: Sequence[ExactScalar],
    second_y: Sequence[ExactScalar],
    candidate_pairs: Sequence[tuple[ExactScalar, ExactScalar]],
    first_interval: tuple[ExactScalar, ExactScalar] = (0, 1),
    second_interval: tuple[ExactScalar, ExactScalar] = (0, 1),
) -> tuple[RationalCurveIntersection, ...]:
    """Exactly verify a finite caller-supplied set of rational (t, s) pairs.

    A pair is retained iff both coordinate equations C1(t)=C2(s) hold
    exactly. The tangent cross product classifies a regular transverse
    intersection when nonzero. A zero value is reported conservatively as
    non_transverse_or_singular; it does not distinguish tangency, a cusp, or
    coincident curve portions.

    Candidate generation is deliberately outside this function. In
    particular, this finite-candidate verifier is not an exhaustive
    intersection solver and makes no claim about irrational parameter pairs.
    """
    curves = (
        _curve(first_x, first_y),
        _curve(second_x, second_y),
    )
    (x1, y1), (x2, y2) = curves
    t_lower, t_upper = (_parameter(v, "first interval bound") for v in first_interval)
    s_lower, s_upper = (_parameter(v, "second interval bound") for v in second_interval)
    if t_lower >= t_upper or s_lower >= s_upper:
        raise ValueError("each parameter interval must have positive length")

    dx1, dy1 = _derivative(x1), _derivative(y1)
    dx2, dy2 = _derivative(x2), _derivative(y2)
    verified: dict[tuple[Fraction, Fraction], RationalCurveIntersection] = {}
    for raw_t, raw_s in candidate_pairs:
        t = _parameter(raw_t, "first parameter")
        s = _parameter(raw_s, "second parameter")
        if not (t_lower <= t <= t_upper and s_lower <= s <= s_upper):
            continue
        point_x = _evaluate(x1, t)
        point_y = _evaluate(y1, t)
        if point_x != _evaluate(x2, s) or point_y != _evaluate(y2, s):
            continue
        cross = (
            _evaluate(dx1, t) * _evaluate(dy2, s)
            - _evaluate(dy1, t) * _evaluate(dx2, s)
        )
        verified[(t, s)] = RationalCurveIntersection(
            first_parameter=t,
            second_parameter=s,
            x=point_x,
            y=point_y,
            tangent_cross_product=cross,
            contact="transverse" if cross else "non_transverse_or_singular",
        )
    return tuple(verified[key] for key in sorted(verified))
