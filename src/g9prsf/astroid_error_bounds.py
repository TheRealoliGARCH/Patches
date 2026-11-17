"""Certified global coordinate-error bounds for the C2 astroid spline.

The reference arc and each G9-HB16 segment are rational/polynomial with exact
Fraction coefficients. On every dyadic subinterval, Bernstein convex-hull
bounds enclose the error numerator and a positive lower bound encloses the
reference denominator. Their quotient is therefore a rigorous upper bound
for the absolute coordinate error on the whole subinterval.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import comb
from typing import Sequence

from .astroid_g9hb16_c2 import AstroidC2SegmentPatch

Q = Fraction
Polynomial = tuple[Q, ...]


def _trim(coefficients: Sequence[Q]) -> Polynomial:
    values = list(map(Q, coefficients))
    while len(values) > 1 and values[-1] == 0:
        values.pop()
    return tuple(values) or (Q(0),)


def _multiply(left: Sequence[Q], right: Sequence[Q]) -> Polynomial:
    result = [Q(0)] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i + j] += a * b
    return _trim(result)


def _subtract(left: Sequence[Q], right: Sequence[Q]) -> Polynomial:
    size = max(len(left), len(right))
    return _trim(
        (left[i] if i < len(left) else Q(0))
        - (right[i] if i < len(right) else Q(0))
        for i in range(size)
    )


def _evaluate(coefficients: Sequence[Q], value: Q) -> Q:
    result = Q(0)
    for coefficient in reversed(coefficients):
        result = result * value + coefficient
    return result


def _compose_affine(
    coefficients: Sequence[Q], offset: Q, width: Q
) -> Polynomial:
    """Return coefficients of f(offset + width*t), in ascending powers."""
    result = [Q(0)] * len(coefficients)
    for power, coefficient in enumerate(coefficients):
        for index in range(power + 1):
            result[index] += (
                coefficient
                * comb(power, index)
                * offset ** (power - index)
                * width**index
            )
    return _trim(result)


def _bernstein_coefficients(coefficients: Sequence[Q]) -> tuple[Q, ...]:
    """Convert monomial coefficients on [0,1] to same-degree Bernstein form."""
    polynomial = _trim(coefficients)
    degree = len(polynomial) - 1
    return tuple(
        sum(
            polynomial[k] * Q(comb(i, k), comb(degree, k))
            for k in range(i + 1)
        )
        for i in range(degree + 1)
    )


def _coordinate_error_polynomials(
    patch: AstroidC2SegmentPatch, coordinate: int
) -> tuple[Polynomial, Polynomial]:
    """Return (error numerator, positive reference denominator) in local u."""
    coefficients = (patch.x_coefficients, patch.y_coefficients)[coordinate]
    # The constructed G9-HB16 patches are constant in the transverse variable.
    if any(coefficients[4 * i + j] for i in range(4) for j in range(1, 4)):
        raise ValueError("certification requires a transversely constant patch")
    approximate = tuple(coefficients[4 * i] for i in range(4))
    arc = patch.arc
    start = patch.parameter_start
    width = Q(1, 4)
    denominator = _compose_affine(arc.denominator, start, width)
    numerator_source = (arc.x_numerator, arc.y_numerator)[coordinate]
    reference_numerator = tuple(arc.scale * value for value in numerator_source)
    reference_numerator = _compose_affine(reference_numerator, start, width)
    error_numerator = _subtract(
        _multiply(approximate, denominator), reference_numerator
    )
    return error_numerator, denominator


def _bound_one_coordinate(
    numerator: Polynomial, denominator: Polynomial, depth: int
) -> tuple[Q, Q]:
    """Return exact sampled lower and Bernstein-certified upper bounds."""
    leaves = 1 << depth
    lower = Q(0)
    upper = Q(0)
    for index in range(leaves):
        left = Q(index, leaves)
        right = Q(index + 1, leaves)
        width = right - left
        local_num = _compose_affine(numerator, left, width)
        local_den = _compose_affine(denominator, left, width)
        numerator_bernstein = _bernstein_coefficients(local_num)
        denominator_bernstein = _bernstein_coefficients(local_den)
        denominator_lower = min(denominator_bernstein)
        if denominator_lower <= 0:
            raise ArithmeticError(
                "Bernstein subdivision did not certify a positive denominator"
            )
        numerator_upper = max(map(abs, numerator_bernstein))
        upper = max(upper, numerator_upper / denominator_lower)
        midpoint = (left + right) / 2
        for parameter in (left, midpoint, right):
            denominator_value = _evaluate(denominator, parameter)
            if denominator_value <= 0:
                raise ArithmeticError("reference denominator is not positive")
            lower = max(
                lower,
                abs(_evaluate(numerator, parameter) / denominator_value),
            )
    return lower, upper


@dataclass(frozen=True)
class AstroidSegmentErrorCertificate:
    """Certified coordinate-error enclosure for one spline segment."""

    arc_id: str
    segment_index: int
    subdivision_depth: int
    x_lower_bound: Q
    x_upper_bound: Q
    y_lower_bound: Q
    y_upper_bound: Q

    @property
    def lower_bound(self) -> Q:
        return max(self.x_lower_bound, self.y_lower_bound)

    @property
    def upper_bound(self) -> Q:
        return max(self.x_upper_bound, self.y_upper_bound)


@dataclass(frozen=True)
class AstroidGlobalErrorCertificate:
    """Global sup-norm enclosure across all sixteen C2 spline segments."""

    subdivision_depth: int
    segments: tuple[AstroidSegmentErrorCertificate, ...]
    x_lower_bound: Q
    x_upper_bound: Q
    y_lower_bound: Q
    y_upper_bound: Q

    @property
    def lower_bound(self) -> Q:
        return max(self.x_lower_bound, self.y_lower_bound)

    @property
    def upper_bound(self) -> Q:
        return max(self.x_upper_bound, self.y_upper_bound)


def certify_astroid_c2_error(
    patches: Sequence[AstroidC2SegmentPatch], subdivision_depth: int = 8
) -> AstroidGlobalErrorCertificate:
    """Certify a global coordinate sup-error enclosure for the C2 astroid spline.

    Each local segment parameter interval is subdivided into 2**depth equal
    rational pieces. The lower bounds are exact evaluations at all subdivision
    endpoints and midpoints. The upper bounds follow from the Bernstein
    convex-hull property for the error numerator and the positive Bernstein
    lower bound for the reference denominator.

    The resulting interval [lower_bound, upper_bound] encloses the true global
    maximum of max(|x_error|, |y_error|). Increasing depth tightens the
    enclosure. All returned quantities are exact Fractions.
    """
    if len(patches) != 16:
        raise ValueError("exactly 16 ordered astroid spline segments are required")
    if isinstance(subdivision_depth, bool) or not isinstance(subdivision_depth, int):
        raise TypeError("subdivision_depth must be an integer")
    if not 0 <= subdivision_depth <= 20:
        raise ValueError("subdivision_depth must lie between 0 and 20")
    certificates = []
    for arc_index in range(4):
        group = patches[4 * arc_index : 4 * (arc_index + 1)]
        if any(
            patch.arc.arc_id != group[0].arc.arc_id
            or patch.segment_index != index
            for index, patch in enumerate(group)
        ):
            raise ValueError("patches must be ordered by arc and segment index")
        for patch in group:
            x_num, x_den = _coordinate_error_polynomials(patch, 0)
            y_num, y_den = _coordinate_error_polynomials(patch, 1)
            x_lower, x_upper = _bound_one_coordinate(
                x_num, x_den, subdivision_depth
            )
            y_lower, y_upper = _bound_one_coordinate(
                y_num, y_den, subdivision_depth
            )
            certificates.append(
                AstroidSegmentErrorCertificate(
                    patch.arc.arc_id,
                    patch.segment_index,
                    subdivision_depth,
                    x_lower,
                    x_upper,
                    y_lower,
                    y_upper,
                )
            )
    segments = tuple(certificates)
    return AstroidGlobalErrorCertificate(
        subdivision_depth=subdivision_depth,
        segments=segments,
        x_lower_bound=max(item.x_lower_bound for item in segments),
        x_upper_bound=max(item.x_upper_bound for item in segments),
        y_lower_bound=max(item.y_lower_bound for item in segments),
        y_upper_bound=max(item.y_upper_bound for item in segments),
    )
