"""Exact piecewise-rational parameterization of the astroid.

The four compact arcs meet at the four intrinsic cusps. Every coordinate is
represented as an exact rational function of s in [0, 1].
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Sequence

from .astroid import astroid_cusp_points, astroid_implicit_derivative

Q = Fraction
Polynomial = tuple[int, ...]


def _exact(value: int | Fraction, label: str) -> Q:
    if isinstance(value, bool) or isinstance(value, float):
        raise TypeError(f"{label} must be an int or Fraction")
    try:
        return Q(value)
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        raise TypeError(f"{label} must be an int or Fraction") from exc


def _multiply(left: Sequence[int], right: Sequence[int]) -> Polynomial:
    result = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i + j] += a * b
    return tuple(result)


def _cube(values: Sequence[int]) -> Polynomial:
    square = _multiply(values, values)
    return _multiply(square, values)


def _evaluate_polynomial(coefficients: Sequence[int], value: Q) -> Q:
    result = Q(0)
    for coefficient in reversed(coefficients):
        result = result * value + coefficient
    return result


@dataclass(frozen=True)
class AstroidArc:
    """One exact rational arc with compact parameter s in [0, 1].

    x(s) = scale * x_numerator(s) / denominator(s)
    y(s) = scale * y_numerator(s) / denominator(s)

    Coefficients are in ascending powers of s. The denominator is strictly
    positive on [0, 1] for all four arcs.
    """

    arc_id: str
    start_cusp: str
    end_cusp: str
    scale: Q
    x_numerator: Polynomial
    y_numerator: Polynomial
    denominator: Polynomial

    def evaluate(self, parameter: int | Fraction) -> tuple[Q, Q]:
        """Evaluate the exact point at a parameter in the closed unit interval."""
        s = _exact(parameter, "parameter")
        if not 0 <= s <= 1:
            raise ValueError("parameter must lie in [0, 1]")
        denominator = _evaluate_polynomial(self.denominator, s)
        if denominator <= 0:
            raise ArithmeticError("arc denominator must be positive on [0, 1]")
        x = self.scale * _evaluate_polynomial(self.x_numerator, s) / denominator
        y = self.scale * _evaluate_polynomial(self.y_numerator, s) / denominator
        return x, y

    def tangent(self, parameter: int | Fraction) -> tuple[Q, Q]:
        """Return the exact first derivative (dx/ds, dy/ds)."""
        s = _exact(parameter, "parameter")
        if not 0 <= s <= 1:
            raise ValueError("parameter must lie in [0, 1]")
        denominator = _evaluate_polynomial(self.denominator, s)
        denominator_derivative = _evaluate_polynomial(
            tuple(i * self.denominator[i] for i in range(1, len(self.denominator))), s
        )
        derivatives = []
        for numerator in (self.x_numerator, self.y_numerator):
            numerator_value = _evaluate_polynomial(numerator, s)
            numerator_derivative = _evaluate_polynomial(
                tuple(i * numerator[i] for i in range(1, len(numerator))), s
            )
            derivatives.append(
                self.scale
                * (numerator_derivative * denominator - numerator_value * denominator_derivative)
                / denominator**2
            )
        return derivatives[0], derivatives[1]

    def implicit_residual(self, parameter: int | Fraction) -> Q:
        """Evaluate the exact degree-six implicit astroid polynomial on the arc."""
        x, y = self.evaluate(parameter)
        return astroid_implicit_derivative(x, y, self.scale)

    def endpoints(self) -> tuple[tuple[Q, Q], tuple[Q, Q]]:
        """Return exact start and end coordinates."""
        return self.evaluate(0), self.evaluate(1)


def astroid_piecewise_arcs(a: int | Fraction) -> tuple[AstroidArc, ...]:
    """Return four cusp-to-cusp rational arcs in counterclockwise order.

    The rational half-angle parameter t = tan(theta/2) gives
    cos(theta) = (1-t^2)/(1+t^2) and sin(theta) = 2t/(1+t^2).
    The four compact parameter intervals use, respectively,
    t=-1/s, t=s-1, t=s, and t=1/(1-s). Clearing the removable endpoint
    denominators yields the polynomial numerators below.
    """
    scale = _exact(a, "a")
    if scale <= 0:
        raise ValueError("a must be strictly positive")

    left_bottom_denominator = _cube((1, 0, 1))
    left_bottom = AstroidArc(
        arc_id="left-to-bottom",
        start_cusp="left",
        end_cusp="bottom",
        scale=scale,
        x_numerator=_cube((-1, 0, 1)),
        y_numerator=(0, 0, 0, -8),
        denominator=left_bottom_denominator,
    )

    bottom_right_denominator = _cube((2, -2, 1))
    bottom_right = AstroidArc(
        arc_id="bottom-to-right",
        start_cusp="bottom",
        end_cusp="right",
        scale=scale,
        x_numerator=_cube((0, 2, -1)),
        y_numerator=_cube((-2, 2)),
        denominator=bottom_right_denominator,
    )

    right_top_denominator = _cube((1, 0, 1))
    right_top = AstroidArc(
        arc_id="right-to-top",
        start_cusp="right",
        end_cusp="top",
        scale=scale,
        x_numerator=_cube((1, 0, -1)),
        y_numerator=(0, 0, 0, 8),
        denominator=right_top_denominator,
    )

    top_left_denominator = _cube((2, -2, 1))
    top_left = AstroidArc(
        arc_id="top-to-left",
        start_cusp="top",
        end_cusp="left",
        scale=scale,
        x_numerator=_cube((0, -2, 1)),
        y_numerator=(8, -24, 24, -8),
        denominator=top_left_denominator,
    )

    return left_bottom, bottom_right, right_top, top_left


def astroid_arc_vertices(a: int | Fraction) -> tuple[tuple[Q, Q], ...]:
    """Return the four shared cusp vertices in arc traversal order."""
    return astroid_cusp_points(a)[2:] + astroid_cusp_points(a)[:2]
