"""Exact implicit geometry and cusp diagnostics for the astroid.

The astroid of scale a > 0 is represented by the degree-six implicit
polynomial (x**2 + y**2 - a**2)**3 + 27*a**2*x**2*y**2.
All inputs and outputs use exact fractions; floating-point inputs are rejected.
"""
from __future__ import annotations

from fractions import Fraction
from typing import Mapping

Q = Fraction
Exponent = tuple[int, int]


def _exact(value: int | Fraction, label: str) -> Q:
    if isinstance(value, bool) or isinstance(value, float):
        raise TypeError(f"{label} must be an int or Fraction")
    try:
        return Q(value)
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        raise TypeError(f"{label} must be an int or Fraction") from exc


def _falling_factorial(n: int, k: int) -> int:
    result = 1
    for value in range(n - k + 1, n + 1):
        result *= value
    return result


def astroid_polynomial_terms(a: int | Fraction) -> Mapping[Exponent, Q]:
    """Return nonzero monomial coefficients for the implicit astroid F_a."""
    scale = _exact(a, "a")
    if scale <= 0:
        raise ValueError("a must be strictly positive")
    a2 = scale**2
    a4 = a2**2
    a6 = a4 * a2
    return {
        (6, 0): Q(1),
        (0, 6): Q(1),
        (4, 2): Q(3),
        (2, 4): Q(3),
        (4, 0): -3 * a2,
        (2, 2): 21 * a2,
        (0, 4): -3 * a2,
        (2, 0): 3 * a4,
        (0, 2): 3 * a4,
        (0, 0): -a6,
    }


def astroid_implicit_derivative(
    x: int | Fraction,
    y: int | Fraction,
    a: int | Fraction,
    dx: int = 0,
    dy: int = 0,
) -> Q:
    """Evaluate partial derivative of F_a exactly."""
    xq = _exact(x, "x")
    yq = _exact(y, "y")
    terms = astroid_polynomial_terms(a)
    for name, order in (("dx", dx), ("dy", dy)):
        if isinstance(order, bool) or not isinstance(order, int) or order < 0:
            raise ValueError(f"{name} must be a nonnegative integer")
    result = Q(0)
    for (i, j), coefficient in terms.items():
        if dx > i or dy > j:
            continue
        multiplier = _falling_factorial(i, dx) * _falling_factorial(j, dy)
        result += coefficient * multiplier * xq ** (i - dx) * yq ** (j - dy)
    return result


def astroid_cusp_points(a: int | Fraction) -> tuple[tuple[Q, Q], ...]:
    """Return the four exact cusp coordinates in counterclockwise order."""
    scale = _exact(a, "a")
    if scale <= 0:
        raise ValueError("a must be strictly positive")
    return (
        (scale, Q(0)),
        (Q(0), scale),
        (-scale, Q(0)),
        (Q(0), -scale),
    )
