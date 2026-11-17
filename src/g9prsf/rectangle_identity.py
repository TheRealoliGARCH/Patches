"""Exact rectangle and 2x2-table forms of the R-r-rho identity.

All calculations use fractions.Fraction. Floating-point inputs are rejected so
that an exact zero residual cannot be confused with numerical tolerance.
"""
from __future__ import annotations

from fractions import Fraction
from typing import NamedTuple


class RectangleRatios(NamedTuple):
    """The three dimensionless ratios R, r, and rho."""

    R: Fraction
    r: Fraction
    rho: Fraction


def _exact(value: int | Fraction, name: str) -> Fraction:
    if isinstance(value, bool) or isinstance(value, float):
        raise TypeError(f"{name} must be an int or Fraction, not {type(value).__name__}")
    try:
        return Fraction(value)
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        raise TypeError(f"{name} must be an int or Fraction") from exc


def rectangle_ratios(
    width: int | Fraction,
    height: int | Fraction,
    x: int | Fraction,
    y: int | Fraction,
) -> RectangleRatios:
    """Return R=x/(w-x), r=y/(h-y), rho=xy/(wh-xy).

    The point (x, y) must lie strictly inside a rectangle with positive
    width and height.
    """
    w = _exact(width, "width")
    h = _exact(height, "height")
    xx = _exact(x, "x")
    yy = _exact(y, "y")
    if w <= 0 or h <= 0:
        raise ValueError("width and height must be positive")
    if not (0 < xx < w and 0 < yy < h):
        raise ValueError("the point must lie strictly inside the rectangle")
    return RectangleRatios(
        xx / (w - xx),
        yy / (h - yy),
        (xx * yy) / (w * h - xx * yy),
    )


def identity_residual(R: int | Fraction, r: int | Fraction, rho: int | Fraction) -> Fraction:
    """Return (1+R)*rho - r*(R-rho), exactly."""
    RR = _exact(R, "R")
    rr = _exact(r, "r")
    rh = _exact(rho, "rho")
    return (1 + RR) * rh - rr * (RR - rh)


def identity_holds(R: int | Fraction, r: int | Fraction, rho: int | Fraction) -> bool:
    """Return whether the R-r-rho identity holds exactly."""
    return identity_residual(R, r, rho) == 0


def verify_rectangle(
    width: int | Fraction,
    height: int | Fraction,
    x: int | Fraction,
    y: int | Fraction,
) -> bool:
    """Compute the ratios from a valid rectangle and verify the identity."""
    ratios = rectangle_ratios(width, height, x, y)
    return identity_holds(*ratios)


def ratios_from_2x2(
    a: int | Fraction,
    b: int | Fraction,
    c: int | Fraction,
    d: int | Fraction,
) -> RectangleRatios:
    """Map a positive 2x2 table to its margin and focal-cell ratios.

    Table layout:
        [[a, b],
         [c, d]]

    R=(a+b)/(c+d), r=(a+c)/(b+d), rho=a/(b+c+d).
    """
    aa, bb, cc, dd = (
        _exact(a, "a"),
        _exact(b, "b"),
        _exact(c, "c"),
        _exact(d, "d"),
    )
    if min(aa, bb, cc, dd) <= 0:
        raise ValueError("all four table cells must be strictly positive")
    return RectangleRatios(
        (aa + bb) / (cc + dd),
        (aa + cc) / (bb + dd),
        aa / (bb + cc + dd),
    )


def table_determinant(
    a: int | Fraction,
    b: int | Fraction,
    c: int | Fraction,
    d: int | Fraction,
) -> Fraction:
    """Return ad-bc, the rank-one / multiplicative-separability criterion."""
    aa, bb, cc, dd = (
        _exact(a, "a"),
        _exact(b, "b"),
        _exact(c, "c"),
        _exact(d, "d"),
    )
    return aa * dd - bb * cc


def table_identity_residual(
    a: int | Fraction,
    b: int | Fraction,
    c: int | Fraction,
    d: int | Fraction,
) -> Fraction:
    """Evaluate the R-r-rho residual induced by a positive 2x2 table."""
    ratios = ratios_from_2x2(a, b, c, d)
    return identity_residual(*ratios)


def verify_market_cap_table(
    a: int | Fraction,
    b: int | Fraction,
    c: int | Fraction,
    d: int | Fraction,
) -> bool:
    """Return whether the table has the rectangle's separable structure.

    For strictly positive cells, this is equivalent to ad=bc. It is a
    model restriction/diagnostic, not a requirement that arbitrary empirical
    market-cap tables must satisfy.
    """
    return table_determinant(a, b, c, d) == 0
