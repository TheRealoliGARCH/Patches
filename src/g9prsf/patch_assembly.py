"""Exact C2 compatibility for two axis-aligned bicubic patches.

Each patch uses local coordinates (xi, eta) and physical map
    X = x0 + sx*xi, Y = y0 + sy*eta.
The two patches share a vertical physical interface X=interface_x and
the same physical Y interval [y_min, y_max]. Either local axis may be
reflected (negative sx or sy). All arithmetic is rational.

C2 across a vertical interface is equivalent to equality along the edge
of p, p_X, and p_XX. Tangential derivatives then agree by differentiating
these polynomial trace identities with respect to physical Y.
"""
from __future__ import annotations

from fractions import Fraction
from math import comb
from typing import Sequence

Q = Fraction
MONOMIALS = tuple((i, j) for i in range(4) for j in range(4))


def _falling(n: int, k: int) -> int:
    out = 1
    for z in range(n - k + 1, n + 1):
        out *= z
    return out


def _add_scaled(target: list[Q], source: Sequence[Q], scale: Q) -> None:
    for k, value in enumerate(source):
        target[k] += scale * value


def _trace_of_monomial(
    i: int, j: int, x_edge: Q, eta0: Q, eta1: Q, dx_order: int, sx: Q
) -> tuple[Q, Q, Q, Q]:
    """Coefficients in t of d_X^r(xi^i eta^j) on the edge.

    eta(t)=eta0+eta1*t and physical d/dX=(1/sx)d/dxi.
    """
    if dx_order > i:
        return (Q(0),) * 4
    factor = Q(_falling(i, dx_order)) * x_edge ** (i - dx_order) / sx**dx_order
    # Terms with k > j have zero binomial coefficient. Skip them
    # before evaluating eta0**(j-k): at eta0=0 the formal expression
    # would otherwise attempt 0 raised to a negative power. This is the
    # exact polynomial-limit convention for the vanishing terms.
    coefficients = []
    for k in range(4):
        if k > j:
            coefficients.append(Q(0))
            continue
        coefficients.append(
            factor
            * Q(comb(j, k))
            * eta0 ** (j - k)
            * eta1**k
        )
    return tuple(coefficients)


def _patch_trace_row(
    patch_map: tuple[Q, Q, Q, Q],
    interface_x: Q,
    y_min: Q,
    y_max: Q,
    dx_order: int,
) -> tuple[tuple[Q, ...], ...]:
    x0, sx, y0, sy = map(Q, patch_map)
    if sx == 0 or sy == 0:
        raise ValueError("patch coordinate scales must be nonzero")
    xi_edge = (Q(interface_x) - x0) / sx
    if xi_edge not in (0, 1):
        raise ValueError("interface must coincide with a local vertical patch edge")
    height = Q(y_max) - Q(y_min)
    if height == 0:
        raise ValueError("physical Y interval must have positive length")
    eta0 = (Q(y_min) - y0) / sy
    eta1 = height / sy
    rows = [[Q(0) for _ in MONOMIALS] for _ in range(4)]
    for column, (i, j) in enumerate(MONOMIALS):
        values = _trace_of_monomial(
            i, j, xi_edge, eta0, eta1, dx_order, sx
        )
        for k, value in enumerate(values):
            rows[k][column] = value
    return tuple(tuple(row) for row in rows)


def two_patch_compatibility_matrix(
    left_map: tuple[Q, Q, Q, Q],
    right_map: tuple[Q, Q, Q, Q],
    interface_x: Q,
    y_interval: tuple[Q, Q] = (Q(0), Q(1)),
) -> tuple[tuple[Q, ...], ...]:
    """Build the 12x32 exact matrix for C2 matching across a vertical edge.

    Maps are (x0, sx, y0, sy). Coefficients are ordered as MONOMIALS
    for the left patch, followed by MONOMIALS for the right patch.
    Rows are grouped by physical X derivative order 0,1,2, then powers
    1,t,t^2,t^3 along Y=y_min+(y_max-y_min)*t.
    """
    y_min, y_max = map(Q, y_interval)
    rows: list[tuple[Q, ...]] = []
    for derivative_order in range(3):
        left = _patch_trace_row(
            left_map, Q(interface_x), y_min, y_max, derivative_order
        )
        right = _patch_trace_row(
            right_map, Q(interface_x), y_min, y_max, derivative_order
        )
        for k in range(4):
            rows.append(tuple(left[k]) + tuple(-v for v in right[k]))
    return tuple(rows)


def exact_rank(matrix: Sequence[Sequence[Q]]) -> int:
    """Return matrix rank using exact rational row reduction."""
    if not matrix:
        return 0
    a = [[Q(v) for v in row] for row in matrix]
    nrows, ncols = len(a), len(a[0])
    if any(len(row) != ncols for row in a):
        raise ValueError("ragged matrix")
    pivot_row = 0
    for col in range(ncols):
        pivot = next((r for r in range(pivot_row, nrows) if a[r][col]), None)
        if pivot is None:
            continue
        a[pivot_row], a[pivot] = a[pivot], a[pivot_row]
        pivot_value = a[pivot_row][col]
        a[pivot_row] = [v / pivot_value for v in a[pivot_row]]
        for r in range(nrows):
            if r == pivot_row:
                continue
            factor = a[r][col]
            if factor:
                a[r] = [a[r][c] - factor * a[pivot_row][c] for c in range(ncols)]
        pivot_row += 1
        if pivot_row == nrows:
            break
    return pivot_row


def allocation_dimension(matrix: Sequence[Sequence[Q]]) -> int:
    """Dimension of the homogeneous compatible coefficient space."""
    if not matrix:
        raise ValueError("matrix must be nonempty")
    return len(matrix[0]) - exact_rank(matrix)
