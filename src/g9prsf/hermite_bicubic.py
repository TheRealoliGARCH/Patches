"""Nine-position, seven-derivative bicubic Hermite-enriched primitive.

All calculations use fractions.Fraction. Coefficients are ordered by
(i, j) with i outermost and j innermost:
    p(x, y) = sum(c[i, j] * x**i * y**j), 0 <= i,j <= 3.

Derivative functionals are (x, y, dx_order, dy_order).
"""

from __future__ import annotations

from fractions import Fraction
from math import comb
from typing import Iterable, Sequence

Q = Fraction
GEOMETRIC_NODES = (
    (Q(0), Q(0)),
    (Q(1, 2), Q(0)),
    (Q(1), Q(0)),
    (Q(0), Q(1, 2)),
    (Q(1, 2), Q(1, 2)),
    (Q(1), Q(1, 2)),
    (Q(0), Q(1)),
    (Q(1, 2), Q(1)),
    (Q(1), Q(1)),
)

# Seven extra scalar data: (x, y, derivative order in x, order in y).
DERIVATIVE_FUNCTIONALS = (
    (Q(1), Q(0), 1, 0),  # p_x(1, 0)
    (Q(1), Q(1), 0, 1),  # p_y(1, 1)
    (Q(0), Q(0), 1, 1),  # p_xy(0, 0)
    (Q(1), Q(1), 1, 1),  # p_xy(1, 1)
    (Q(0), Q(1), 0, 1),  # p_y(0, 1)
    (Q(1), Q(0), 1, 1),  # p_xy(1, 0)
    (Q(1), Q(1), 1, 0),  # p_x(1, 1)
)

MONOMIALS = tuple((i, j) for i in range(4) for j in range(4))


def _falling_factorial(n: int, k: int) -> int:
    result = 1
    for value in range(n - k + 1, n + 1):
        result *= value
    return result


def _monomial_derivative(i: int, j: int, x: Q, y: Q, dx: int, dy: int) -> Q:
    if dx > i or dy > j:
        return Q(0)
    return (
        Q(_falling_factorial(i, dx) * _falling_factorial(j, dy))
        * x ** (i - dx)
        * y ** (j - dy)
    )


def interpolation_matrix() -> tuple[tuple[Q, ...], ...]:
    functionals = tuple((x, y, 0, 0) for x, y in GEOMETRIC_NODES) + DERIVATIVE_FUNCTIONALS
    return tuple(
        tuple(_monomial_derivative(i, j, x, y, dx, dy) for i, j in MONOMIALS)
        for x, y, dx, dy in functionals
    )


def _solve(matrix: Sequence[Sequence[Q]], rhs: Sequence[Q]) -> tuple[Q, ...]:
    """Solve a nonsingular square system by exact Gauss-Jordan elimination."""
    n = len(matrix)
    if n == 0 or len(rhs) != n or any(len(row) != n for row in matrix):
        raise ValueError("expected a nonempty square matrix and matching rhs")
    augmented = [[Q(value) for value in row] + [Q(rhs[i])] for i, row in enumerate(matrix)]
    for column in range(n):
        pivot = next((row for row in range(column, n) if augmented[row][column]), None)
        if pivot is None:
            raise ValueError("interpolation functionals are not unisolvent")
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        scale = augmented[column][column]
        augmented[column] = [value / scale for value in augmented[column]]
        for row in range(n):
            if row == column:
                continue
            factor = augmented[row][column]
            if factor:
                augmented[row] = [
                    augmented[row][k] - factor * augmented[column][k]
                    for k in range(n + 1)
                ]
    return tuple(augmented[i][-1] for i in range(n))


def interpolate(values: Sequence[Q], derivatives: Sequence[Q]) -> tuple[Q, ...]:
    """Return 16 bicubic coefficients from 9 nodal values and 7 derivatives."""
    if len(values) != 9 or len(derivatives) != 7:
        raise ValueError("expected exactly 9 geometric values and 7 derivative values")
    return _solve(interpolation_matrix(), tuple(map(Q, values)) + tuple(map(Q, derivatives)))


def evaluate_derivative(
    coefficients: Sequence[Q], x: Q, y: Q, dx: int = 0, dy: int = 0
) -> Q:
    """Evaluate a partial derivative of a bicubic polynomial exactly."""
    if len(coefficients) != 16:
        raise ValueError("expected 16 bicubic coefficients")
    return sum(
        Q(coefficients[k]) * _monomial_derivative(i, j, Q(x), Q(y), dx, dy)
        for k, (i, j) in enumerate(MONOMIALS)
    )


def _poly_multiply(
    left: dict[tuple[int, int], Q], right: dict[tuple[int, int], Q]
) -> dict[tuple[int, int], Q]:
    result: dict[tuple[int, int], Q] = {}
    for (i, j), a in left.items():
        for (k, ell), b in right.items():
            key = (i + k, j + ell)
            result[key] = result.get(key, Q(0)) + a * b
    return {key: value for key, value in result.items() if value}


def _linear_power(a: Q, b: Q, c: Q, d: Q, power: int) -> dict[tuple[int, int], Q]:
    """Expand (a + b*u + c*v + d*u*v)**power."""
    base = {(0, 0): Q(a), (1, 0): Q(b), (0, 1): Q(c), (1, 1): Q(d)}
    result = {(0, 0): Q(1)}
    for _ in range(power):
        result = _poly_multiply(result, base)
    return result


def pullback_affine(
    coefficients: Sequence[Q],
    x_map: tuple[Q, Q, Q, Q],
    y_map: tuple[Q, Q, Q, Q],
) -> tuple[Q, ...]:
    """Return coefficients of p(x(u,v), y(u,v)).

    Each map is (constant, coefficient_u, coefficient_v, coefficient_uv).
    The routine supports affine maps by setting the uv coefficient to zero.
    The result must remain bicubic in each variable; otherwise ValueError.
    """
    if len(coefficients) != 16:
        raise ValueError("expected 16 bicubic coefficients")
    x_terms = _linear_power(*map(Q, x_map), 1)
    y_terms = _linear_power(*map(Q, y_map), 1)
    result: dict[tuple[int, int], Q] = {}
    for coefficient, (i, j) in zip(coefficients, MONOMIALS):
        term = _poly_multiply(
            _linear_power(*map(Q, x_map), i),
            _linear_power(*map(Q, y_map), j),
        )
        for key, value in term.items():
            result[key] = result.get(key, Q(0)) + Q(coefficient) * value
    if any(i > 3 or j > 3 for i, j in result):
        raise ValueError("affine pullback is not bicubic in the new coordinates")
    return tuple(result.get(monomial, Q(0)) for monomial in MONOMIALS)


def affine_gradient_transform(
    gradient: tuple[Q, Q], jacobian: tuple[tuple[Q, Q], tuple[Q, Q]]
) -> tuple[Q, Q]:
    """Transform a gradient under x = J * xi + c: grad_xi = J.T grad_x."""
    j00, j01 = map(Q, jacobian[0])
    j10, j11 = map(Q, jacobian[1])
    gx, gy = map(Q, gradient)
    return (j00 * gx + j10 * gy, j01 * gx + j11 * gy)


def affine_hessian_transform(
    hessian: tuple[tuple[Q, Q], tuple[Q, Q]],
    jacobian: tuple[tuple[Q, Q], tuple[Q, Q]],
) -> tuple[tuple[Q, Q], tuple[Q, Q]]:
    """Transform a Hessian under an affine coordinate map: H_xi = J.T H_x J."""
    J = tuple(tuple(map(Q, row)) for row in jacobian)
    H = tuple(tuple(map(Q, row)) for row in hessian)
    jt = ((J[0][0], J[1][0]), (J[0][1], J[1][1]))
    left = tuple(
        tuple(sum(jt[i][k] * H[k][j] for k in range(2)) for j in range(2))
        for i in range(2)
    )
    return tuple(
        tuple(sum(left[i][k] * J[k][j] for k in range(2)) for j in range(2))
        for i in range(2)
    )
