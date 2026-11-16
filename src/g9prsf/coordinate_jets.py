"""Exact affine coordinate maps and finite differential-jet transformations.

Convention: physical coordinates x and local coordinates xi are related by
    x = J xi + c.
A jet supplied to transform_jet contains ordinary partial derivatives in x
at the physical point corresponding to the local point under consideration.
All arithmetic is exact over fractions.Fraction.
"""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction
from math import prod
from typing import Mapping

Q = Fraction
MultiIndex = tuple[int, ...]

def _determinant(matrix: tuple[tuple[Q, ...], ...]) -> Q:
    rows = [list(row) for row in matrix]
    n = len(rows)
    determinant = Q(1)
    for column in range(n):
        pivot = next((r for r in range(column, n) if rows[r][column]), None)
        if pivot is None:
            return Q(0)
        if pivot != column:
            rows[column], rows[pivot] = rows[pivot], rows[column]
            determinant = -determinant
        value = rows[column][column]
        determinant *= value
        for r in range(column + 1, n):
            if rows[r][column]:
                factor = rows[r][column] / value
                for j in range(column + 1, n):
                    rows[r][j] -= factor * rows[column][j]
                rows[r][column] = Q(0)
    return determinant

@dataclass(frozen=True)
class AffineCoordinateMap:
    """Invertible affine map x = J xi + c in an arbitrary finite dimension."""
    jacobian: tuple[tuple[Q, ...], ...]
    offset: tuple[Q, ...]

    def __post_init__(self) -> None:
        jacobian = tuple(tuple(Q(value) for value in row) for row in self.jacobian)
        offset = tuple(Q(value) for value in self.offset)
        n = len(jacobian)
        if n == 0 or any(len(row) != n for row in jacobian):
            raise ValueError("the Jacobian must be a nonempty square matrix")
        if len(offset) != n:
            raise ValueError("the offset dimension must match the Jacobian")
        if _determinant(jacobian) == 0:
            raise ValueError("the affine coordinate map must be invertible")
        object.__setattr__(self, "jacobian", jacobian)
        object.__setattr__(self, "offset", offset)

    @property
    def dimension(self) -> int:
        return len(self.jacobian)

    def map_point(self, local_point: tuple[Q, ...]) -> tuple[Q, ...]:
        """Map a local-coordinate point xi to physical coordinates x."""
        if len(local_point) != self.dimension:
            raise ValueError("point dimension must match the coordinate map")
        point = tuple(Q(value) for value in local_point)
        return tuple(
            self.offset[i] + sum(
                self.jacobian[i][j] * point[j] for j in range(self.dimension)
            )
            for i in range(self.dimension)
        )

def _multiindices(dimension: int, total_order: int):
    if dimension == 1:
        yield (total_order,)
        return
    for first in range(total_order + 1):
        for tail in _multiindices(dimension - 1, total_order - first):
            yield (first,) + tail

def _poly_multiply(left: dict[MultiIndex, Q], right: dict[MultiIndex, Q]) -> dict[MultiIndex, Q]:
    result: dict[MultiIndex, Q] = {}
    for left_index, left_value in left.items():
        for right_index, right_value in right.items():
            index = tuple(a + b for a, b in zip(left_index, right_index))
            result[index] = result.get(index, Q(0)) + left_value * right_value
    return {index: value for index, value in result.items() if value}

def _linear_form_power(row: tuple[Q, ...], power: int) -> dict[MultiIndex, Q]:
    dimension = len(row)
    result = {(0,) * dimension: Q(1)}
    linear_form = {}
    for coordinate, value in enumerate(row):
        if value:
            index = tuple(1 if j == coordinate else 0 for j in range(dimension))
            linear_form[index] = value
    for _ in range(power):
        result = _poly_multiply(result, linear_form)
    return result

def _multi_factorial(index: MultiIndex) -> int:
    result = 1
    for value in index:
        for factor in range(2, value + 1):
            result *= factor
    return result

def transform_jet(
    physical_jet: Mapping[MultiIndex, Q],
    coordinate_map: AffineCoordinateMap,
) -> dict[MultiIndex, Q]:
    """Transform a complete scalar differential jet from x-coordinates to xi.

    Input values are ordinary derivatives D_x^alpha f. The returned mapping
    contains D_xi^beta f through the same maximum total order. Missing
    multi-indices are rejected rather than silently treated as zero.
    """
    if not physical_jet:
        raise ValueError("a differential jet cannot be empty")
    dimension = coordinate_map.dimension
    jet: dict[MultiIndex, Q] = {}
    for index, value in physical_jet.items():
        if (
            not isinstance(index, tuple)
            or len(index) != dimension
            or any(not isinstance(order, int) or order < 0 for order in index)
        ):
            raise ValueError("jet keys must be nonnegative integer multi-indices")
        jet[index] = Q(value)
    maximum_order = max(sum(index) for index in jet)
    for order in range(maximum_order + 1):
        for index in _multiindices(dimension, order):
            if index not in jet:
                raise ValueError("the supplied differential jet is incomplete")

    # Compose the truncated Taylor polynomial with dx = J dxi.
    transformed_taylor: dict[MultiIndex, Q] = {}
    for alpha, derivative in jet.items():
        term = {(0,) * dimension: derivative / Q(_multi_factorial(alpha))}
        for physical_axis, power in enumerate(alpha):
            term = _poly_multiply(
                term,
                _linear_form_power(coordinate_map.jacobian[physical_axis], power),
            )
        for beta, coefficient in term.items():
            transformed_taylor[beta] = transformed_taylor.get(beta, Q(0)) + coefficient

    return {
        beta: transformed_taylor.get(beta, Q(0)) * Q(_multi_factorial(beta))
        for order in range(maximum_order + 1)
        for beta in _multiindices(dimension, order)
    }
