"""General finite-dimensional local representation spaces.

The module separates a local basis from the linear functionals used to
describe or constrain a represented object. All linear algebra is exact
over fractions.Fraction.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Sequence

Q = Fraction


@dataclass(frozen=True)
class FiniteDimensionalSpace:
    """A finite-dimensional space specified by an ordered basis."""

    basis: tuple[str, ...]

    def __post_init__(self) -> None:
        if not self.basis:
            raise ValueError("a representation space needs at least one basis element")
        if any(not isinstance(name, str) or not name for name in self.basis):
            raise ValueError("basis labels must be nonempty strings")
        if len(set(self.basis)) != len(self.basis):
            raise ValueError("basis labels must be unique")

    @property
    def dimension(self) -> int:
        return len(self.basis)

    def interpolation_matrix(
        self, functionals: Sequence[LinearFunctional]
    ) -> tuple[tuple[Q, ...], ...]:
        """Return the matrix of functional actions on the ordered basis."""
        rows = []
        for functional in functionals:
            if len(functional.weights) != self.dimension:
                raise ValueError(
                    f"functional {functional.name!r} has {len(functional.weights)} "
                    f"weights; expected {self.dimension}"
                )
            rows.append(functional.weights)
        return tuple(rows)


@dataclass(frozen=True)
class LinearFunctional:
    """A linear functional represented by its values on an ordered basis."""

    name: str
    weights: tuple[Q, ...]

    def __post_init__(self) -> None:
        if not self.name:
            raise ValueError("a functional needs a nonempty name")
        if not self.weights:
            raise ValueError("a functional needs at least one basis weight")
        object.__setattr__(self, "weights", tuple(Q(value) for value in self.weights))


@dataclass(frozen=True)
class AffineSolution:
    """Exact affine solution set x = particular + span(nullspace_basis)."""

    particular: tuple[Q, ...]
    nullspace_basis: tuple[tuple[Q, ...], ...]
    rank: int
    pivot_columns: tuple[int, ...]

    @property
    def dimension(self) -> int:
        return len(self.nullspace_basis)


def _rref(
    matrix: Sequence[Sequence[Q]], n_columns: int
) -> tuple[list[list[Q]], tuple[int, ...]]:
    """Compute exact reduced row-echelon form and coefficient pivots."""
    rows = [[Q(value) for value in row] for row in matrix]
    if any(len(row) != n_columns + 1 for row in rows):
        raise ValueError("expected an augmented matrix with one rhs column")

    pivot_columns: list[int] = []
    pivot_row = 0
    for column in range(n_columns):
        candidate = next(
            (r for r in range(pivot_row, len(rows)) if rows[r][column] != 0),
            None,
        )
        if candidate is None:
            continue
        rows[pivot_row], rows[candidate] = rows[candidate], rows[pivot_row]
        pivot = rows[pivot_row][column]
        rows[pivot_row] = [value / pivot for value in rows[pivot_row]]
        for r in range(len(rows)):
            if r == pivot_row:
                continue
            factor = rows[r][column]
            if factor:
                rows[r] = [
                    rows[r][j] - factor * rows[pivot_row][j]
                    for j in range(len(rows[r]))
                ]
        pivot_columns.append(column)
        pivot_row += 1
        if pivot_row == len(rows):
            break
    return rows, tuple(pivot_columns)


def solve_interpolation(
    space: FiniteDimensionalSpace,
    functionals: Sequence[LinearFunctional],
    data: Sequence[Q],
) -> AffineSolution:
    """Solve M a = data exactly, retaining all admissible coefficient freedom."""
    if len(functionals) != len(data):
        raise ValueError("the number of data values must equal the number of functionals")

    matrix = space.interpolation_matrix(functionals)
    augmented = [
        list(row) + [Q(value)]
        for row, value in zip(matrix, data)
    ]
    reduced, pivots = _rref(augmented, space.dimension)

    for row in reduced:
        if all(value == 0 for value in row[: space.dimension]) and row[-1] != 0:
            raise ValueError("interpolation data are inconsistent with the local space")

    pivot_rows = {column: row_index for row_index, column in enumerate(pivots)}
    particular = [Q(0)] * space.dimension
    for column, row_index in pivot_rows.items():
        particular[column] = reduced[row_index][-1]

    free_columns = tuple(
        column for column in range(space.dimension) if column not in pivots
    )
    nullspace: list[tuple[Q, ...]] = []
    for free_column in free_columns:
        vector = [Q(0)] * space.dimension
        vector[free_column] = Q(1)
        for pivot_column, row_index in pivot_rows.items():
            vector[pivot_column] = -reduced[row_index][free_column]
        nullspace.append(tuple(vector))

    return AffineSolution(
        particular=tuple(particular),
        nullspace_basis=tuple(nullspace),
        rank=len(pivots),
        pivot_columns=pivots,
    )


def evaluate_functional(
    functional: LinearFunctional, coefficients: Sequence[Q]
) -> Q:
    """Evaluate a functional on coefficient coordinates exactly."""
    if len(functional.weights) != len(coefficients):
        raise ValueError("functional and coefficient dimensions do not agree")
    return sum(
        weight * Q(coefficient)
        for weight, coefficient in zip(functional.weights, coefficients)
    )
