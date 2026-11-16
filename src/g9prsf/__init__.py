"""Exact-arithmetic primitives for G9PRSF experiments."""

from .hermite_bicubic import (
    DERIVATIVE_FUNCTIONALS,
    GEOMETRIC_NODES,
    interpolate,
    interpolation_matrix,
    pullback_affine,
    evaluate_derivative,
)
from .local_spaces import (
    AffineSolution,
    FiniteDimensionalSpace,
    LinearFunctional,
    evaluate_functional,
    solve_interpolation,
)

__all__ = [
    "DERIVATIVE_FUNCTIONALS",
    "GEOMETRIC_NODES",
    "interpolate",
    "interpolation_matrix",
    "pullback_affine",
    "evaluate_derivative",
    "AffineSolution",
    "FiniteDimensionalSpace",
    "LinearFunctional",
    "evaluate_functional",
    "solve_interpolation",
]
