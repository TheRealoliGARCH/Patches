"""Exact-arithmetic primitives for G9PRSF experiments."""

from .coordinate_jets import AffineCoordinateMap, transform_jet

from .hermite_bicubic import (
    DERIVATIVE_FUNCTIONALS,
    GEOMETRIC_NODES,
    interpolate,
    interpolation_matrix,
    pullback_affine,
    evaluate_derivative,
)
from .interface_compatibility import (\n    CompatibilityEquation,\n    PatchBlock,\n    PatchCompatibilitySystem,\n)\nfrom .local_spaces import (
    AffineSolution,
    FiniteDimensionalSpace,
    LinearFunctional,
    evaluate_functional,
    solve_interpolation,
)

__all__ = [
    "AffineCoordinateMap",
    "transform_jet",
    "DERIVATIVE_FUNCTIONALS",
    "GEOMETRIC_NODES",
    "interpolate",
    "interpolation_matrix",
    "pullback_affine",
    "evaluate_derivative",
    "CompatibilityEquation",\n    "PatchBlock",\n    "PatchCompatibilitySystem",\n    "AffineSolution",
    "FiniteDimensionalSpace",
    "LinearFunctional",
    "evaluate_functional",
    "solve_interpolation",
]
