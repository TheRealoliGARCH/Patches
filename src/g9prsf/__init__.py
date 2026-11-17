"""Exact-arithmetic primitives for G9PRSF experiments."""

from .astroid import astroid_cusp_points, astroid_implicit_derivative, astroid_polynomial_terms
from .real_roots import RealRootInterval, isolate_real_roots, polynomial_gcd
from .bivariate_eliminant import IndependentParameterEliminant, independent_parameter_eliminant
from .curve_intersections import RationalCurveIntersection, verify_rational_parameter_pairs
from .rational_fiber_lifting import RationalProjectionFiber, RationalFiberLifting, lift_rational_projection_roots
from .cubic_eliminant import (
    SameParameterRealRootAnalysis,
    same_parameter_real_roots,
    SameParameterEliminant,
    polynomial_resultant,
    same_parameter_cubic_eliminant,
)
from .astroid_arcs import AstroidArc, astroid_arc_vertices, astroid_piecewise_arcs
from .astroid_g9hb16 import (
    AstroidCuspSignature,
    AstroidHalfArcPatch,
    AstroidJoinDiagnostic,
    astroid_g9hb16_approximations,
    astroid_g9hb16_c1_approximations,
    diagnose_astroid_half_arc_joins,
)
from .astroid_error_bounds import (
    AstroidGlobalErrorCertificate,
    AstroidSegmentErrorCertificate,
    certify_astroid_c2_error,
)
from .astroid_g9hb16_c2 import (
    AstroidC2JoinDiagnostic,
    AstroidC2SegmentPatch,
    astroid_g9hb16_c2_approximations,
    diagnose_astroid_c2_joins,
)
from .coordinate_jets import AffineCoordinateMap, transform_jet
from .corner_diagnostics import CornerDiagnostic, CornerMismatch, diagnose_corner
from .edge_diagnostics import EdgeDiagnostic, EdgeMismatch, diagnose_edge
from .singularity_diagnostics import (
    AstroidCuspDiagnostic,
    SingularityMarker,
    astroid_cusp_marker,
    diagnose_astroid_cusp,
)
from .rectangle_identity import (
    RectangleRatios,
    identity_holds,
    identity_residual,
    ratios_from_2x2,
    rectangle_ratios,
    table_determinant,
    table_identity_residual,
    verify_market_cap_table,
    verify_rectangle,
)

from .hermite_bicubic import (
    DERIVATIVE_FUNCTIONALS,
    GEOMETRIC_NODES,
    interpolate,
    interpolation_matrix,
    pullback_affine,
    evaluate_derivative,
)
from .interface_compatibility import (
    CompatibilityEquation,
    PatchBlock,
    PatchCompatibilitySystem,
)
from .local_spaces import (
    AffineSolution,
    FiniteDimensionalSpace,
    LinearFunctional,
    evaluate_functional,
    solve_interpolation,
)

__all__ = [
    "IndependentParameterEliminant",
    "independent_parameter_eliminant",
    "RationalProjectionFiber",
    "RationalFiberLifting",
    "lift_rational_projection_roots",
    "RationalCurveIntersection",
    "verify_rational_parameter_pairs",
    "RealRootInterval",
    "isolate_real_roots",
    "polynomial_gcd",
    "SameParameterRealRootAnalysis",
    "same_parameter_real_roots",
    "SameParameterEliminant",
    "polynomial_resultant",
    "same_parameter_cubic_eliminant",
    "astroid_polynomial_terms",
    "astroid_implicit_derivative",
    "astroid_cusp_points",
    "AstroidArc",
    "astroid_piecewise_arcs",
    "astroid_arc_vertices",
    "AstroidCuspSignature",
    "AstroidHalfArcPatch",
    "AstroidJoinDiagnostic",
    "astroid_g9hb16_approximations",
    "astroid_g9hb16_c1_approximations",
    "diagnose_astroid_half_arc_joins",
    "AstroidC2JoinDiagnostic",
    "AstroidC2SegmentPatch",
    "astroid_g9hb16_c2_approximations",
    "diagnose_astroid_c2_joins",
    "AstroidGlobalErrorCertificate",
    "AstroidSegmentErrorCertificate",
    "certify_astroid_c2_error",
    "SingularityMarker",
    "AstroidCuspDiagnostic",
    "astroid_cusp_marker",
    "diagnose_astroid_cusp",
    "AffineCoordinateMap",
    "transform_jet",
    "CornerDiagnostic",
    "CornerMismatch",
    "diagnose_corner",
    "EdgeDiagnostic",
    "EdgeMismatch",
    "diagnose_edge",
    "RectangleRatios",
    "rectangle_ratios",
    "identity_residual",
    "identity_holds",
    "verify_rectangle",
    "ratios_from_2x2",
    "table_determinant",
    "table_identity_residual",
    "verify_market_cap_table",
    "DERIVATIVE_FUNCTIONALS",
    "GEOMETRIC_NODES",
    "interpolate",
    "interpolation_matrix",
    "pullback_affine",
    "evaluate_derivative",
    "CompatibilityEquation",
    "PatchBlock",
    "PatchCompatibilitySystem",
    "AffineSolution",
    "FiniteDimensionalSpace",
    "LinearFunctional",
    "evaluate_functional",
    "solve_interpolation",
]
