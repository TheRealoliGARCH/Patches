"""G9-HB16 bicubic approximations of the four exact astroid arcs.

Each cusp-to-cusp reference arc is split at its midpoint. Each half is
parameterized from its midpoint to its cusp, placing the cusp at the
G9-HB16 right boundary where the primitive supplies first-derivative data.
The two scalar bicubic fields represent the parametric x and y coordinates;
both are constant in the transverse patch coordinate.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Sequence

from .astroid_arcs import AstroidArc, astroid_piecewise_arcs
from .hermite_bicubic import GEOMETRIC_NODES, evaluate_derivative, interpolate

Q = Fraction


def _exact(value: int | Fraction, label: str) -> Q:
    if isinstance(value, bool) or isinstance(value, float):
        raise TypeError(f"{label} must be an int or Fraction")
    try:
        return Q(value)
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        raise TypeError(f"{label} must be an int or Fraction") from exc


@dataclass(frozen=True)
class AstroidCuspSignature:
    """First three parameter derivatives of an approximated cusp."""

    cusp: str
    first_derivative: tuple[Q, Q]
    second_derivative: tuple[Q, Q]
    third_derivative: tuple[Q, Q]
    determinant: Q

    @property
    def is_semicubical(self) -> bool:
        """Whether the endpoint has zero velocity and independent 2nd/3rd jets."""
        return self.first_derivative == (Q(0), Q(0)) and self.determinant != 0


@dataclass(frozen=True)
class AstroidHalfArcPatch:
    """A pair of G9-HB16 scalar patches encoding one parametric half-arc."""

    arc: AstroidArc
    half: str
    cusp: str
    x_coefficients: tuple[Q, ...]
    y_coefficients: tuple[Q, ...]

    def __post_init__(self) -> None:
        if self.half not in ("start", "end"):
            raise ValueError("half must be 'start' or 'end'")
        if len(self.x_coefficients) != 16 or len(self.y_coefficients) != 16:
            raise ValueError("each coordinate patch must contain 16 bicubic coefficients")

    def _reference_parameter(self, parameter: Q) -> Q:
        return (Q(1) - parameter) / 2 if self.half == "start" else (Q(1) + parameter) / 2

    def evaluate(
        self, parameter: int | Fraction, transverse: int | Fraction = 0
    ) -> tuple[Q, Q]:
        """Evaluate the approximate parametric curve at local (u, v)."""
        u = _exact(parameter, "parameter")
        v = _exact(transverse, "transverse")
        if not 0 <= u <= 1 or not 0 <= v <= 1:
            raise ValueError("local parameters must lie in [0, 1]")
        return (
            evaluate_derivative(self.x_coefficients, u, v),
            evaluate_derivative(self.y_coefficients, u, v),
        )

    def tangent(self, parameter: int | Fraction) -> tuple[Q, Q]:
        """Return the approximate coordinate derivative with respect to local u."""
        u = _exact(parameter, "parameter")
        if not 0 <= u <= 1:
            raise ValueError("parameter must lie in [0, 1]")
        return (
            evaluate_derivative(self.x_coefficients, u, Q(0), 1, 0),
            evaluate_derivative(self.y_coefficients, u, Q(0), 1, 0),
        )

    def reference_point(self, parameter: int | Fraction) -> tuple[Q, Q]:
        """Evaluate the exact rational arc at the corresponding reference parameter."""
        u = _exact(parameter, "parameter")
        if not 0 <= u <= 1:
            raise ValueError("parameter must lie in [0, 1]")
        return self.arc.evaluate(self._reference_parameter(u))

    def coordinate_error(self, parameter: int | Fraction) -> tuple[Q, Q]:
        """Return approximate minus exact coordinate values."""
        approximate = self.evaluate(parameter)
        reference = self.reference_point(parameter)
        return approximate[0] - reference[0], approximate[1] - reference[1]

    def sampled_max_error(self, parameters: Sequence[int | Fraction]) -> Q:
        """Return a sampled L-infinity coordinate error (not a certified bound)."""
        if not parameters:
            raise ValueError("at least one sample parameter is required")
        errors = []
        for parameter in parameters:
            dx, dy = self.coordinate_error(parameter)
            errors.append(max(abs(dx), abs(dy)))
        return max(errors)

    def cusp_signature(self) -> AstroidCuspSignature:
        """Return the local first-, second- and third-order cusp signature."""
        first = self.tangent(1)
        second = (
            evaluate_derivative(self.x_coefficients, Q(1), Q(0), 2, 0),
            evaluate_derivative(self.y_coefficients, Q(1), Q(0), 2, 0),
        )
        third = (
            evaluate_derivative(self.x_coefficients, Q(1), Q(0), 3, 0),
            evaluate_derivative(self.y_coefficients, Q(1), Q(0), 3, 0),
        )
        determinant = second[0] * third[1] - second[1] * third[0]
        return AstroidCuspSignature(self.cusp, first, second, third, determinant)


@dataclass(frozen=True)
class AstroidJoinDiagnostic:
    """Exact C0/C1 comparison where the two half-arcs meet at their midpoint."""

    arc_id: str
    midpoint: tuple[Q, Q]
    position_residual: tuple[Q, Q]
    first_half_tangent: tuple[Q, Q]
    second_half_tangent: tuple[Q, Q]
    tangent_residual: tuple[Q, Q]

    @property
    def c0_compatible(self) -> bool:
        return self.position_residual == (Q(0), Q(0))

    @property
    def c1_compatible(self) -> bool:
        return self.c0_compatible and self.tangent_residual == (Q(0), Q(0))


def _coordinate_coefficients(
    arc: AstroidArc, half: str, coordinate: int
) -> tuple[Q, ...]:
    def reference_parameter(u: Q) -> Q:
        return (Q(1) - u) / 2 if half == "start" else (Q(1) + u) / 2

    values = tuple(
        arc.evaluate(reference_parameter(u))[coordinate]
        for u, _v in GEOMETRIC_NODES
    )
    cusp_parameter = Q(0) if half == "start" else Q(1)
    parameter_scale = Q(-1, 2) if half == "start" else Q(1, 2)
    cusp_derivative = arc.tangent(cusp_parameter)[coordinate] * parameter_scale
    derivatives = (
        cusp_derivative,
        Q(0),
        Q(0),
        Q(0),
        Q(0),
        Q(0),
        cusp_derivative,
    )
    return interpolate(values, derivatives)


def astroid_g9hb16_approximations(
    scale: int | Fraction,
) -> tuple[AstroidHalfArcPatch, ...]:
    """Build eight exact G9-HB16 half-arc approximations, preserving cusp endpoints.

    The 9 geometric values are exact reference-curve samples at local
    u=0, 1/2, 1, repeated over v=0, 1/2, 1. The seven derivative data
    encode the u-derivative at the cusp-side boundary and zero transverse
    derivatives, so each coordinate field is univariate in u.
    """
    arcs = astroid_piecewise_arcs(scale)
    patches = []
    for arc in arcs:
        for half, cusp in (("start", arc.start_cusp), ("end", arc.end_cusp)):
            patches.append(
                AstroidHalfArcPatch(
                    arc=arc,
                    half=half,
                    cusp=cusp,
                    x_coefficients=_coordinate_coefficients(arc, half, 0),
                    y_coefficients=_coordinate_coefficients(arc, half, 1),
                )
            )
    return tuple(patches)


def _c1_coordinate_coefficients(
    arc: AstroidArc, half: str, coordinate: int
) -> tuple[Q, ...]:
    """Fit one coordinate with prescribed midpoint and cusp tangents.

    The exact midpoint and cusp positions are retained. The interior geometric
    sample at u=1/2 is adjusted so the cubic has the prescribed derivative at
    u=0 and zero derivative at the cusp u=1. This is the unique cubic satisfying
    those four scalar Hermite conditions.
    """
    midpoint = arc.evaluate(Q(1, 2))[coordinate]
    cusp_parameter = Q(0) if half == "start" else Q(1)
    parameter_scale = Q(-1, 2) if half == "start" else Q(1, 2)
    cusp_value = arc.evaluate(cusp_parameter)[coordinate]
    midpoint_derivative = arc.tangent(Q(1, 2))[coordinate] * parameter_scale
    adjusted_middle = (
        midpoint + (cusp_value - midpoint) / 2 + midpoint_derivative / 8
    )
    values_by_u = {
        Q(0): midpoint,
        Q(1, 2): adjusted_middle,
        Q(1): cusp_value,
    }
    values = tuple(values_by_u[u] for u, _v in GEOMETRIC_NODES)
    cusp_derivative = arc.tangent(cusp_parameter)[coordinate] * parameter_scale
    derivatives = (
        cusp_derivative,
        Q(0),
        Q(0),
        Q(0),
        Q(0),
        Q(0),
        cusp_derivative,
    )
    return interpolate(values, derivatives)


def astroid_g9hb16_c1_approximations(
    scale: int | Fraction,
) -> tuple[AstroidHalfArcPatch, ...]:
    """Build eight exact G9-HB16 half-arcs with C1-compatible midpoint joins.

    Each half retains the exact rational reference positions at its midpoint
    and cusp. The interior u=1/2 geometric sample is adjusted to impose the
    exact reference tangent at the shared midpoint. The cusp derivative stays
    zero, and all transverse/mixed derivative data remain zero.
    """
    arcs = astroid_piecewise_arcs(scale)
    patches = []
    for arc in arcs:
        for half, cusp in (("start", arc.start_cusp), ("end", arc.end_cusp)):
            patches.append(
                AstroidHalfArcPatch(
                    arc=arc,
                    half=half,
                    cusp=cusp,
                    x_coefficients=_c1_coordinate_coefficients(arc, half, 0),
                    y_coefficients=_c1_coordinate_coefficients(arc, half, 1),
                )
            )
    return tuple(patches)


def diagnose_astroid_half_arc_joins(
    patches: Sequence[AstroidHalfArcPatch],
) -> tuple[AstroidJoinDiagnostic, ...]:
    """Compare position and oriented tangent at each regular-arc midpoint.

    The returned tangent residual is expressed in the original rational arc
    parameter s, not in the two oppositely oriented local patch parameters.
    """
    if len(patches) != 8:
        raise ValueError("exactly eight ordered half-arc patches are required")
    diagnostics = []
    for index in range(0, 8, 2):
        first, second = patches[index], patches[index + 1]
        if first.arc.arc_id != second.arc.arc_id or (first.half, second.half) != (
            "start",
            "end",
        ):
            raise ValueError("patches must be ordered as start/end halves of each arc")
        first_point = first.evaluate(0)
        second_point = second.evaluate(0)
        first_local_tangent = first.tangent(0)
        second_local_tangent = second.tangent(0)
        first_tangent = tuple(-2 * value for value in first_local_tangent)
        second_tangent = tuple(2 * value for value in second_local_tangent)
        position_residual = tuple(a - b for a, b in zip(first_point, second_point))
        tangent_residual = tuple(a - b for a, b in zip(first_tangent, second_tangent))
        diagnostics.append(
            AstroidJoinDiagnostic(
                arc_id=first.arc.arc_id,
                midpoint=first_point,
                position_residual=position_residual,
                first_half_tangent=first_tangent,
                second_half_tangent=second_tangent,
                tangent_residual=tangent_residual,
            )
        )
    return tuple(diagnostics)
