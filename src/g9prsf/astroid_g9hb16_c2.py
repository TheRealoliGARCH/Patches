"""C2-constrained, subdivided G9-HB16 astroid spline approximations.

Each exact cusp-to-cusp astroid arc is represented by four cubic Hermite
segments. The spline is clamped with zero velocity at both cusps, is C2 at
all three regular subdivision joins, and matches the exact reference tangent
at the central join. Quarter-point positions are adjusted by the unique
minimum-Euclidean-displacement projection subject to that tangent constraint.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Sequence

from .astroid_arcs import AstroidArc, astroid_piecewise_arcs
from .astroid_g9hb16 import AstroidCuspSignature
from .hermite_bicubic import GEOMETRIC_NODES, evaluate_derivative, interpolate

Q = Fraction
KNOTS = (Q(0), Q(1, 4), Q(1, 2), Q(3, 4), Q(1))
H = Q(1, 4)


def _solve_exact(
    matrix: Sequence[Sequence[Q]], rhs: Sequence[Q]
) -> tuple[Q, ...]:
    """Solve a nonsingular square system using exact Gauss-Jordan elimination."""
    n = len(matrix)
    if n == 0 or len(rhs) != n or any(len(row) != n for row in matrix):
        raise ValueError("expected a nonempty square system")
    augmented = [
        [Q(value) for value in row] + [Q(rhs[index])]
        for index, row in enumerate(matrix)
    ]
    for column in range(n):
        pivot = next(
            (row for row in range(column, n) if augmented[row][column]), None
        )
        if pivot is None:
            raise ValueError("spline system is singular")
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        divisor = augmented[column][column]
        augmented[column] = [value / divisor for value in augmented[column]]
        for row in range(n):
            if row == column:
                continue
            factor = augmented[row][column]
            if factor:
                augmented[row] = [
                    augmented[row][index] - factor * augmented[column][index]
                    for index in range(n + 1)
                ]
    return tuple(augmented[index][-1] for index in range(n))


def _clamped_cubic_spline(
    values: Sequence[Q],
) -> tuple[tuple[Q, Q, Q, Q], ...]:
    """Return four local-u cubic coefficient tuples for five equally spaced knots.

    The endpoint derivatives with respect to the global arc parameter are zero.
    Coefficients are in ascending powers of local u in each interval.
    """
    if len(values) != 5:
        raise ValueError("exactly five knot values are required")
    y = tuple(map(Q, values))
    h = H
    matrix = [[Q(0) for _ in range(5)] for _ in range(5)]
    rhs = [Q(0) for _ in range(5)]

    # Clamped left endpoint: 2 h M_0 + h M_1 = 6 (secant_0 - 0).
    matrix[0][0], matrix[0][1] = 2 * h, h
    rhs[0] = 6 * (y[1] - y[0]) / h

    # Interior C2 spline equations.
    for index in range(1, 4):
        matrix[index][index - 1] = h
        matrix[index][index] = 4 * h
        matrix[index][index + 1] = h
        rhs[index] = 6 * (
            (y[index + 1] - y[index]) / h
            - (y[index] - y[index - 1]) / h
        )

    # Clamped right endpoint: h M_3 + 2 h M_4 = -6 secant_3.
    matrix[4][3], matrix[4][4] = h, 2 * h
    rhs[4] = -6 * (y[4] - y[3]) / h
    second_derivatives = _solve_exact(matrix, rhs)

    segments = []
    for index in range(4):
        left, right = y[index], y[index + 1]
        m_left, m_right = second_derivatives[index : index + 2]
        # Cubic spline in local u, with global interval length h.
        segments.append(
            (
                left,
                right - left + h * h * (-2 * m_left - m_right) / 6,
                h * h * m_left / 2,
                h * h * (-m_left + m_right) / 6,
            )
        )
    return tuple(segments)


def _poly_value(coefficients: Sequence[Q], parameter: Q) -> Q:
    result = Q(0)
    for coefficient in reversed(coefficients):
        result = result * parameter + coefficient
    return result


def _poly_derivative(
    coefficients: Sequence[Q], parameter: Q, order: int
) -> Q:
    if order == 0:
        return _poly_value(coefficients, parameter)
    if order == 1:
        return (
            coefficients[1]
            + 2 * coefficients[2] * parameter
            + 3 * coefficients[3] * parameter**2
        )
    if order == 2:
        return 2 * coefficients[2] + 6 * coefficients[3] * parameter
    if order == 3:
        return 6 * coefficients[3]
    return Q(0)


def _central_global_derivative(values: Sequence[Q]) -> Q:
    """Return the clamped spline's derivative at s=1/2."""
    segments = _clamped_cubic_spline(values)
    return _poly_derivative(segments[1], Q(1), 1) / H


def _reference_derivative(arc: AstroidArc, parameter: Q, coordinate: int) -> Q:
    numerator = (arc.x_numerator, arc.y_numerator)[coordinate]
    denominator = arc.denominator

    def derivative(coefficients: Sequence[int]) -> tuple[int, ...]:
        return tuple(index * coefficients[index] for index in range(1, len(coefficients)))

    n_value = _poly_value(numerator, parameter)
    d_value = _poly_value(denominator, parameter)
    n_derivative = _poly_value(derivative(numerator), parameter)
    d_derivative = _poly_value(derivative(denominator), parameter)
    return arc.scale * (n_derivative * d_value - n_value * d_derivative) / d_value**2


def _minimum_displacement_values(
    arc: AstroidArc, coordinate: int
) -> tuple[Q, ...]:
    """Adjust quarter knots minimally while fixing cusp/midpoint values and tangent.

    Among all pairs (q_1, q_3) satisfying the exact central-tangent constraint,
    this returns the unique minimizer of
        (q_1 - q_1_reference)^2 + (q_3 - q_3_reference)^2.
    """
    reference = tuple(arc.evaluate(parameter)[coordinate] for parameter in KNOTS)
    baseline = (reference[0], Q(0), reference[2], Q(0), reference[4])
    base_derivative = _central_global_derivative(baseline)

    first_basis = (baseline[0], Q(1), baseline[2], baseline[3], baseline[4])
    third_basis = (baseline[0], baseline[1], baseline[2], Q(1), baseline[4])
    first_effect = _central_global_derivative(first_basis) - base_derivative
    third_effect = _central_global_derivative(third_basis) - base_derivative

    target = _reference_derivative(arc, Q(1, 2), coordinate)
    residual = (
        target
        - base_derivative
        - first_effect * reference[1]
        - third_effect * reference[3]
    )
    denominator = first_effect**2 + third_effect**2
    if denominator == 0:
        raise ArithmeticError("central tangent is insensitive to quarter-knot values")
    multiplier = residual / denominator
    adjusted_first = reference[1] + multiplier * first_effect
    adjusted_third = reference[3] + multiplier * third_effect
    return (
        reference[0],
        adjusted_first,
        reference[2],
        adjusted_third,
        reference[4],
    )


def _g9hb16_coefficients(
    polynomial: Sequence[Q],
) -> tuple[Q, ...]:
    """Encode one local cubic as a v-constant G9-HB16 bicubic patch."""
    values_by_u = {
        Q(0): _poly_value(polynomial, Q(0)),
        Q(1, 2): _poly_value(polynomial, Q(1, 2)),
        Q(1): _poly_value(polynomial, Q(1)),
    }
    values = tuple(values_by_u[u] for u, _v in GEOMETRIC_NODES)
    right_derivative = _poly_derivative(polynomial, Q(1), 1)
    derivatives = (
        right_derivative,
        Q(0),
        Q(0),
        Q(0),
        Q(0),
        Q(0),
        right_derivative,
    )
    return interpolate(values, derivatives)


@dataclass(frozen=True)
class AstroidC2SegmentPatch:
    """One exact G9-HB16 patch representing a local cubic spline segment."""

    arc: AstroidArc
    segment_index: int
    x_coefficients: tuple[Q, ...]
    y_coefficients: tuple[Q, ...]

    def __post_init__(self) -> None:
        if self.segment_index not in range(4):
            raise ValueError("segment_index must be one of 0, 1, 2, 3")
        if len(self.x_coefficients) != 16 or len(self.y_coefficients) != 16:
            raise ValueError("each coordinate patch must contain 16 bicubic coefficients")

    @property
    def parameter_start(self) -> Q:
        return KNOTS[self.segment_index]

    @property
    def parameter_end(self) -> Q:
        return KNOTS[self.segment_index + 1]

    @property
    def cusp(self) -> str | None:
        if self.segment_index == 0:
            return self.arc.start_cusp
        if self.segment_index == 3:
            return self.arc.end_cusp
        return None

    def _exact_local(self, parameter: int | Fraction, label: str) -> Q:
        if isinstance(parameter, (float, bool)):
            raise TypeError(f"{label} must be an int or Fraction")
        try:
            value = Q(parameter)
        except (TypeError, ValueError, ZeroDivisionError) as exc:
            raise TypeError(f"{label} must be an int or Fraction") from exc
        if not 0 <= value <= 1:
            raise ValueError(f"{label} must lie in [0, 1]")
        return value

    def evaluate(
        self, parameter: int | Fraction, transverse: int | Fraction = 0
    ) -> tuple[Q, Q]:
        u = self._exact_local(parameter, "parameter")
        v = self._exact_local(transverse, "transverse")
        return (
            evaluate_derivative(self.x_coefficients, u, v),
            evaluate_derivative(self.y_coefficients, u, v),
        )

    def derivative(
        self, parameter: int | Fraction, order: int = 1
    ) -> tuple[Q, Q]:
        """Return the order-th derivative with respect to global arc parameter s."""
        u = self._exact_local(parameter, "parameter")
        if isinstance(order, bool) or not isinstance(order, int) or order < 0:
            raise ValueError("order must be a nonnegative integer")
        scale = H**order
        return tuple(
            evaluate_derivative(coefficients, u, Q(0), order, 0) / scale
            for coefficients in (self.x_coefficients, self.y_coefficients)
        )

    def reference_point(self, parameter: int | Fraction) -> tuple[Q, Q]:
        u = self._exact_local(parameter, "parameter")
        s = self.parameter_start + H * u
        return self.arc.evaluate(s)

    def coordinate_error(self, parameter: int | Fraction) -> tuple[Q, Q]:
        approximate = self.evaluate(parameter)
        reference = self.reference_point(parameter)
        return approximate[0] - reference[0], approximate[1] - reference[1]

    def sampled_max_error(self, parameters: Sequence[int | Fraction]) -> Q:
        if not parameters:
            raise ValueError("at least one sample parameter is required")
        return max(
            max(abs(dx), abs(dy))
            for dx, dy in (self.coordinate_error(parameter) for parameter in parameters)
        )

    def cusp_signature(self) -> AstroidCuspSignature:
        """Return the endpoint jet; only the two cusp-adjacent segments qualify."""
        if self.segment_index == 0:
            parameter, cusp = Q(0), self.arc.start_cusp
        elif self.segment_index == 3:
            parameter, cusp = Q(1), self.arc.end_cusp
        else:
            raise ValueError("only cusp-adjacent segments have a cusp signature")
        first = self.derivative(parameter, 1)
        second = self.derivative(parameter, 2)
        third = self.derivative(parameter, 3)
        determinant = second[0] * third[1] - second[1] * third[0]
        return AstroidCuspSignature(cusp, first, second, third, determinant)


@dataclass(frozen=True)
class AstroidC2JoinDiagnostic:
    """Exact C0/C1/C2 residuals at one regular spline join."""

    arc_id: str
    knot: Q
    position_residual: tuple[Q, Q]
    first_derivative_residual: tuple[Q, Q]
    second_derivative_residual: tuple[Q, Q]

    @property
    def c0_compatible(self) -> bool:
        return self.position_residual == (Q(0), Q(0))

    @property
    def c1_compatible(self) -> bool:
        return self.c0_compatible and self.first_derivative_residual == (Q(0), Q(0))

    @property
    def c2_compatible(self) -> bool:
        return self.c1_compatible and self.second_derivative_residual == (Q(0), Q(0))


def astroid_g9hb16_c2_approximations(
    scale: int | Fraction,
) -> tuple[AstroidC2SegmentPatch, ...]:
    """Build 16 exact G9-HB16 segments with C2 joins and preserved cusp signatures.

    Each arc is a four-segment clamped cubic spline. Cusp and midpoint
    positions remain exact. The midpoint tangent equals the exact reference
    tangent. Quarter-knot positions are the minimum-Euclidean-displacement
    adjustment needed to satisfy that tangent constraint while maintaining
    C2 continuity throughout the spline.
    """
    patches = []
    for arc in astroid_piecewise_arcs(scale):
        x_values = _minimum_displacement_values(arc, 0)
        y_values = _minimum_displacement_values(arc, 1)
        x_segments = _clamped_cubic_spline(x_values)
        y_segments = _clamped_cubic_spline(y_values)
        for index, (x_polynomial, y_polynomial) in enumerate(
            zip(x_segments, y_segments)
        ):
            patches.append(
                AstroidC2SegmentPatch(
                    arc=arc,
                    segment_index=index,
                    x_coefficients=_g9hb16_coefficients(x_polynomial),
                    y_coefficients=_g9hb16_coefficients(y_polynomial),
                )
            )
    return tuple(patches)


def diagnose_astroid_c2_joins(
    patches: Sequence[AstroidC2SegmentPatch],
) -> tuple[AstroidC2JoinDiagnostic, ...]:
    """Compare global-coordinate derivatives through order two at all 12 joins."""
    if len(patches) != 16:
        raise ValueError("exactly 16 ordered astroid spline segments are required")
    diagnostics = []
    for arc_index in range(4):
        group = patches[4 * arc_index : 4 * (arc_index + 1)]
        if any(
            segment.arc.arc_id != group[0].arc.arc_id
            or segment.segment_index != index
            for index, segment in enumerate(group)
        ):
            raise ValueError("segments must be ordered by arc and segment index")
        for index in range(3):
            left, right = group[index], group[index + 1]
            left_value = left.evaluate(1)
            right_value = right.evaluate(0)
            residuals = []
            for order in (1, 2):
                left_derivative = left.derivative(1, order)
                right_derivative = right.derivative(0, order)
                residuals.append(
                    tuple(a - b for a, b in zip(left_derivative, right_derivative))
                )
            diagnostics.append(
                AstroidC2JoinDiagnostic(
                    arc_id=left.arc.arc_id,
                    knot=left.parameter_end,
                    position_residual=tuple(
                        a - b for a, b in zip(left_value, right_value)
                    ),
                    first_derivative_residual=residuals[0],
                    second_derivative_residual=residuals[1],
                )
            )
    return tuple(diagnostics)
