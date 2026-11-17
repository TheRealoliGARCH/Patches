"""Cusp-aware singularity markers and exact astroid cusp diagnostics.

Markers declare intrinsic geometric singularities that a patch workflow must
preserve. They do not relax compatibility requirements on regular interfaces.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction

from .astroid import astroid_cusp_points, astroid_implicit_derivative

Q = Fraction
CuspName = str

_CUSP_NAMES = ("right", "top", "left", "bottom")


def _exact(value: int | Fraction, label: str) -> Q:
    if isinstance(value, bool) or isinstance(value, float):
        raise TypeError(f"{label} must be an int or Fraction")
    try:
        return Q(value)
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        raise TypeError(f"{label} must be an int or Fraction") from exc


@dataclass(frozen=True)
class SingularityMarker:
    """Explicit metadata for an intrinsic singular point in a patch network.

    Coordinates are exact and expressed in the network's declared physical
    coordinate system. A marker records expected geometry; it is not a
    continuity exemption for any incident edge or patch field.
    """

    singularity_id: str
    kind: str
    coordinates: tuple[Q, ...]
    reference_geometry: str
    preserve: bool = True

    def __post_init__(self) -> None:
        if not isinstance(self.singularity_id, str) or not self.singularity_id:
            raise ValueError("singularity_id must be a nonempty string")
        if not isinstance(self.kind, str) or not self.kind:
            raise ValueError("kind must be a nonempty string")
        if not isinstance(self.reference_geometry, str) or not self.reference_geometry:
            raise ValueError("reference_geometry must be a nonempty string")
        if not isinstance(self.preserve, bool):
            raise TypeError("preserve must be a boolean")
        if not isinstance(self.coordinates, tuple) or not self.coordinates:
            raise ValueError("coordinates must be a nonempty tuple")
        exact_coordinates = tuple(
            _exact(value, f"coordinate {index}")
            for index, value in enumerate(self.coordinates)
        )
        object.__setattr__(self, "coordinates", exact_coordinates)


@dataclass(frozen=True)
class AstroidCuspDiagnostic:
    """Exact local singularity report for one of the four astroid cusps."""

    marker: SingularityMarker
    implicit_value: Q
    gradient: tuple[Q, Q]
    hessian: tuple[tuple[Q, Q], tuple[Q, Q]]
    hessian_determinant: Q
    hessian_rank: int
    degenerate_axis: str
    degenerate_third_derivative: Q
    transverse_second_derivative: Q

    @property
    def is_semicubical_cusp_signature(self) -> bool:
        """Whether the exact local derivative signature is the expected cusp."""
        return (
            self.implicit_value == 0
            and self.gradient == (0, 0)
            and self.hessian_rank == 1
            and self.hessian_determinant == 0
            and self.degenerate_third_derivative != 0
            and self.transverse_second_derivative != 0
        )


def astroid_cusp_marker(
    a: int | Fraction,
    cusp: CuspName = "right",
) -> SingularityMarker:
    """Create a preservation marker for a named exact astroid cusp."""
    scale = _exact(a, "a")
    if scale <= 0:
        raise ValueError("a must be strictly positive")
    if cusp not in _CUSP_NAMES:
        raise ValueError(f"cusp must be one of {_CUSP_NAMES}")
    point = astroid_cusp_points(scale)[_CUSP_NAMES.index(cusp)]
    return SingularityMarker(
        singularity_id=f"astroid-{cusp}-cusp",
        kind="cusp",
        coordinates=point,
        reference_geometry="astroid",
        preserve=True,
    )


def diagnose_astroid_cusp(
    a: int | Fraction,
    cusp: CuspName = "right",
) -> AstroidCuspDiagnostic:
    """Verify the exact implicit-derivative signature at a named astroid cusp.

    The degenerate axis is the axis along which the first nonzero pure
    derivative is third order. The transverse direction has a nonzero
    second derivative. This distinguishes the intrinsic cusp from an
    accidental patch-interface mismatch.
    """
    marker = astroid_cusp_marker(a, cusp)
    x, y = marker.coordinates
    value = astroid_implicit_derivative(x, y, a)
    gradient = (
        astroid_implicit_derivative(x, y, a, 1, 0),
        astroid_implicit_derivative(x, y, a, 0, 1),
    )
    hessian = (
        (
            astroid_implicit_derivative(x, y, a, 2, 0),
            astroid_implicit_derivative(x, y, a, 1, 1),
        ),
        (
            astroid_implicit_derivative(x, y, a, 1, 1),
            astroid_implicit_derivative(x, y, a, 0, 2),
        ),
    )
    determinant = hessian[0][0] * hessian[1][1] - hessian[0][1] ** 2
    rank = 0 if all(entry == 0 for row in hessian for entry in row) else (
        1 if determinant == 0 else 2
    )

    if cusp in ("right", "left"):
        degenerate_axis = "x"
        third = astroid_implicit_derivative(x, y, a, 3, 0)
        transverse = astroid_implicit_derivative(x, y, a, 0, 2)
    else:
        degenerate_axis = "y"
        third = astroid_implicit_derivative(x, y, a, 0, 3)
        transverse = astroid_implicit_derivative(x, y, a, 2, 0)

    return AstroidCuspDiagnostic(
        marker=marker,
        implicit_value=value,
        gradient=gradient,
        hessian=hessian,
        hessian_determinant=determinant,
        hessian_rank=rank,
        degenerate_axis=degenerate_axis,
        degenerate_third_derivative=third,
        transverse_second_derivative=transverse,
    )
