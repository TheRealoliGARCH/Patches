"""Exact diagnostics for derivative-jet compatibility at shared corners.

Inputs are patch-local derivative jets already transformed into one common
physical coordinate system. The module compares exact values; it does not
perform coordinate transformations or infer the cause of a mismatch.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Mapping

Q = Fraction
MultiIndex = tuple[int, int]


def _exact(value: int | Fraction, label: str) -> Q:
    if isinstance(value, bool) or isinstance(value, float):
        raise TypeError(f"{label} must be an int or Fraction, not {type(value).__name__}")
    try:
        return Q(value)
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        raise TypeError(f"{label} must be an int or Fraction") from exc


@dataclass(frozen=True)
class CornerMismatch:
    """One derivative component that differs among incident patches."""

    derivative: MultiIndex
    order: int
    reference_patch: str
    reference_value: Q
    values: tuple[tuple[str, Q], ...]
    residuals: tuple[tuple[str, Q], ...]


@dataclass(frozen=True)
class CornerDiagnostic:
    """Exact compatibility report for all supplied jets at one shared corner."""

    corner_id: str
    patch_ids: tuple[str, ...]
    max_order: int
    mismatches: tuple[CornerMismatch, ...]

    @property
    def first_failed_order(self) -> int | None:
        """Lowest total derivative order with a nonzero compatibility residual."""
        if not self.mismatches:
            return None
        return min(item.order for item in self.mismatches)

    @property
    def highest_compatible_order(self) -> int:
        """Highest order verified compatible within the supplied jet."""
        failed = self.first_failed_order
        return self.max_order if failed is None else failed - 1

    def is_compatible_through_order(self, order: int) -> bool:
        """Return whether all derivatives through the requested order agree."""
        if isinstance(order, bool) or not isinstance(order, int):
            raise TypeError("order must be an integer")
        if not 0 <= order <= self.max_order:
            raise ValueError(f"order must lie between 0 and {self.max_order}")
        return all(item.order > order for item in self.mismatches)


def _expected_indices(max_order: int) -> set[MultiIndex]:
    return {
        (dx, total - dx)
        for total in range(max_order + 1)
        for dx in range(total + 1)
    }


def diagnose_corner(
    jets: Mapping[str, Mapping[MultiIndex, int | Fraction]],
    *,
    corner_id: str = "corner",
) -> CornerDiagnostic:
    """Compare complete derivative jets at a shared physical corner.

    Each mapping value is a derivative indexed by (dx, dy), representing
    d^(dx+dy)f / dx^dx dy^dy. Every patch must provide the same complete
    triangular jet, from (0, 0) through a common maximum total order.

    All derivatives must already be expressed in the same physical coordinate
    system. At least two incident patches are required.
    """
    if not isinstance(corner_id, str) or not corner_id:
        raise ValueError("corner_id must be a nonempty string")
    if not isinstance(jets, Mapping) or len(jets) < 2:
        raise ValueError("at least two patch jets are required")

    patch_ids = tuple(jets.keys())
    if any(not isinstance(patch_id, str) or not patch_id for patch_id in patch_ids):
        raise ValueError("patch identifiers must be nonempty strings")

    normalized: dict[str, dict[MultiIndex, Q]] = {}
    common_indices: set[MultiIndex] | None = None
    for patch_id, jet in jets.items():
        if not isinstance(jet, Mapping) or not jet:
            raise ValueError(f"jet for patch {patch_id!r} must be a nonempty mapping")
        current: dict[MultiIndex, Q] = {}
        for derivative, value in jet.items():
            if (
                not isinstance(derivative, tuple)
                or len(derivative) != 2
                or any(isinstance(index, bool) or not isinstance(index, int) or index < 0
                       for index in derivative)
            ):
                raise ValueError("derivative indices must be nonnegative integer pairs (dx, dy)")
            current[derivative] = _exact(value, f"{patch_id} derivative {derivative}")
        indices = set(current)
        if common_indices is None:
            common_indices = indices
        elif indices != common_indices:
            raise ValueError("all patches must supply the same derivative indices")
        normalized[patch_id] = current

    assert common_indices is not None
    max_order = max(dx + dy for dx, dy in common_indices)
    if common_indices != _expected_indices(max_order):
        raise ValueError("each patch must supply a complete triangular jet through max_order")

    ordered_indices = sorted(common_indices, key=lambda item: (sum(item), item[0], item[1]))
    reference_patch = patch_ids[0]
    mismatches: list[CornerMismatch] = []
    for derivative in ordered_indices:
        reference_value = normalized[reference_patch][derivative]
        values = tuple((patch_id, normalized[patch_id][derivative]) for patch_id in patch_ids)
        residuals = tuple((patch_id, value - reference_value) for patch_id, value in values)
        if any(residual != 0 for _, residual in residuals):
            mismatches.append(
                CornerMismatch(
                    derivative=derivative,
                    order=sum(derivative),
                    reference_patch=reference_patch,
                    reference_value=reference_value,
                    values=values,
                    residuals=residuals,
                )
            )

    return CornerDiagnostic(
        corner_id=corner_id,
        patch_ids=patch_ids,
        max_order=max_order,
        mismatches=tuple(mismatches),
    )
