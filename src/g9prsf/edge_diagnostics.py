"""Exact polynomial-trace diagnostics for compatibility along shared edges.

Each patch supplies derivative traces as univariate polynomial coefficients
in one common edge parameter and one common physical coordinate system.
Coefficients are in ascending powers of the edge parameter.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Mapping, Sequence

Q = Fraction
MultiIndex = tuple[int, int]
Polynomial = tuple[Q, ...]


def _exact(value: int | Fraction, label: str) -> Q:
    if isinstance(value, bool) or isinstance(value, float):
        raise TypeError(f"{label} must be an int or Fraction, not {type(value).__name__}")
    try:
        return Q(value)
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        raise TypeError(f"{label} must be an int or Fraction") from exc


def _canonical_polynomial(values: Sequence[int | Fraction], label: str) -> Polynomial:
    if isinstance(values, (str, bytes)) or not isinstance(values, Sequence) or not values:
        raise ValueError(f"{label} must be a nonempty coefficient sequence")
    coefficients = [_exact(value, label) for value in values]
    while len(coefficients) > 1 and coefficients[-1] == 0:
        coefficients.pop()
    return tuple(coefficients)


def _expected_indices(max_order: int) -> set[MultiIndex]:
    return {
        (dx, total - dx)
        for total in range(max_order + 1)
        for dx in range(total + 1)
    }


def _subtract_polynomials(left: Polynomial, right: Polynomial) -> Polynomial:
    size = max(len(left), len(right))
    result = tuple(
        (left[index] if index < len(left) else Q(0))
        - (right[index] if index < len(right) else Q(0))
        for index in range(size)
    )
    return _trim(result)


def _trim(values: Polynomial) -> Polynomial:
    result = list(values)
    while len(result) > 1 and result[-1] == 0:
        result.pop()
    return tuple(result)


@dataclass(frozen=True)
class EdgeMismatch:
    """One derivative trace that differs as a polynomial along the edge."""

    derivative: MultiIndex
    order: int
    reference_patch: str
    values: tuple[tuple[str, Polynomial], ...]
    residuals: tuple[tuple[str, Polynomial], ...]


@dataclass(frozen=True)
class EdgeDiagnostic:
    """Exact polynomial compatibility report for one shared edge."""

    edge_id: str
    patch_ids: tuple[str, ...]
    max_order: int
    mismatches: tuple[EdgeMismatch, ...]

    @property
    def first_failed_order(self) -> int | None:
        """Lowest total derivative order with a nonzero trace polynomial."""
        if not self.mismatches:
            return None
        return min(item.order for item in self.mismatches)

    @property
    def highest_compatible_order(self) -> int:
        """Highest derivative order verified equal along the entire edge."""
        failed = self.first_failed_order
        return self.max_order if failed is None else failed - 1

    def is_compatible_through_order(self, order: int) -> bool:
        """Return whether every derivative trace through order agrees."""
        if isinstance(order, bool) or not isinstance(order, int):
            raise TypeError("order must be an integer")
        if not 0 <= order <= self.max_order:
            raise ValueError(f"order must lie between 0 and {self.max_order}")
        return all(item.order > order for item in self.mismatches)


def diagnose_edge(
    traces: Mapping[str, Mapping[MultiIndex, Sequence[int | Fraction]]],
    *,
    edge_id: str = "edge",
) -> EdgeDiagnostic:
    """Compare complete polynomial derivative traces along a shared edge.

    Each patch maps derivative multi-indices (dx, dy) to coefficient sequences
    for a univariate polynomial in the common edge parameter t. Coefficients
    are ordered from the constant term upward. The parameterization, direction,
    scale, and physical x/y derivative convention must be common to all patches.

    Every patch must provide the same complete triangular derivative jet
    through a common maximum total order. At least two incident patches are
    required. Equality of the canonical coefficient sequences is exact
    polynomial equality over the full edge, not equality at sampled points.
    """
    if not isinstance(edge_id, str) or not edge_id:
        raise ValueError("edge_id must be a nonempty string")
    if not isinstance(traces, Mapping) or len(traces) < 2:
        raise ValueError("at least two patch trace mappings are required")

    patch_ids = tuple(traces.keys())
    if any(not isinstance(patch_id, str) or not patch_id for patch_id in patch_ids):
        raise ValueError("patch identifiers must be nonempty strings")

    normalized: dict[str, dict[MultiIndex, Polynomial]] = {}
    common_indices: set[MultiIndex] | None = None
    for patch_id, patch_traces in traces.items():
        if not isinstance(patch_traces, Mapping) or not patch_traces:
            raise ValueError(f"traces for patch {patch_id!r} must be a nonempty mapping")
        current: dict[MultiIndex, Polynomial] = {}
        for derivative, coefficients in patch_traces.items():
            if (
                not isinstance(derivative, tuple)
                or len(derivative) != 2
                or any(
                    isinstance(index, bool) or not isinstance(index, int) or index < 0
                    for index in derivative
                )
            ):
                raise ValueError("derivative indices must be nonnegative integer pairs (dx, dy)")
            current[derivative] = _canonical_polynomial(
                coefficients, f"{patch_id} derivative {derivative}"
            )
        indices = set(current)
        if common_indices is None:
            common_indices = indices
        elif indices != common_indices:
            raise ValueError("all patches must supply the same derivative indices")
        normalized[patch_id] = current

    assert common_indices is not None
    max_order = max(dx + dy for dx, dy in common_indices)
    if common_indices != _expected_indices(max_order):
        raise ValueError("each patch must supply a complete triangular trace jet through max_order")

    ordered_indices = sorted(common_indices, key=lambda item: (sum(item), item[0], item[1]))
    reference_patch = patch_ids[0]
    mismatches: list[EdgeMismatch] = []
    for derivative in ordered_indices:
        reference = normalized[reference_patch][derivative]
        values = tuple(
            (patch_id, normalized[patch_id][derivative]) for patch_id in patch_ids
        )
        residuals = tuple(
            (patch_id, _subtract_polynomials(value, reference))
            for patch_id, value in values
        )
        if any(any(coefficient != 0 for coefficient in residual) for _, residual in residuals):
            mismatches.append(
                EdgeMismatch(
                    derivative=derivative,
                    order=sum(derivative),
                    reference_patch=reference_patch,
                    values=values,
                    residuals=residuals,
                )
            )

    return EdgeDiagnostic(
        edge_id=edge_id,
        patch_ids=patch_ids,
        max_order=max_order,
        mismatches=tuple(mismatches),
    )
