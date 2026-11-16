"""Exact assembly of general linear compatibility equations across patches.

Each equation has the form sum_i C_i a_i = rhs. The entries of C_i are
supplied in a common physical convention by the caller; this module assembles
and solves the global system without assuming equal local bases or dimensions.
"""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction
from typing import Mapping, Sequence
from .local_spaces import AffineSolution, FiniteDimensionalSpace, LinearFunctional, solve_interpolation

Q = Fraction

@dataclass(frozen=True)
class PatchBlock:
    """Identify one patch and its ordered local coefficient space."""
    patch_id: str
    space: FiniteDimensionalSpace

    def __post_init__(self) -> None:
        if not self.patch_id:
            raise ValueError("a patch block needs a nonempty identifier")

@dataclass(frozen=True)
class CompatibilityEquation:
    """One scalar linear compatibility equation involving two or more patches."""
    label: str
    terms: tuple[tuple[str, tuple[Q, ...]], ...]
    rhs: Q = Q(0)

    def __post_init__(self) -> None:
        if not self.label:
            raise ValueError("a compatibility equation needs a nonempty label")
        normalized = tuple(
            (patch_id, tuple(Q(value) for value in weights))
            for patch_id, weights in self.terms
        )
        if len(normalized) < 2:
            raise ValueError("a compatibility equation must couple at least two patches")
        patch_ids = tuple(patch_id for patch_id, _ in normalized)
        if any(not patch_id for patch_id in patch_ids):
            raise ValueError("patch identifiers in equation terms must be nonempty")
        if len(set(patch_ids)) != len(patch_ids):
            raise ValueError("a patch may appear only once in an equation")
        if any(not weights for _, weights in normalized):
            raise ValueError("each operator row must contain at least one weight")
        object.__setattr__(self, "terms", normalized)
        object.__setattr__(self, "rhs", Q(self.rhs))

@dataclass(frozen=True)
class PatchCompatibilitySystem:
    """A finite patch collection and its assembled linear compatibility system."""
    patches: tuple[PatchBlock, ...]
    equations: tuple[CompatibilityEquation, ...]

    def __post_init__(self) -> None:
        if not self.patches:
            raise ValueError("a compatibility system needs at least one patch")
        patch_ids = tuple(patch.patch_id for patch in self.patches)
        if len(set(patch_ids)) != len(patch_ids):
            raise ValueError("patch identifiers must be unique")
        labels = tuple(equation.label for equation in self.equations)
        if len(set(labels)) != len(labels):
            raise ValueError("compatibility equation labels must be unique")
        dimensions = {patch.patch_id: patch.space.dimension for patch in self.patches}
        for equation in self.equations:
            for patch_id, weights in equation.terms:
                if patch_id not in dimensions:
                    raise ValueError(f"equation {equation.label!r} references unknown patch {patch_id!r}")
                if len(weights) != dimensions[patch_id]:
                    raise ValueError(
                        f"equation {equation.label!r} has {len(weights)} weights for "
                        f"patch {patch_id!r}; expected {dimensions[patch_id]}"
                    )

    @property
    def coefficient_dimension(self) -> int:
        return sum(patch.space.dimension for patch in self.patches)

    def _column_offsets(self) -> dict[str, int]:
        offsets: dict[str, int] = {}
        offset = 0
        for patch in self.patches:
            offsets[patch.patch_id] = offset
            offset += patch.space.dimension
        return offsets

    def assemble(self) -> tuple[FiniteDimensionalSpace, tuple[LinearFunctional, ...], tuple[Q, ...]]:
        """Assemble a global exact matrix in the declared patch/basis order."""
        basis = tuple(
            f"{patch.patch_id}::{basis_label}"
            for patch in self.patches for basis_label in patch.space.basis
        )
        global_space = FiniteDimensionalSpace(basis)
        offsets = self._column_offsets()
        functionals = []
        data = []
        for equation in self.equations:
            row = [Q(0)] * self.coefficient_dimension
            for patch_id, weights in equation.terms:
                start = offsets[patch_id]
                for local_column, value in enumerate(weights):
                    row[start + local_column] = value
            functionals.append(LinearFunctional(equation.label, tuple(row)))
            data.append(equation.rhs)
        return global_space, tuple(functionals), tuple(data)

    def solve(self) -> AffineSolution:
        """Return the complete affine family satisfying all compatibility rows."""
        space, functionals, data = self.assemble()
        return solve_interpolation(space, functionals, data)

    def split_coefficients(self, coefficients: Sequence[Q]) -> dict[str, tuple[Q, ...]]:
        """Split a global coefficient vector into its patch-local blocks."""
        if len(coefficients) != self.coefficient_dimension:
            raise ValueError("global coefficient vector has the wrong dimension")
        result: dict[str, tuple[Q, ...]] = {}
        start = 0
        for patch in self.patches:
            stop = start + patch.space.dimension
            result[patch.patch_id] = tuple(Q(value) for value in coefficients[start:stop])
            start = stop
        return result

    def evaluate_equation(
        self, equation: CompatibilityEquation, coefficients: Mapping[str, Sequence[Q]]
    ) -> Q:
        """Evaluate one compatibility residual from patch-local coefficients."""
        if equation not in self.equations:
            raise ValueError("equation does not belong to this compatibility system")
        total = Q(0)
        for patch_id, weights in equation.terms:
            if patch_id not in coefficients:
                raise ValueError(f"missing coefficients for patch {patch_id!r}")
            local = coefficients[patch_id]
            if len(local) != len(weights):
                raise ValueError(f"coefficient dimension mismatch for patch {patch_id!r}")
            total += sum(weight * Q(value) for weight, value in zip(weights, local))
        return total - equation.rhs
