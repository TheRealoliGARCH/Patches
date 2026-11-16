from fractions import Fraction as F
import pytest
from g9prsf.interface_compatibility import CompatibilityEquation, PatchBlock, PatchCompatibilitySystem
from g9prsf.local_spaces import FiniteDimensionalSpace

def test_two_patch_compatibility_retains_full_affine_freedom():
    system = PatchCompatibilitySystem(
        patches=(
            PatchBlock("left", FiniteDimensionalSpace(("u0", "u1"))),
            PatchBlock("right", FiniteDimensionalSpace(("v0", "v1"))),
        ),
        equations=(CompatibilityEquation(
            "match_trace_value",
            (("left", (F(1), F(0))), ("right", (F(-1), F(0)))),
        ),),
    )
    solution = system.solve()
    assert solution.rank == 1
    assert solution.dimension == 3
    assert system.evaluate_equation(
        system.equations[0], system.split_coefficients(solution.particular)
    ) == 0
    for direction in solution.nullspace_basis:
        assert system.evaluate_equation(
            system.equations[0], system.split_coefficients(direction)
        ) == 0

def test_heterogeneous_three_patch_system_assembles_exactly():
    system = PatchCompatibilitySystem(
        patches=(
            PatchBlock("A", FiniteDimensionalSpace(("a",))),
            PatchBlock("B", FiniteDimensionalSpace(("b0", "b1"))),
            PatchBlock("C", FiniteDimensionalSpace(("c",))),
        ),
        equations=(
            CompatibilityEquation(
                "first_coupling",
                (("A", (F(2),)), ("B", (F(-1), F(0)))),
                F(1),
            ),
            CompatibilityEquation(
                "second_coupling",
                (("B", (F(0), F(1))), ("C", (F(1),))),
                F(2),
            ),
        ),
    )
    space, rows, data = system.assemble()
    assert space.dimension == 4
    assert tuple(row.weights for row in rows) == (
        (F(2), F(-1), F(0), F(0)),
        (F(0), F(0), F(1), F(1)),
    )
    assert data == (F(1), F(2))
    solution = system.solve()
    assert solution.rank == 2
    assert solution.dimension == 2
    local = system.split_coefficients(solution.particular)
    assert system.evaluate_equation(system.equations[0], local) == 0
    assert system.evaluate_equation(system.equations[1], local) == 0

def test_inconsistent_compatibility_equations_are_rejected():
    system = PatchCompatibilitySystem(
        patches=(
            PatchBlock("p", FiniteDimensionalSpace(("p0",))),
            PatchBlock("q", FiniteDimensionalSpace(("q0",))),
        ),
        equations=(
            CompatibilityEquation("p_equals_zero", (("p", (F(1),)), ("q", (F(0),))), F(0)),
            CompatibilityEquation("p_equals_one", (("p", (F(1),)), ("q", (F(0),))), F(1)),
        ),
    )
    with pytest.raises(ValueError, match="inconsistent"):
        system.solve()

def test_unknown_patch_and_wrong_operator_dimension_are_rejected():
    with pytest.raises(ValueError, match="unknown patch"):
        PatchCompatibilitySystem(
            patches=(PatchBlock("p", FiniteDimensionalSpace(("p0",))),),
            equations=(CompatibilityEquation(
                "bad", (("p", (F(1),)), ("missing", (F(1),)))
            ),),
        )
    with pytest.raises(ValueError, match="expected"):
        PatchCompatibilitySystem(
            patches=(
                PatchBlock("p", FiniteDimensionalSpace(("p0",))),
                PatchBlock("q", FiniteDimensionalSpace(("q0",))),
            ),
            equations=(CompatibilityEquation(
                "bad", (("p", (F(1), F(2))), ("q", (F(1),)))
            ),),
        )

def test_equation_requires_distinct_coupled_patches_and_unique_labels():
    with pytest.raises(ValueError, match="at least two"):
        CompatibilityEquation("local_only", (("p", (F(1),)),))
    with pytest.raises(ValueError, match="unique"):
        PatchCompatibilitySystem(
            patches=(
                PatchBlock("p", FiniteDimensionalSpace(("p0",))),
                PatchBlock("q", FiniteDimensionalSpace(("q0",))),
            ),
            equations=(
                CompatibilityEquation("same", (("p", (F(1),)), ("q", (F(-1),)))),
                CompatibilityEquation("same", (("p", (F(2),)), ("q", (F(-2),)))),
            ),
        )
