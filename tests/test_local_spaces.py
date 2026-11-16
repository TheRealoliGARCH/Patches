from fractions import Fraction as F

import pytest

from g9prsf.local_spaces import (
    FiniteDimensionalSpace,
    LinearFunctional,
    evaluate_functional,
    solve_interpolation,
)


def cubic_hermite_system():
    space = FiniteDimensionalSpace(("1", "t", "t^2", "t^3"))
    functionals = (
        LinearFunctional("S(0)", (1, 0, 0, 0)),
        LinearFunctional("S'(0)", (0, 1, 0, 0)),
        LinearFunctional("S(1)", (1, 1, 1, 1)),
        LinearFunctional("S'(1)", (0, 1, 2, 3)),
    )
    return space, functionals


def test_cubic_hermite_example_is_unisolvent():
    space, functionals = cubic_hermite_system()
    solution = solve_interpolation(space, functionals, (2, 3, 5, 7))

    assert solution.rank == 4
    assert solution.dimension == 0
    assert solution.particular == (F(2), F(3), F(-4), F(4))
    assert tuple(
        evaluate_functional(functional, solution.particular)
        for functional in functionals
    ) == (F(2), F(3), F(5), F(7))


def test_underdetermined_system_preserves_affine_freedom():
    space = FiniteDimensionalSpace(("1", "t", "t^2"))
    functionals = (
        LinearFunctional("value at zero", (1, 0, 0)),
        LinearFunctional("slope at zero", (0, 1, 0)),
    )
    solution = solve_interpolation(space, functionals, (4, 2))

    assert solution.rank == 2
    assert solution.dimension == 1
    assert solution.particular == (F(4), F(2), F(0))
    assert solution.nullspace_basis == ((F(0), F(0), F(1)),)


def test_inconsistent_data_are_rejected():
    space = FiniteDimensionalSpace(("1", "t"))
    functionals = (
        LinearFunctional("first copy", (1, 0)),
        LinearFunctional("second copy", (1, 0)),
    )

    with pytest.raises(ValueError, match="inconsistent"):
        solve_interpolation(space, functionals, (1, 2))


def test_functional_dimension_is_validated():
    space = FiniteDimensionalSpace(("1", "t"))
    with pytest.raises(ValueError, match="expected 2"):
        space.interpolation_matrix((LinearFunctional("bad", (1,)),))


def test_basis_labels_must_be_unique():
    with pytest.raises(ValueError, match="unique"):
        FiniteDimensionalSpace(("1", "t", "t"))
