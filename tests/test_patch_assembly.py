from fractions import Fraction as F

from g9prsf.patch_assembly import (
    allocation_dimension,
    exact_rank,
    two_patch_compatibility_matrix,
)


def test_equal_unit_patches_have_twelve_independent_c2_constraints():
    matrix = two_patch_compatibility_matrix(
        (F(0), F(1), F(0), F(1)),
        (F(1), F(1), F(0), F(1)),
        F(1),
    )
    assert len(matrix) == 12
    assert len(matrix[0]) == 32
    assert exact_rank(matrix) == 12
    assert allocation_dimension(matrix) == 20


def test_unequal_widths_preserve_constraint_rank():
    matrix = two_patch_compatibility_matrix(
        (F(-2), F(3), F(0), F(2)),
        (F(1), F(5, 2), F(0), F(2)),
        F(1),
        (F(0), F(2)),
    )
    assert exact_rank(matrix) == 12
    assert allocation_dimension(matrix) == 20


def test_reflected_local_y_coordinate_is_covariant():
    ordinary = two_patch_compatibility_matrix(
        (F(0), F(1), F(0), F(1)),
        (F(1), F(1), F(0), F(1)),
        F(1),
    )
    reflected = two_patch_compatibility_matrix(
        (F(0), F(1), F(1), F(-1)),
        (F(1), F(1), F(1), F(-1)),
        F(1),
    )
    assert exact_rank(ordinary) == exact_rank(reflected) == 12
    assert allocation_dimension(ordinary) == allocation_dimension(reflected) == 20


def test_interface_must_be_a_patch_edge():
    try:
        two_patch_compatibility_matrix(
            (F(0), F(1), F(0), F(1)),
            (F(1), F(1), F(0), F(1)),
            F(1, 2),
        )
    except ValueError as exc:
        assert "edge" in str(exc)
    else:
        raise AssertionError("interior interface was silently accepted")
