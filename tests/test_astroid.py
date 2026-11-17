from fractions import Fraction as Q

import pytest

from g9prsf.astroid import (
    astroid_cusp_points,
    astroid_implicit_derivative,
    astroid_polynomial_terms,
)


def test_expanded_implicit_polynomial_matches_compact_definition():
    x, y, a = Q(2, 3), Q(-1, 4), Q(5, 2)
    compact = (x**2 + y**2 - a**2) ** 3 + 27 * a**2 * x**2 * y**2
    expanded = sum(
        coefficient * x**i * y**j
        for (i, j), coefficient in astroid_polynomial_terms(a).items()
    )
    assert expanded == compact


@pytest.mark.parametrize("a", [Q(1), Q(3, 2), Q(7)])
def test_four_cusps_lie_on_curve_and_are_singular(a):
    for x, y in astroid_cusp_points(a):
        assert astroid_implicit_derivative(x, y, a) == 0
        assert astroid_implicit_derivative(x, y, a, 1, 0) == 0
        assert astroid_implicit_derivative(x, y, a, 0, 1) == 0


def test_cusp_hessian_has_rank_one_signature():
    a = Q(2)
    right = (a, Q(0))
    top = (Q(0), a)

    right_xx = astroid_implicit_derivative(*right, a, 2, 0)
    right_xy = astroid_implicit_derivative(*right, a, 1, 1)
    right_yy = astroid_implicit_derivative(*right, a, 0, 2)
    top_xx = astroid_implicit_derivative(*top, a, 2, 0)
    top_xy = astroid_implicit_derivative(*top, a, 1, 1)
    top_yy = astroid_implicit_derivative(*top, a, 0, 2)

    assert (right_xx, right_xy, right_yy) == (0, 0, 54 * a**4)
    assert (top_xx, top_xy, top_yy) == (54 * a**4, 0, 0)
    assert right_xx * right_yy - right_xy**2 == 0
    assert top_xx * top_yy - top_xy**2 == 0


def test_cusp_local_leading_coefficients_are_astroid_cusp_form():
    a = Q(3)
    assert astroid_implicit_derivative(a, 0, a, 3, 0) == 48 * a**3
    assert astroid_implicit_derivative(a, 0, a, 0, 2) == 54 * a**4


def test_implicit_polynomial_is_homogeneous_under_joint_scaling():
    x, y, a, scale = Q(2, 5), Q(-3, 7), Q(4, 3), Q(5, 2)
    original = astroid_implicit_derivative(x, y, a)
    transformed = astroid_implicit_derivative(scale*x, scale*y, scale*a)
    assert transformed == scale**6 * original


def test_origin_is_not_on_positive_scale_astroid():
    a = Q(3, 2)
    assert astroid_implicit_derivative(0, 0, a) == -(a**6)


@pytest.mark.parametrize("a", [0, -1, Q(-1, 2)])
def test_scale_must_be_positive(a):
    with pytest.raises(ValueError):
        astroid_polynomial_terms(a)


@pytest.mark.parametrize("value", [0.5, True])
def test_float_and_boolean_inputs_are_rejected(value):
    with pytest.raises(TypeError):
        astroid_implicit_derivative(value, 0, 1)
