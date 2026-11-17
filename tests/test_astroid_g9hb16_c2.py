from fractions import Fraction as F

import pytest

from g9prsf.astroid_g9hb16_c2 import (
    astroid_g9hb16_c2_approximations,
    diagnose_astroid_c2_joins,
)
from g9prsf.astroid_arcs import astroid_piecewise_arcs


@pytest.mark.parametrize("scale", [F(1), F(5, 3), F(7, 2)])
def test_all_twelve_regular_joins_are_exactly_c2_compatible(scale):
    patches = astroid_g9hb16_c2_approximations(scale)
    diagnostics = diagnose_astroid_c2_joins(patches)

    assert len(patches) == 16
    assert len(diagnostics) == 12
    assert all(item.c0_compatible for item in diagnostics)
    assert all(item.c1_compatible for item in diagnostics)
    assert all(item.c2_compatible for item in diagnostics)
    assert all(item.position_residual == (F(0), F(0)) for item in diagnostics)
    assert all(
        item.first_derivative_residual == (F(0), F(0))
        for item in diagnostics
    )
    assert all(
        item.second_derivative_residual == (F(0), F(0))
        for item in diagnostics
    )


@pytest.mark.parametrize("scale", [F(1), F(5, 3), F(3)])
def test_midpoint_positions_and_exact_reference_tangents_are_retained(scale):
    patches = astroid_g9hb16_c2_approximations(scale)
    arcs = astroid_piecewise_arcs(scale)

    for arc_index, arc in enumerate(arcs):
        group = patches[4 * arc_index : 4 * (arc_index + 1)]
        left_midpoint = group[1].evaluate(1)
        right_midpoint = group[2].evaluate(0)
        assert left_midpoint == arc.evaluate(F(1, 2))
        assert right_midpoint == arc.evaluate(F(1, 2))
        assert group[1].derivative(1, 1) == arc.tangent(F(1, 2))
        assert group[2].derivative(0, 1) == arc.tangent(F(1, 2))


@pytest.mark.parametrize("scale", [F(1), F(5, 3), F(3)])
def test_all_eight_cusp_endpoints_and_semicubical_signatures_survive(scale):
    patches = astroid_g9hb16_c2_approximations(scale)
    cusp_patches = (patches[index] for index in (0, 3, 4, 7, 8, 11, 12, 15))

    for patch in cusp_patches:
        signature = patch.cusp_signature()
        assert patch.cusp is not None
        assert signature.first_derivative == (F(0), F(0))
        assert signature.is_semicubical
        assert signature.determinant != 0

    for arc_index, arc in enumerate(astroid_piecewise_arcs(scale)):
        first = patches[4 * arc_index]
        last = patches[4 * arc_index + 3]
        assert first.evaluate(0) == arc.evaluate(0)
        assert last.evaluate(1) == arc.evaluate(1)


def test_quarter_point_adjustments_preserve_c2_and_midpoint_tangent():
    patches = astroid_g9hb16_c2_approximations(1)
    arcs = astroid_piecewise_arcs(1)

    for arc_index, arc in enumerate(arcs):
        group = patches[4 * arc_index : 4 * (arc_index + 1)]
        first_quarter = group[0].evaluate(1)
        third_quarter = group[3].evaluate(0)
        assert first_quarter != arc.evaluate(F(1, 4))
        assert third_quarter != arc.evaluate(F(3, 4))
        assert group[1].derivative(1, 1) == arc.tangent(F(1, 2))
        assert group[2].derivative(0, 1) == arc.tangent(F(1, 2))


def test_c2_segments_are_transversely_constant_and_exact_rational():
    for patch in astroid_g9hb16_c2_approximations(F(2)):
        for u in (F(0), F(1, 3), F(1, 2), F(1)):
            reference = patch.evaluate(u, 0)
            assert patch.evaluate(u, F(1, 2)) == reference
            assert patch.evaluate(u, 1) == reference
            assert all(isinstance(value, F) for value in reference)


def test_c2_sampled_error_is_exact_and_preserved_knots_are_interpolated():
    patches = astroid_g9hb16_c2_approximations(1)
    samples = (F(0), F(1, 4), F(1, 2), F(3, 4), F(1))

    for patch in patches:
        error = patch.sampled_max_error(samples)
        assert isinstance(error, F)
        assert error >= 0

    for arc_index in range(4):
        group = patches[4 * arc_index : 4 * (arc_index + 1)]
        for patch, parameter in (
            (group[0], 0),
            (group[1], 1),
            (group[2], 0),
            (group[3], 1),
        ):
            assert patch.coordinate_error(parameter) == (F(0), F(0))


def test_c2_diagnostic_rejects_wrong_count_and_order():
    patches = astroid_g9hb16_c2_approximations(1)
    with pytest.raises(ValueError, match="16 ordered"):
        diagnose_astroid_c2_joins(patches[:-1])
    with pytest.raises(ValueError, match="ordered"):
        diagnose_astroid_c2_joins((patches[1], patches[0], *patches[2:]))


@pytest.mark.parametrize("parameter", [-1, F(3, 2), 0.5, True])
def test_c2_segment_evaluation_rejects_invalid_parameters(parameter):
    patch = astroid_g9hb16_c2_approximations(1)[0]
    expected = TypeError if isinstance(parameter, (float, bool)) else ValueError
    with pytest.raises(expected):
        patch.evaluate(parameter)


def test_c2_sampled_error_requires_at_least_one_sample():
    patch = astroid_g9hb16_c2_approximations(1)[0]
    with pytest.raises(ValueError, match="at least one"):
        patch.sampled_max_error(())


def test_c2_approximation_scales_homogeneously():
    unit = astroid_g9hb16_c2_approximations(1)
    scaled = astroid_g9hb16_c2_approximations(F(7, 3))
    for unit_patch, scaled_patch in zip(unit, scaled):
        for parameter in (F(0), F(1, 3), F(1, 2), F(1)):
            x, y = unit_patch.evaluate(parameter)
            assert scaled_patch.evaluate(parameter) == (
                F(7, 3) * x,
                F(7, 3) * y,
            )
