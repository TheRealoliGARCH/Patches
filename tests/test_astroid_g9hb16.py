from fractions import Fraction as F

import pytest

from g9prsf.astroid_g9hb16 import (
    astroid_g9hb16_approximations,
    diagnose_astroid_half_arc_joins,
)
from g9prsf.astroid_arcs import astroid_piecewise_arcs


@pytest.mark.parametrize("scale", [F(1), F(5, 3), F(3)])
def test_eight_g9hb16_half_arcs_preserve_all_four_cusps(scale):
    patches = astroid_g9hb16_approximations(scale)
    assert len(patches) == 8

    for patch in patches:
        cusp_parameter = F(0) if patch.half == "start" else F(1)
        reference_cusp = patch.arc.evaluate(cusp_parameter)
        assert patch.evaluate(1) == reference_cusp
        assert patch.cusp_signature().first_derivative == (F(0), F(0))
        assert patch.cusp_signature().is_semicubical
        assert patch.cusp_signature().determinant != 0


def test_g9hb16_fields_reproduce_reference_nodes_and_are_transversely_constant():
    patches = astroid_g9hb16_approximations(F(2))
    for patch in patches:
        for u in (F(0), F(1, 2), F(1)):
            exact = patch.reference_point(u)
            for v in (F(0), F(1, 3), F(1)):
                assert patch.evaluate(u, v) == exact


def test_regular_midpoint_joins_are_c0_but_not_yet_c1_compatible():
    patches = astroid_g9hb16_approximations(1)
    diagnostics = diagnose_astroid_half_arc_joins(patches)
    assert len(diagnostics) == 4
    assert all(item.c0_compatible for item in diagnostics)
    assert all(not item.c1_compatible for item in diagnostics)
    assert all(item.tangent_residual != (F(0), F(0)) for item in diagnostics)


def test_sampled_error_is_exact_and_not_misreported_as_a_bound():
    patches = astroid_g9hb16_approximations(1)
    samples = (F(0), F(1, 4), F(1, 2), F(3, 4), F(1))
    for patch in patches:
        error = patch.sampled_max_error(samples)
        assert isinstance(error, F)
        assert error >= 0
        assert patch.coordinate_error(0) == (F(0), F(0))
        assert patch.coordinate_error(F(1, 2)) == (F(0), F(0))
        assert patch.coordinate_error(1) == (F(0), F(0))


def test_exact_astroid_arc_tangent_vanishes_at_each_cusp():
    for arc in astroid_piecewise_arcs(F(7, 3)):
        assert arc.tangent(0) == (F(0), F(0))
        assert arc.tangent(1) == (F(0), F(0))


def test_join_diagnostic_rejects_wrong_patch_count_and_order():
    patches = astroid_g9hb16_approximations(1)
    with pytest.raises(ValueError, match="eight ordered"):
        diagnose_astroid_half_arc_joins(patches[:-1])
    with pytest.raises(ValueError, match="ordered"):
        diagnose_astroid_half_arc_joins((patches[1], patches[0], *patches[2:]))


@pytest.mark.parametrize("parameter", [-1, F(3, 2), 0.5, True])
def test_patch_evaluation_rejects_invalid_parameters(parameter):
    patch = astroid_g9hb16_approximations(1)[0]
    expected = TypeError if isinstance(parameter, (float, bool)) else ValueError
    with pytest.raises(expected):
        patch.evaluate(parameter)


def test_sampled_error_requires_at_least_one_sample():
    patch = astroid_g9hb16_approximations(1)[0]
    with pytest.raises(ValueError, match="at least one"):
        patch.sampled_max_error(())


from g9prsf.astroid_g9hb16 import astroid_g9hb16_c1_approximations


@pytest.mark.parametrize("scale", [F(1), F(5, 3), F(7, 2)])
def test_c1_refit_makes_all_regular_midpoint_joins_exactly_compatible(scale):
    patches = astroid_g9hb16_c1_approximations(scale)
    diagnostics = diagnose_astroid_half_arc_joins(patches)
    assert len(diagnostics) == 4
    assert all(item.c0_compatible and item.c1_compatible for item in diagnostics)
    assert all(item.tangent_residual == (F(0), F(0)) for item in diagnostics)

    arcs = astroid_piecewise_arcs(scale)
    for diagnostic, arc in zip(diagnostics, arcs):
        assert diagnostic.first_half_tangent == arc.tangent(F(1, 2))
        assert diagnostic.second_half_tangent == arc.tangent(F(1, 2))


@pytest.mark.parametrize("scale", [F(1), F(5, 3), F(3)])
def test_c1_refit_preserves_all_cusp_signatures_and_endpoint_positions(scale):
    patches = astroid_g9hb16_c1_approximations(scale)
    assert len(patches) == 8
    for patch in patches:
        cusp_parameter = F(0) if patch.half == "start" else F(1)
        assert patch.evaluate(0) == patch.arc.evaluate(F(1, 2))
        assert patch.evaluate(1) == patch.arc.evaluate(cusp_parameter)
        signature = patch.cusp_signature()
        assert signature.first_derivative == (F(0), F(0))
        assert signature.is_semicubical
        assert signature.determinant != 0


def test_c1_refit_adjusts_interior_geometric_sample_and_reports_exact_error():
    patches = astroid_g9hb16_c1_approximations(1)
    assert any(
        patch.coordinate_error(F(1, 2)) != (F(0), F(0))
        for patch in patches
    )
    samples = (F(0), F(1, 4), F(1, 2), F(3, 4), F(1))
    for patch in patches:
        error = patch.sampled_max_error(samples)
        assert isinstance(error, F)
        assert error >= 0
        assert patch.coordinate_error(0) == (F(0), F(0))
        assert patch.coordinate_error(1) == (F(0), F(0))


def test_c1_refit_is_transversely_constant():
    for patch in astroid_g9hb16_c1_approximations(F(2)):
        for u in (F(0), F(1, 3), F(1)):
            reference = patch.evaluate(u, F(0))
            assert patch.evaluate(u, F(1, 2)) == reference
            assert patch.evaluate(u, F(1)) == reference
