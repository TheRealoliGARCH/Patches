from fractions import Fraction as F

import pytest

from g9prsf.singularity_diagnostics import (
    SingularityMarker,
    astroid_cusp_marker,
    diagnose_astroid_cusp,
)


@pytest.mark.parametrize(
    ("cusp", "point", "axis", "third", "transverse"),
    [
        ("right", (F(2), F(0)), "x", F(384), F(864)),
        ("top", (F(0), F(2)), "y", F(384), F(864)),
        ("left", (F(-2), F(0)), "x", F(-384), F(864)),
        ("bottom", (F(0), F(-2)), "y", F(-384), F(864)),
    ],
)
def test_each_astroid_cusp_has_expected_exact_local_signature(
    cusp, point, axis, third, transverse
):
    report = diagnose_astroid_cusp(2, cusp)
    assert report.marker.coordinates == point
    assert report.marker.kind == "cusp"
    assert report.marker.preserve is True
    assert report.implicit_value == 0
    assert report.gradient == (0, 0)
    assert report.hessian_rank == 1
    assert report.hessian_determinant == 0
    assert report.degenerate_axis == axis
    assert report.degenerate_third_derivative == third
    assert report.transverse_second_derivative == transverse
    assert report.is_semicubical_cusp_signature


def test_marker_is_exact_and_does_not_allow_boolean_coordinates():
    marker = astroid_cusp_marker(F(3, 2), "right")
    assert marker.coordinates == (F(3, 2), F(0))
    with pytest.raises(TypeError, match="int or Fraction"):
        SingularityMarker("bad", "cusp", (True, F(0)), "astroid")


def test_marker_requires_identity_and_reference_geometry():
    with pytest.raises(ValueError, match="singularity_id"):
        SingularityMarker("", "cusp", (F(1), F(0)), "astroid")
    with pytest.raises(ValueError, match="reference_geometry"):
        SingularityMarker("c1", "cusp", (F(1), F(0)), "")


@pytest.mark.parametrize("cusp", ["north", "", None])
def test_unknown_cusp_names_are_rejected(cusp):
    with pytest.raises(ValueError, match="cusp must be one of"):
        astroid_cusp_marker(1, cusp)


@pytest.mark.parametrize("scale", [0, -1, F(-1, 2), 0.5, True])
def test_invalid_scales_are_rejected(scale):
    expected = TypeError if isinstance(scale, (float, bool)) else ValueError
    with pytest.raises(expected):
        diagnose_astroid_cusp(scale)
