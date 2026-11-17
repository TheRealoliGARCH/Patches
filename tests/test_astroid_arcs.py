from fractions import Fraction as F

import pytest

from g9prsf.astroid import astroid_cusp_points
from g9prsf.astroid_arcs import astroid_arc_vertices, astroid_piecewise_arcs


def test_four_rational_arcs_join_at_the_four_declared_cusps():
    scale = F(3, 2)
    arcs = astroid_piecewise_arcs(scale)
    expected_vertices = (
        (-scale, F(0)),
        (F(0), -scale),
        (scale, F(0)),
        (F(0), scale),
    )
    assert astroid_arc_vertices(scale) == expected_vertices
    assert len(arcs) == 4
    assert tuple(arc.arc_id for arc in arcs) == (
        "left-to-bottom",
        "bottom-to-right",
        "right-to-top",
        "top-to-left",
    )
    for index, arc in enumerate(arcs):
        assert arc.evaluate(0) == expected_vertices[index]
        assert arc.evaluate(1) == expected_vertices[(index + 1) % 4]
        assert arc.end_cusp == arcs[(index + 1) % 4].start_cusp


@pytest.mark.parametrize("scale", [F(1), F(5, 3), F(7)])
@pytest.mark.parametrize("parameter", [F(0), F(1, 5), F(1, 2), F(4, 5), F(1)])
def test_every_arc_sample_lies_exactly_on_implicit_astroid(scale, parameter):
    for arc in astroid_piecewise_arcs(scale):
        assert arc.implicit_residual(parameter) == 0


def test_all_four_vertices_are_the_astroid_cusp_points():
    scale = F(5, 2)
    vertices = astroid_arc_vertices(scale)
    assert set(vertices) == set(astroid_cusp_points(scale))


def test_arc_evaluation_is_exact_and_parameter_is_bounded():
    arc = astroid_piecewise_arcs(2)[2]
    assert arc.evaluate(F(1, 2)) == (F(54, 125), F(128, 125))
    with pytest.raises(TypeError, match="int or Fraction"):
        arc.evaluate(0.5)
    with pytest.raises(TypeError, match="int or Fraction"):
        arc.evaluate(True)
    with pytest.raises(ValueError, match="\[0, 1\]"):
        arc.evaluate(F(3, 2))


@pytest.mark.parametrize("scale", [0, -1, F(-2, 3), 0.5, True])
def test_invalid_scales_are_rejected(scale):
    expected = TypeError if isinstance(scale, (float, bool)) else ValueError
    with pytest.raises(expected):
        astroid_piecewise_arcs(scale)


def test_denominator_is_positive_at_sampled_points_on_each_arc():
    for arc in astroid_piecewise_arcs(1):
        for parameter in (F(0), F(1, 4), F(1, 2), F(3, 4), F(1)):
            from g9prsf.astroid_arcs import _evaluate_polynomial

            assert _evaluate_polynomial(arc.denominator, parameter) > 0
