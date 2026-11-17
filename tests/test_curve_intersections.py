from fractions import Fraction

import pytest

from g9prsf.curve_intersections import (
    RationalCurveIntersection,
    verify_rational_parameter_pairs,
)


def test_verifies_transverse_intersection_with_distinct_parameters():
    result = verify_rational_parameter_pairs(
        (0, 1), (0, 0, 1),
        (0, 1), (0, 2),
        [(0, 0), (Fraction(1, 2), Fraction(1, 2)), (1, 1)],
    )
    assert result == (
        RationalCurveIntersection(
            Fraction(0), Fraction(0), Fraction(0), Fraction(0),
            Fraction(2), "transverse",
        ),
    )


def test_reports_zero_cross_product_conservatively():
    result = verify_rational_parameter_pairs(
        (0, 1), (0, 0, 1),
        (0, 1), (0, 0, 1),
        [(Fraction(1, 2), Fraction(1, 2))],
    )
    assert len(result) == 1
    assert result[0].contact == "non_transverse_or_singular"
    assert result[0].tangent_cross_product == 0


def test_rejects_nonintersections_and_filters_out_of_domain_candidates():
    result = verify_rational_parameter_pairs(
        (0, 1), (0, 0, 1),
        (0, 1), (1, 1),
        [(0, 0), (2, 2), (Fraction(1, 2), Fraction(1, 2))],
    )
    assert result == ()


def test_duplicate_candidates_are_returned_once_and_sorted():
    result = verify_rational_parameter_pairs(
        (0, 1), (0, 1),
        (0, 1), (0, 1),
        [(1, 1), (0, 0), (1, 1)],
    )
    assert [(item.first_parameter, item.second_parameter) for item in result] == [
        (Fraction(0), Fraction(0)),
        (Fraction(1), Fraction(1)),
    ]


def test_rejects_degree_above_three_and_float_candidates():
    with pytest.raises(ValueError):
        verify_rational_parameter_pairs((0, 0, 0, 0, 1), (0,), (0,), (0,), [])
    with pytest.raises(TypeError):
        verify_rational_parameter_pairs((0, 1), (0,), (0,), (0,), [(0.5, 0)])


def test_invalid_intervals_are_rejected():
    with pytest.raises(ValueError):
        verify_rational_parameter_pairs((0, 1), (0,), (0, 1), (0,), [], (1, 1))
