from fractions import Fraction

import pytest

from g9prsf.cubic_eliminant import (
    polynomial_resultant,
    same_parameter_cubic_eliminant,
)


def test_two_cubic_coordinate_differences_share_a_rational_parameter():
    # P(t)=(t-2)(t^2+1), Q(t)=(t-2)(t^2+3).
    result = same_parameter_cubic_eliminant(
        (-2, 1, -2, 1),
        (-6, 3, -2, 1),
        (0, 0, 0, 0),
        (0, 0, 0, 0),
    )
    assert result.x_difference == (Fraction(-2), Fraction(1), Fraction(-2), Fraction(1))
    assert result.y_difference == (Fraction(-6), Fraction(3), Fraction(-2), Fraction(1))
    assert result.resultant == 0
    assert result.status == "common_root"


def test_nonzero_resultant_rules_out_a_common_complex_parameter():
    result = same_parameter_cubic_eliminant(
        (-2, 0, 0, 1),  # t^3 - 2
        (-3, 0, 0, 1),  # t^3 - 3
        (0, 0, 0, 0),
        (0, 0, 0, 0),
    )
    assert result.resultant != 0
    assert result.status == "no_common_root"


def test_zero_resultant_does_not_certify_a_real_parameter():
    # Both differences are t^2+1: their common roots are i and -i.
    result = same_parameter_cubic_eliminant(
        (1, 0, 1, 0),
        (1, 0, 1, 0),
        (0, 0, 0, 0),
        (0, 0, 0, 0),
    )
    assert result.resultant == 0
    assert result.status == "common_root"


def test_resultant_trims_degree_and_avoids_roots_at_infinity():
    assert polynomial_resultant((1, 0, 1, 0), (1, 0, 1)) == 0
    assert polynomial_resultant((1, 0, 1), (2, 0, 1)) == 1


def test_resultant_handles_constant_and_zero_polynomial_cases():
    assert polynomial_resultant((0,), (1, 2)) == 0
    assert polynomial_resultant((0,), (7,)) == 1
    assert polynomial_resultant((0,), (0,)) == 0
    assert polynomial_resultant((3,), (7,)) == 1


def test_identical_splines_share_every_parameter():
    result = same_parameter_cubic_eliminant(
        (1, 2, 3, 4), (5, 6, 7, 8), (1, 2, 3, 4), (5, 6, 7, 8)
    )
    assert result.status == "all_parameters"
    assert result.resultant == 0
    assert result.x_difference == ()
    assert result.y_difference == ()


def test_fraction_coefficients_remain_exact():
    result = same_parameter_cubic_eliminant(
        (Fraction(-1, 3), 1), (Fraction(-2, 5), 1), (0,), (0,)
    )
    assert result.resultant == Fraction(-1, 15)


@pytest.mark.parametrize("coefficients", [(1.0, 2), (True, 2)])
def test_float_and_boolean_coefficients_are_rejected(coefficients):
    with pytest.raises(TypeError):
        polynomial_resultant(coefficients, (1, 2))


def test_empty_coefficient_sequence_is_rejected():
    with pytest.raises(ValueError):
        polynomial_resultant((), (1, 2))


def test_matches_sympy_for_deterministic_degree_combinations():
    sympy = pytest.importorskip("sympy")
    t = sympy.symbols("t")
    cases = [
        ((1, 2, 3, 4), (2, -1, 0, 1)),
        ((-3, 0, 2), (5, 1, -2, 3)),
        ((2, 0, 0, 1), (-1, 4)),
        ((Fraction(1, 2), 1), (Fraction(2, 3), -1, 1)),
        ((7,), (2, 3, 4)),
    ]
    for first, second in cases:
        def expression(coefficients):
            return sum(
                sympy.Rational(value.numerator, value.denominator) * t**index
                if isinstance(value, Fraction)
                else value * t**index
                for index, value in enumerate(coefficients)
            )

        expected = sympy.resultant(expression(first), expression(second), t)
        actual = polynomial_resultant(first, second)
        assert actual == Fraction(int(expected.p), int(expected.q))
