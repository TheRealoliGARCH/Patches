from fractions import Fraction

import pytest

from g9prsf.cubic_eliminant import same_parameter_real_roots
from g9prsf.real_roots import RealRootInterval


def test_shared_irrational_root_is_certified_in_requested_interval():
    result = same_parameter_real_roots(
        (-2, 0, 1), (-4, 0, 2), (0,), (0,), 1, 2
    )
    assert result.status == "real_common_roots"
    assert result.common_factor == (Fraction(-2), Fraction(0), Fraction(1))
    assert len(result.roots) == 1
    assert result.roots[0].lower < Fraction(3, 2) < result.roots[0].upper


def test_common_factor_with_only_complex_roots_is_not_a_real_intersection():
    result = same_parameter_real_roots((1, 0, 1), (2, 0, 2), (0,), (0,), -2, 2)
    assert result.status == "no_real_common_root_in_interval"
    assert result.common_factor == (Fraction(1), Fraction(0), Fraction(1))
    assert result.roots == ()


def test_shared_rational_parameter_isolated_once_despite_multiplicity():
    result = same_parameter_real_roots(
        (Fraction(1, 4), Fraction(-3, 4), 0, 1),
        (Fraction(-1, 2), 1),
        (0,), (0,),
    )
    assert result.status == "real_common_roots"
    assert len(result.roots) == 1
    assert result.roots[0].lower < Fraction(1, 2) < result.roots[0].upper


def test_one_identically_zero_coordinate_uses_the_other_coordinate():
    result = same_parameter_real_roots((0,), (-1, 1), (0,), (0,))
    assert result.status == "real_common_roots"
    assert result.roots == (
        RealRootInterval(Fraction(1), Fraction(1), True),
    )


def test_identical_splines_share_every_parameter():
    result = same_parameter_real_roots((1, 2), (3, 4), (1, 2), (3, 4))
    assert result.status == "all_parameters"
    assert result.roots == ()


def test_no_common_polynomial_factor_means_no_shared_parameter():
    result = same_parameter_real_roots((1, 0, 1), (2, 0, 1), (0,), (0,), -2, 2)
    assert result.status == "no_real_common_root_in_interval"
    assert result.common_factor == (Fraction(1),)


def test_invalid_interval_is_rejected_even_for_identical_splines():
    with pytest.raises(ValueError):
        same_parameter_real_roots((1,), (2,), (1,), (2,), 1, 1)
