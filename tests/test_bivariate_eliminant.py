from fractions import Fraction

import pytest

from g9prsf.bivariate_eliminant import independent_parameter_eliminant
from g9prsf.real_roots import RealRootInterval


def test_eliminates_second_parameter_and_isolates_real_projection_roots():
    # Equations t-s=0 and t^2-2s=0 imply t(t-2)=0.
    result = independent_parameter_eliminant(
        ((0, 1), (-1,)),
        ((0, 0, 1), (-2,)),
        (0, 1),
    )
    assert result.resultant == (Fraction(0), Fraction(2), Fraction(-1))
    assert result.status == "real_projection_roots"
    assert result.projection_roots == (
        RealRootInterval(Fraction(0), Fraction(0), True),
    )


def test_projection_root_can_correspond_only_to_complex_second_parameter():
    # t=0 and s^2+1=0: resultant t^2, but no real s exists.
    result = independent_parameter_eliminant(
        ((0, 1),),
        ((1,), (0,), (1,)),
    )
    assert result.resultant == (Fraction(0), Fraction(0), Fraction(1))
    assert result.projection_roots == (
        RealRootInterval(Fraction(0), Fraction(0), True),
    )
    # The API intentionally calls these projection roots, not intersections.


def test_identically_zero_resultant_is_reported_as_degenerate():
    result = independent_parameter_eliminant(
        ((0, 1), (-1,)),
        ((0, 2), (-2,)),
    )
    assert result.resultant == ()
    assert result.status == "degenerate_resultant"
    assert result.projection_roots == ()


def test_nonzero_constant_resultant_has_no_projection_roots():
    result = independent_parameter_eliminant(
        ((1,), (1,)),
        ((2,), (1,)),
        (-2, 2),
    )
    assert result.resultant == (Fraction(-1),)
    assert result.status == "no_real_projection_root_in_interval"


def test_rejects_both_equations_independent_of_second_parameter():
    with pytest.raises(ValueError, match="independent of s"):
        independent_parameter_eliminant(((0, 1),), ((1, 0, 1),))


def test_rejects_invalid_coefficients_and_interval():
    with pytest.raises(TypeError):
        independent_parameter_eliminant(((0.5,), (1,)), ((1,), (1,)))
    with pytest.raises(ValueError):
        independent_parameter_eliminant(((0,), (1,)), ((1,), (1,)), (1, 1))
