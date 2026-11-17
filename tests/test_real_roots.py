from fractions import Fraction
import pytest
from g9prsf.real_roots import RealRootInterval, isolate_real_roots

def test_two_roots_in_unit_interval():
    roots = isolate_real_roots((Fraction(1, 8), -1, 1))
    assert len(roots) == 2
    assert roots[0].upper <= roots[1].lower

def test_endpoint_roots_are_exact_singletons():
    assert isolate_real_roots((0, -1, 1), 0, 1) == (
        RealRootInterval(Fraction(0), Fraction(0), True),
        RealRootInterval(Fraction(1), Fraction(1), True),
    )

def test_repeated_root_is_reported_once():
    roots = isolate_real_roots((Fraction(1, 4), 0, Fraction(-3, 4), 1))
    assert len(roots) == 1
    assert roots[0].lower < Fraction(1, 2) < roots[0].upper

def test_complex_roots_are_not_reported():
    assert isolate_real_roots((1, 0, 1), -2, 2) == ()

def test_real_roots_outside_unit_interval_are_excluded():
    assert isolate_real_roots((6, -1, -2, 1), 0, 1) == ()

def test_one_root_is_certified_in_unit_interval():
    roots = isolate_real_roots((Fraction(-1, 4), 0, 1), 0, 1)
    assert len(roots) == 1
    assert roots[0].lower < Fraction(1, 2) < roots[0].upper

def test_constant_nonzero_polynomial_has_no_roots():
    assert isolate_real_roots((7,), -1, 1) == ()

def test_zero_polynomial_is_rejected():
    with pytest.raises(ValueError, match="zero polynomial"):
        isolate_real_roots((0, 0, 0))

def test_invalid_inputs_are_rejected():
    with pytest.raises(ValueError):
        isolate_real_roots((1, 1), 1, 1)
    with pytest.raises(TypeError):
        isolate_real_roots((1.0, 1))
    with pytest.raises(TypeError):
        isolate_real_roots((1, 1), 0.0, 1)
