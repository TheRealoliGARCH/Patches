from fractions import Fraction
from g9prsf.bivariate_eliminant import independent_parameter_eliminant
from g9prsf.rational_fiber_lifting import lift_rational_projection_roots
from g9prsf.real_roots import RealRootInterval

def test_lifts_rational_projection_to_exact_real_s_root():
    e = independent_parameter_eliminant(((0, 1),), ((Fraction(-1, 4),), (0,), (1,)), (0, 1))
    f = lift_rational_projection_roots(e, (0, 1)).fibers[0]
    assert f.t == 0 and f.status == "certified_real_s_fibers"
    assert len(f.s_roots) == 1
    assert f.s_roots[0].lower <= Fraction(1, 2) <= f.s_roots[0].upper

def test_filters_complex_only_s_roots():
    e = independent_parameter_eliminant(((0, 1),), ((1,), (0,), (1,)))
    f = lift_rational_projection_roots(e).fibers[0]
    assert f.status == "no_real_s_fiber" and f.s_roots == ()

def test_specialization_degree_drop_and_zero_polynomial():
    e = independent_parameter_eliminant(((0,), (0, 1)), ((Fraction(-1, 2),), (1,)), (0, 1))
    f = lift_rational_projection_roots(e).fibers[0]
    assert len(f.s_roots) == 1
    assert f.s_roots[0].lower <= Fraction(1, 2) <= f.s_roots[0].upper

def test_both_equations_zero_on_fibre():
    e = independent_parameter_eliminant(((0, 1), (0, 1)), ((0, 2), (0, 1)))
    f = lift_rational_projection_roots(e).fibers[0]
    assert f.status == "all_s_values_in_interval"

def test_irrational_projection_is_explicitly_unresolved():
    e = independent_parameter_eliminant(((-2, 0, 1),), ((0,), (1,)), (0, 2))
    lifted = lift_rational_projection_roots(e)
    assert not lifted.fibers and len(lifted.unresolved_t_projections) == 1
    assert not lifted.unresolved_t_projections[0].exact
