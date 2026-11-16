from fractions import Fraction as F
import pytest
from g9prsf.coordinate_jets import AffineCoordinateMap, transform_jet
from g9prsf.hermite_bicubic import affine_gradient_transform, affine_hessian_transform

def test_affine_map_handles_general_dimension_and_exact_points():
    coordinate_map = AffineCoordinateMap(
        ((F(2), F(1)), (F(-1), F(3))), (F(5), F(-2))
    )
    assert coordinate_map.map_point((F(1, 2), F(2))) == (F(8), F(7, 2))

def test_second_order_jet_matches_gradient_and_hessian_covariance():
    jacobian = ((F(2), F(1)), (F(-1), F(3)))
    coordinate_map = AffineCoordinateMap(jacobian, (F(0), F(0)))
    physical_jet = {
        (0, 0): F(0), (1, 0): F(0), (0, 1): F(0),
        (2, 0): F(2), (1, 1): F(3), (0, 2): F(4),
    }
    local_jet = transform_jet(physical_jet, coordinate_map)
    assert (local_jet[(1, 0)], local_jet[(0, 1)]) == affine_gradient_transform(
        (F(0), F(0)), jacobian
    )
    assert (
        (local_jet[(2, 0)], local_jet[(1, 1)]),
        (local_jet[(1, 1)], local_jet[(0, 2)]),
    ) == affine_hessian_transform(((F(2), F(3)), (F(3), F(4))), jacobian)
    assert local_jet[(2, 0)] == 0
    assert local_jet[(1, 1)] == 7
    assert local_jet[(0, 2)] == 56

def test_higher_order_one_dimensional_jet_scales_by_jacobian_power():
    coordinate_map = AffineCoordinateMap(((F(2),),), (F(1),))
    physical_jet = {(0,): F(1), (1,): F(3), (2,): F(6), (3,): F(6)}
    assert transform_jet(physical_jet, coordinate_map) == {
        (0,): F(1), (1,): F(6), (2,): F(24), (3,): F(48)
    }

def test_singular_map_is_rejected():
    with pytest.raises(ValueError, match="invertible"):
        AffineCoordinateMap(((F(1), F(2)), (F(2), F(4))), (F(0), F(0)))

def test_incomplete_jet_is_rejected_instead_of_assuming_zero():
    coordinate_map = AffineCoordinateMap(
        ((F(1), F(0)), (F(0), F(1))), (F(0), F(0))
    )
    with pytest.raises(ValueError, match="incomplete"):
        transform_jet({(0, 0): F(0), (1, 0): F(1)}, coordinate_map)

def test_third_order_jet_in_three_dimensions():
    from itertools import product

    coordinate_map = AffineCoordinateMap(
        ((F(2), F(0), F(0)), (F(0), F(3), F(0)), (F(0), F(0), F(4))),
        (F(0), F(0), F(0)),
    )
    # Complete third-order jet of f(x,y,z)=xyz at the origin.
    physical_jet = {
        index: F(1) if index == (1, 1, 1) else F(0)
        for index in product(range(4), repeat=3)
        if sum(index) <= 3
    }
    local_jet = transform_jet(physical_jet, coordinate_map)
    assert local_jet[(1, 1, 1)] == 24
    assert all(
        value == 0
        for index, value in local_jet.items()
        if index != (1, 1, 1)
    )
