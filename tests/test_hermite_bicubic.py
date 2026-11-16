from fractions import Fraction as F

from g9prsf.hermite_bicubic import (
    DERIVATIVE_FUNCTIONALS,
    GEOMETRIC_NODES,
    affine_gradient_transform,
    affine_hessian_transform,
    evaluate_derivative,
    interpolate,
    interpolation_matrix,
    pullback_affine,
)


def test_interpolation_matrix_is_unisolvent():
    # Exact determinant of the stated 16x16 functional matrix.
    from sympy import Matrix

    determinant = Matrix([[str(value) for value in row] for row in interpolation_matrix()]).det()
    assert determinant == F(-1, 262144)


def test_interpolation_reproduces_all_sixteen_data():
    values = [F(i - 3, 7) for i in range(9)]
    derivatives = [F(i + 1, 5) for i in range(7)]
    coeffs = interpolate(values, derivatives)

    for expected, (x, y) in zip(values, GEOMETRIC_NODES):
        assert evaluate_derivative(coeffs, x, y) == expected
    for expected, (x, y, dx, dy) in zip(derivatives, DERIVATIVE_FUNCTIONALS):
        assert evaluate_derivative(coeffs, x, y, dx, dy) == expected


def test_affine_pullback_and_reflection_preserve_polynomial():
    # p(x,y) = 1 + 2x - 3y + 4xy + x^3 y^2
    coeffs = [F(0)] * 16
    coeffs[0] = F(1)
    coeffs[4] = F(2)
    coeffs[1] = F(-3)
    coeffs[5] = F(4)
    coeffs[13] = F(1)  # x^3 y^1 in (i,j) ordering
    transformed = pullback_affine(
        coeffs,
        (F(1), F(-1), F(0), F(0)),  # x = 1-u
        (F(0), F(0), F(1), F(0)),   # y = v
    )
    for u, v in ((F(0), F(0)), (F(1, 3), F(2, 5)), (F(1), F(1))):
        lhs = evaluate_derivative(transformed, u, v)
        rhs = evaluate_derivative(coeffs, F(1) - u, v)
        assert lhs == rhs


def test_gradient_and_hessian_coordinate_covariance():
    J = ((F(0), F(-2)), (F(3), F(0)))  # quarter-turn plus anisotropic scaling
    grad = affine_gradient_transform((F(2), F(5)), J)
    assert grad == (F(15), F(-4))
    hess = affine_hessian_transform(((F(1), F(2)), (F(2), F(4))), J)
    assert hess == ((F(36), F(-6)), (F(-6), F(4)))
