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
    coeffs = [F(0)] * 16
    coeffs[0], coeffs[4], coeffs[1], coeffs[5], coeffs[13] = (
        F(1), F(2), F(-3), F(4), F(1)
    )
    transformed = pullback_affine(
        coeffs,
        (F(1), F(-1), F(0), F(0)),
        (F(0), F(0), F(1), F(0)),
    )
    for u, v in ((F(0), F(0)), (F(1, 3), F(2, 5)), (F(1), F(1))):
        assert evaluate_derivative(transformed, u, v) == evaluate_derivative(
            coeffs, F(1) - u, v
        )


def test_gradient_and_hessian_coordinate_covariance():
    J = ((F(0), F(-2)), (F(3), F(0)))
    assert affine_gradient_transform((F(2), F(5)), J) == (F(15), F(-4))
    hess = affine_hessian_transform(((F(1), F(2)), (F(2), F(4))), J)
    assert hess == ((F(36), F(-12)), (F(-12), F(4)))
