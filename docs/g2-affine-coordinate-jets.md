# G2: Affine Coordinate Maps and Differential Jets

## Coordinate convention

Let physical coordinates x and local coordinates xi be related by the
invertible affine map

    x = J xi + c,

where J is a nonsingular n-by-n matrix. The map is dimension agnostic.

For a scalar field f, the value is invariant under a change of coordinates.
The first derivative transforms as

    grad_xi f = J^T grad_x f,

and the Hessian transforms as

    H_xi f = J^T H_x f J.

For higher derivatives, the order-r derivative tensor transforms by applying
J^T to each covariant index. The implementation represents this operation
using multi-index differential jets and exact Taylor-polynomial composition.

## Exact jet transformation

A jet through order r is the complete collection

    j_x^r f = {D_x^alpha f : |alpha| <= r}.

The implementation requires every multi-index through the maximum supplied
order. It does not silently interpret missing entries as zero.

Using the truncated Taylor polynomial

    T_x^r f(dx) = sum_{|alpha|<=r} D_x^alpha f / alpha! * (dx)^alpha,

substitute dx = J dxi. The coefficient of (dxi)^beta, multiplied by beta!,
is the transformed ordinary derivative D_xi^beta f. This is an exact finite
calculation over rational inputs.

## Scope and limitations

- AffineCoordinateMap validates a square, nonsingular rational Jacobian and
  maps local points to physical points.
- transform_jet transforms complete scalar jets of arbitrary finite order
  and arbitrary finite dimension.
- The offset determines point correspondence; derivative transformation
  depends on the Jacobian.
- The current implementation is affine. Nonlinear coordinate maps require
  higher chain-rule terms involving derivatives of the coordinate map.
- Jet covariance does not imply that a selected representation space is
  invariant under the coordinate transformation. A tensor-product bicubic
  space is not generally closed under rotations that mix its coordinate axes.
- These routines transform local differential data; they do not yet assemble
  global patch compatibility constraints.

## Reproducibility

Run pytest after installing the project test dependencies. Tests include
exact point mapping, gradient/Hessian consistency, a third-order
one-dimensional jet, singular-map rejection and incomplete-jet rejection.
