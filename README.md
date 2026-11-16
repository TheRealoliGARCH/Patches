# G9PRSF / Patches

Research implementation for the general patch representation and subdivision
geometry programme.

## Current scope

- **G9-HB16**: a bicubic primitive reconstructed from nine geometric values
  and seven derivative functionals.
- Exact rational interpolation using Python's `fractions.Fraction`.
- Exact affine pullback for patch-coordinate changes.
- Gradient and Hessian covariance under affine coordinate transformations.
- **G2 affine coordinate jets**: exact, dimension-agnostic affine maps and complete scalar differential-jet transformations through arbitrary finite order.
- **G3 general interface compatibility**: exact assembly of heterogeneous patch-local linear operators, multi-patch compatibility equations, residual evaluation and affine solution families.\n- **G1 general local spaces**: finite-dimensional basis representations,
  abstract linear functionals, exact interpolation systems, and explicit
  affine solution families for underdetermined data.
- Reproducible tests for local unisolvence, exact interpolation, nullspace
  freedom, inconsistent data, reflection, and derivative transformation laws.

## Mathematical convention

A local patch is represented in a finite-dimensional space

`V_i = span{phi_i1, ..., phi_in}`

with coefficient vector `a_i`. Linear functionals act on the selected basis,
producing an interpolation or constraint system `M_i a_i = d_i`.

The local-space interface is independent of whether the basis is polynomial,
Hermite, spline, finite-element, or rational. The functional values on the
basis must be supplied explicitly. The current exact implementation uses
rational arithmetic and does not yet automatically construct spline or NURBS
functionals.

The G9-HB16 scalar patch is

`p(x,y) = sum(c[i,j] * x**i * y**j)`, for `0 <= i,j <= 3`.

Its nine geometric nodes form the tensor grid with coordinates `0, 1/2, 1`.
The seven additional functionals are documented in
`src/g9prsf/hermite_bicubic.py`. Their exact interpolation matrix has
determinant `-1/262144`, so these sixteen functionals are unisolvent.

## Run tests

```bash
python -m pip install -e ".[test]"
pytest
```

## Research cautions

Local unisolvence does not by itself establish global (C^2) compatibility.
A patch network must assemble edge constraints after transforming derivatives
to common physical coordinates. Rank and nullity claims for multi-patch
configurations must be generated from the actual assembled matrix and retained
as reproducible exact-arithmetic experiments.

The general local-space module establishes representation and linear
functional machinery only. Coordinate covariance, nonlinear constraints,
global compatibility, engineering validation, resource allocation and
graphics integration remain separate research stages.
