# G9PRSF / Patches

Research implementation for the nine-point subdivision geometry programme.

## Current scope

- **G9-HB16**: a bicubic primitive reconstructed from nine geometric values and
  seven derivative functionals.
- Exact rational interpolation using Python's `fractions.Fraction`.
- Exact affine pullback for patch-coordinate changes.
- Gradient and Hessian covariance under affine coordinate transformations.
- Reproducible tests for unisolvence, interpolation, reflection, and derivative
  transformation laws.

## Mathematical convention

The scalar patch is

`p(x,y) = sum(c[i,j] * x**i * y**j)`, for `0 <= i,j <= 3`.

The nine geometric nodes are the tensor grid with coordinates
`0, 1/2, 1`. The seven additional functionals are documented in
`src/g9prsf/hermite_bicubic.py`.

The exact interpolation matrix has determinant `-1/262144`, so these
sixteen functionals are unisolvent.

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
