# Exact C1-constrained G9-HB16 astroid refit

## Objective

The first G9-HB16 approximation layer preserved the four cusp signatures
and matched the exact reference positions at the midpoint, quarter point and
cusp of each half-arc. Its two independently fitted halves did not have
matching oriented tangents at the regular midpoint.

This stage imposes exact C1 compatibility at those four regular joins while
preserving the four cusp endpoints.

## Exact construction

Let an exact rational arc be parameterized by s in [0, 1]. Let M be its
midpoint, C its selected cusp endpoint, and T its exact tangent at s=1/2.

For the first half, the local parameter satisfies s=(1-u)/2, so the desired
local derivative at the midpoint is D_minus=-T/2. For the second half,
s=(1+u)/2, so it is D_plus=T/2.

For each coordinate, construct the unique cubic p(u) satisfying:

- p(0)=M;
- p(1)=C;
- p'(0)=D_minus or D_plus, as appropriate;
- p'(1)=0, preserving the cusp endpoint.

Writing Delta=C-M, the cubic is

```text
p(u) = M + D*u + (3*Delta - 2*D)*u^2 + (D - 2*Delta)*u^3.
```

Its interior geometric sample is therefore

```text
p(1/2) = (M + C)/2 + D/8.
```

The G9-HB16 9-position, 7-derivative interpolator is used without changing
its interpolation matrix. The nine geometric data are the three values at
u=0, 1/2, 1, repeated at v=0, 1/2, 1. The seven derivative data impose
the zero cusp derivative and zero transverse/mixed derivatives. The
interior value at u=1/2 is adjusted by the formula above; it is no longer
required to equal the exact rational reference at the quarter point.

## Compatibility result

The two oriented tangents at every regular midpoint are exactly equal to
the exact reference tangent T. The exact join diagnostic therefore reports
C0 and C1 compatibility at all four midpoint joins, for every positive
rational scale tested.

The cusp derivative remains exactly zero. The determinant

```text
x_uu*y_uuu - y_uu*x_uuu
```

remains nonzero at all eight cusp endpoints, so the semicubical cusp
signature is retained. These are exact rational assertions, not floating
point tolerances.

## Approximation trade-off

The refit preserves exact positions at the midpoint and cusp, and exact
first-order tangent at the midpoint. It sacrifices exact interpolation of
the interior quarter-point geometric sample.

For scale a=1, the five-sample coordinatewise maximum errors at
u in {0, 1/4, 1/2, 3/4, 1} fall into two symmetry classes:

- 112344/3070625, approximately 0.03659;
- 423/31250, approximately 0.013536.

These are finite-sample errors only, not certified supremum-norm bounds.
The exact rational reference remains unchanged and available for further
error analysis.

## API

- `astroid_g9hb16_c1_approximations(a)`: construct the eight C1-refitted
  G9-HB16 half-arcs.
- `diagnose_astroid_half_arc_joins(patches)`: report exact positional and
  oriented tangent residuals.
- `AstroidHalfArcPatch.cusp_signature()`: report the exact first-, second-
  and third-order cusp jet signature.
- `AstroidHalfArcPatch.sampled_max_error(parameters)`: calculate an exact
  finite-sample coordinate error diagnostic.

## Scope

This establishes C1 compatibility at the four regular midpoint joins and
preserves the four cusp signatures. It does not establish C2 compatibility,
a globally certified error bound, or an optimal approximation. The next
stage is to examine second-derivative compatibility and derive rigorous
error bounds without relaxing the cusp constraints.
