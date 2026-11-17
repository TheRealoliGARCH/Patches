# Exact C2-constrained G9-HB16 astroid spline

## Objective

The preceding C1 refit used one cubic G9-HB16 patch per half-arc. Once the
midpoint position, cusp position, midpoint tangent, and zero cusp velocity
were fixed, that cubic had no remaining degree of freedom with which to impose
second-derivative compatibility.

This stage subdivides each exact cusp-to-cusp arc into four local cubic
segments. The result contains sixteen G9-HB16 segment patches over the four
astroid arcs.

## Spline constraints

For each scalar coordinate, let the five global arc knots be

`s = 0, 1/4, 1/2, 3/4, 1`.

The spline is clamped with zero first derivative at both cusp endpoints.
It interpolates the exact reference curve at the two cusp endpoints and the
central midpoint. It is C2 at all three internal knots. At the central
midpoint, its first derivative is additionally constrained to equal the
exact rational reference tangent.

The two quarter-knot values are allowed to move. Among all pairs satisfying
the central-tangent constraint, the implementation selects the unique pair
minimizing the exact squared Euclidean displacement from the two reference
quarter-knot values:

`(q_1 - q_{1,ref})^2 + (q_3 - q_{3,ref})^2`.

This is a rational orthogonal projection onto the affine tangent-constraint
line. The construction is performed independently for x and y, using exact
`Fraction` arithmetic.

## G9-HB16 representation

Each of the four cubic spline segments on an arc is encoded as a
v-independent bicubic G9-HB16 patch. The existing nine geometric functionals
and seven derivative functionals are retained; no change is made to the
G9-HB16 interpolation matrix.

The implementation therefore produces sixteen actual G9-HB16 patches, not
merely a separate spline object.

## Exact compatibility results

The exact diagnostic compares global-parameter derivatives at all twelve
regular joins (three per arc). The tests require zero C0, C1, and C2 residuals
at every join.

At the four central midpoints, both one-sided tangents equal the exact
reference tangent. The eight cusp endpoints retain zero first derivative and
a nonzero determinant of their second- and third-order parameter jets. Thus
the semicubical cusp signatures are retained rather than smoothed away.

## Approximation trade-off

The exact cusp and midpoint positions and the exact midpoint tangent are
retained. The quarter-knot positions are adjusted by the minimum-displacement
criterion above. The resulting finite-sample coordinate errors are exact
rational diagnostics, not certified supremum-norm bounds.

The construction establishes C2 compatibility at the twelve regular spline
joins. It does not assert C2 regularity at the intrinsic cusp endpoints, nor
does it provide a certified global approximation-error bound or an optimal
fit under any norm other than the stated quarter-knot displacement criterion.

## API

- `astroid_g9hb16_c2_approximations(a)`: construct the sixteen exact
  G9-HB16 spline segments for positive rational scale `a`.
- `diagnose_astroid_c2_joins(patches)`: report exact C0/C1/C2 residuals at
  the twelve regular joins.
- `AstroidC2SegmentPatch.derivative(u, order)`: evaluate a derivative with
  respect to the global arc parameter.
- `AstroidC2SegmentPatch.cusp_signature()`: inspect the exact endpoint jet
  on a cusp-adjacent segment.
- `AstroidC2SegmentPatch.sampled_max_error(parameters)`: calculate an exact
  finite-sample coordinate error diagnostic.
