# G9-HB16 approximation of the astroid arcs

## Construction

Each exact cusp-to-cusp rational astroid arc is split at its midpoint. The
result is eight half-arcs. Each half is oriented from the regular midpoint
toward one cusp, placing the cusp at local coordinate (u=1), the boundary
where the G9-HB16 primitive supplies its first-derivative functionals.

Two G9-HB16 scalar bicubic fields encode the parametric coordinates
((x(u,v),y(u,v))). The fields are constant in the transverse coordinate
(v). For each coordinate field:

- the nine geometric values are the exact rational-arc values at
  (u=0,1/2,1), repeated at (v=0,1/2,1);
- the derivative functionals at (u=1) use the exact one-sided arc
  derivative, which is zero at an astroid cusp;
- all transverse and mixed derivative data are zero.

All interpolation and evaluation use exact `Fraction` arithmetic. The
construction uses the repository's existing `interpolate` function and
therefore the actual 9-position, 7-derivative G9-HB16 primitive.

## Cusp preservation

At each cusp endpoint, the interpolated parametric curve has zero first
derivative. The implementation also computes the determinant

`x_{uu} y_{uuu} - y_{uu} x_{uuu}`

at the cusp. A nonzero determinant means the second- and third-order
parameter derivative vectors are linearly independent, giving the
semicubical cusp signature for this cubic parametric approximation. The
tests verify this exactly for all eight half-arcs and several positive
rational scales.

This preserves the declared cusp geometry; it does not smooth the cusp.

## Regular midpoint joins: current limitation

The two half-arcs of each original rational arc meet at the exact midpoint,
so their positional join is C0. Their oriented first derivatives, expressed
in the original rational parameter, do **not** currently agree. The exact
join diagnostic reports this C1 mismatch for all four arcs.

This is a deliberate diagnostic result, not a hidden success claim. The
independent G9-HB16 interpolants reproduce their nodal data and cusp
derivatives, but the present data assignment does not impose cross-patch
tangent compatibility at the regular midpoint. C1-constrained refitting or
additional patch degrees of freedom are required before claiming a globally
C1 curve cover. C2 compatibility is not claimed.

## Approximation error

`AstroidHalfArcPatch.coordinate_error` returns the exact rational
coordinate difference between the bicubic approximation and the exact
rational reference at a selected parameter. `sampled_max_error` returns
the maximum coordinatewise absolute error over a caller-supplied finite
sample set. This is a sampled diagnostic only, **not** a certified
supremum-norm error bound.

The exact reference curve remains available through `AstroidArc`.
The approximation does not replace or alter the reference geometry.

## API

- `astroid_g9hb16_approximations(a)`: construct eight half-arc patches.
- `AstroidHalfArcPatch.evaluate(u, v=0)`: evaluate the approximate
  parametric coordinates exactly.
- `AstroidHalfArcPatch.reference_point(u)`: evaluate the exact reference.
- `AstroidHalfArcPatch.coordinate_error(u)`: exact coordinate residual.
- `AstroidHalfArcPatch.sampled_max_error(parameters)`: finite-sample
  coordinate error diagnostic.
- `AstroidHalfArcPatch.cusp_signature()`: exact first/second/third-order
  endpoint signature.
- `diagnose_astroid_half_arc_joins(patches)`: exact C0/C1 midpoint check.
