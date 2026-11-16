# E6.4 — Exact two-patch C2 assembly

This experiment assembles two tensor-product bicubic patches in independent
axis-aligned local coordinate systems and expresses their interface conditions
in common physical coordinates.

## Coordinate maps

For patch k, use
`X = x0_k + sx_k xi_k` and `Y = y0_k + sy_k eta_k`.
Nonzero signed scales allow unequal widths and local-axis reflections. Both
patches must cover the same physical Y interval and meet at the specified
vertical physical interface.

## Why twelve equations?

Along a vertical interface, equality of the three traces
`p`, `p_X`, and `p_XX` is necessary and sufficient for C2 matching.
Each trace is a polynomial of degree at most three in the common normalized
edge parameter, so each equality contributes four scalar coefficient
equations. The exact matrix therefore has 12 rows and 32 coefficient columns.

The tangential conditions are not omitted: differentiating the trace
identities with respect to physical Y yields equality of `p_Y`, `p_YY`,
and `p_XY` on the interface. This is the standard trace-based reduction
for a vertical edge.

## Verified result

For the tested equal-width, unequal-width, and reflected-coordinate
configurations, exact rational elimination gives rank 12 and nullity 20.
Thus the homogeneous space of pairs of bicubic polynomials satisfying only
this one shared-edge C2 condition is 20-dimensional. This is a coefficient
allocation space, not an optimisation problem.

This result does **not** yet impose the nine geometric interpolation values
or seven derivative functionals on either patch, nor any vertex, outer
boundary, or multi-edge constraints. Those additional conditions must be
assembled explicitly before drawing conclusions about a full G9PRSF
configuration.

## Coordinate covariance caveat

The implementation covers axis-aligned affine maps with signed scales,
including unequal widths and reflections. It does not claim invariance of
the tensor-product bicubic polynomial space under a generic rotation mixing
the two coordinate axes. Differential jets transform covariantly under
general affine maps, but the chosen polynomial space need not be closed
under such a map.

## Reproduce

`python -m pip install -e ".[test]"`
`python -m pytest -q`
