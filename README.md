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
- **G3 general interface compatibility**: exact assembly of heterogeneous patch-local linear operators, multi-patch compatibility equations, residual evaluation and affine solution families.
- **G1 general local spaces**: finite-dimensional basis representations,
  abstract linear functionals, exact interpolation systems, and explicit
  affine solution families for underdetermined data.
- **Corner-irregularity diagnostics**: exact comparison of complete derivative
  jets at shared corners, including the first failed continuity order and
  per-patch rational residuals.
- **Edge-wide compatibility diagnostics**: exact comparison of polynomial
  derivative traces over an entire shared edge, with residual polynomials and
  first failed continuity order.
- **Astroid singular-geometry benchmark**: exact degree-six implicit polynomial, rational partial derivatives, and four-cusp singularity checks.

- **Piecewise-rational astroid arcs**: an exact four-arc rational reference cover with four preserved cusp vertices and exact implicit residual evaluation. See `docs/piecewise-rational-astroid-arcs.md`.
- **Cusp-aware singularity markers**: exact preservation metadata for intrinsic singular points and local derivative-signature verification for all four astroid cusps. Markers do not waive regular interface compatibility. See `docs/cusp-aware-singularity-markers.md`.
- **G9-HB16 astroid approximations**: eight exact bicubic half-arc patches with preserved cusp signatures, exact sampled-error diagnostics, and explicit regular-midpoint C1 mismatch reporting. See `docs/astroid-g9hb16-approximations.md`.
- **C1-constrained astroid refit**: exact tangent matching at all four regular midpoint joins, while retaining all four cusp signatures and reporting the interior-sample approximation trade-off. See `docs/astroid-g9hb16-c1-refit.md`.
- **C2-constrained astroid spline refit**: sixteen exact G9-HB16 segments, C2 continuity at all twelve regular subdivision joins, exact midpoint tangents, and preserved cusp signatures. Quarter-point adjustments minimize exact squared displacement. See `docs/astroid-g9hb16-c2-spline.md`.
- **Certified C2 astroid approximation error**: exact Bernstein-form upper bounds and rational witnessed lower bounds for the global coordinate sup-error over all sixteen G9-HB16 segments. Subdivision tightens the enclosure without floating-point root finding. See `docs/astroid-error-bounds.md`.
- **Same-parameter cubic-spline eliminant**: exact degree-aware Sylvester resultants for two planar cubic coordinate-difference polynomials, including lower-degree and zero-polynomial cases. A zero resultant detects a common complex parameter, not necessarily a real in-segment parameter. See `docs/cubic-spline-eliminant.md`.
- **Independent-parameter bivariate elimination**: exact Sylvester resultant over Q[t] for two bivariate curve equations, with Sturm isolation of real t-projection roots. Projection roots are candidates only; paired real-solution certification remains a separate stage. See `docs/bivariate-curve-eliminant.md`.
- **Rational projection-fibre lifting**: exact specialization at rational resultant roots, polynomial-gcd recovery of common real second-parameter roots, and explicit unresolved status for irrational first-parameter roots. This is a partial lifting stage, not a complete algebraic intersection solver. See `docs/rational-projection-fibre-lifting.md`.
- **Independent-parameter rational intersection verification**: exact verification of caller-supplied rational parameter pairs for two planar cubic curves, with a conservative tangent-cross-product diagnostic. This is a finite-candidate verifier, not an exhaustive algebraic intersection solver. See `docs/rational-curve-intersection-verification.md`.
- **Same-parameter real-root certification**: compute the exact gcd of both coordinate differences, then isolate its distinct real roots in the permitted parameter interval. This certifies shared real parameters rather than merely roots of a resultant.
- **Exact real-root isolation**: square-free reduction and rational Sturm-sequence certificates for distinct real roots in closed parameter intervals, including endpoint roots and repeated-root handling. See `docs/exact-real-root-isolation.md`.
- **Mathematica-paper / SymPy cross-validation**: symbolic verification of the published quadratic-spline interpolation formulas, the quadratic eliminant (including its overall sign), and the cubic Sylvester eliminant, plus exact randomized checks of the runtime resultant implementation. See `docs/mathematica-sympy-cross-validation.md`.
- **R-r-rho rectangle identity**: exact rational evaluation and verification
  of the geometric identity, with a derived positive 2x2-table formulation.
- Reproducible tests for local unisolvence, exact interpolation, nullspace
  freedom, inconsistent data, reflection, derivative transformation laws,
  corner and edge compatibility, the astroid cusp geometry, and the R-r-rho identity.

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

The corner diagnostic compares partial derivatives indexed by `(dx, dy)`.
All incident patch jets must be expressed in a common physical coordinate
system and must contain the complete triangular jet through the tested order.
A mismatch at order 0, 1, or 2 indicates failure of C0, C1, or C2 corner
compatibility, respectively. A successful finite-order check establishes
compatibility only through the supplied order and only at that corner; it does
not establish edge-wide smoothness. See
`docs/corner-irregularity-diagnostics.md`.

The edge diagnostic compares polynomial derivative traces indexed by
`(dx, dy)` along a common parameter `t`. All patches must use the same
physical coordinate convention and identical edge parameterization,
orientation, and scale. Each trace is represented by exact coefficients in
ascending powers of `t`. Equality of the canonical coefficient sequences
establishes equality along the entire represented edge, not merely at sampled
points. This is a polynomial-trace diagnostic; it does not yet derive traces
automatically from patch coefficient vectors or handle non-polynomial trace
spaces. See `docs/edge-wide-compatibility.md`.

The R-r-rho module implements the rectangle ratios
`R=x/(w-x)`, `r=y/(h-y)`, and `rho=xy/(wh-xy)`. It also provides a
derived mapping from a strictly positive 2x2 table to these ratios. Under
that mapping, the identity holds exactly if and only if the table determinant
`AD-BC` is zero. This is a rank-one (multiplicative-separability) restriction,
not a universal property of empirical market-cap tables. See
`docs/r-rho-identity.md` for the derivation, API, and interpretation limits.

The astroid module supplies an exact implicit reference curve of degree six,
with cusp points where the implicit gradient vanishes and the Hessian has rank
one. This is a singular-geometry benchmark, not an assertion that one bicubic
G9-HB16 patch represents the astroid exactly. See
`docs/astroid-singular-geometry-benchmark.md`.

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
