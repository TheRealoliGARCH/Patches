# Certified global error bounds for the C2 G9-HB16 astroid spline

## Objective

The C2 spline construction previously reported exact finite-sample errors but
did not certify the maximum error between samples. This stage adds a rigorous
global enclosure for the coordinate sup-error over all sixteen spline
segments.

## Rational error representation

On one segment, with local parameter u in [0,1], the spline coordinate is a
cubic polynomial p(u). The corresponding reference arc coordinate is
f(u)=N(u)/D(u), where the exact affine substitution s=s0+u/4 is applied to
the arc's polynomial numerator and denominator. The coordinate error is

    e(u) = (p(u)D(u)-N(u))/D(u) = P(u)/D(u).

All coefficients are exact rational numbers. The reference denominator is
strictly positive on the compact arc parameter interval.

## Bernstein enclosure

For each dyadic subinterval, the implementation maps that interval affinely
to [0,1] and converts both P and D from monomial to Bernstein form. The
Bernstein convex-hull property gives

    |P(t)| <= max_i |b_i|,     D(t) >= min_j d_j > 0.

Consequently,

    |e(t)| <= max_i |b_i| / min_j d_j.

Taking the maximum over all dyadic leaves and all sixteen segments gives a
certified upper bound for the global maximum of max(|e_x|,|e_y|). Exact
evaluations at every leaf endpoint and midpoint give a rigorous lower bound.
Thus the reported interval encloses the true global coordinate sup-error.

Subdivision tightens the Bernstein enclosure. The calculation uses only
integer binomial coefficients and Python Fraction arithmetic; no floating
point root-finding, sampling assumption, or numerical tolerance enters the
certificate.

## Interpretation and limitations

The result is a certified enclosure, not a claim that the upper endpoint is
the exact maximum or that the spline is minimax-optimal. The lower endpoint is
a witnessed error at rational parameters; the upper endpoint is valid over
the entire continuous parameter domain. Increasing subdivision depth narrows
the enclosure, subject to the configured maximum depth.

The certificate concerns coordinate error in the given rational arc
parameterization. It does not alter the exact C2 compatibility at the twelve
regular joins, and it does not smooth or remove the eight intrinsic cusp
signatures.

## API

- certify_astroid_c2_error(patches, subdivision_depth=8): return the global
  certificate and its sixteen per-segment certificates.
- AstroidGlobalErrorCertificate.lower_bound and .upper_bound: exact rational
  enclosure for the global coordinate sup-error.
- AstroidSegmentErrorCertificate: exact x- and y-coordinate enclosures
  for an individual segment.
