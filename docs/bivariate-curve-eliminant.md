# Exact bivariate resultant projection

The independent-parameter intersection equations are

    x1(t) - x2(s) = 0
    y1(t) - y2(s) = 0.

This module eliminates s by constructing the Sylvester resultant over the
polynomial ring Q[t]. The input representation is nested ascending-power
coefficients: the outer sequence is ascending in s, and each inner sequence
is ascending in t. All coefficients must be integers or Fractions.

## API

    independent_parameter_eliminant(first_equation, second_equation,
                                     t_interval=(0, 1))

The returned resultant is an exact univariate polynomial in t. Its distinct
real roots in the requested closed interval are isolated by the repository's
Sturm implementation.

## Interpretation and limitations

A real root of the resultant is only a projection candidate. It is necessary
for a finite common solution when the resultant is nonzero, but it is not
sufficient: the corresponding s may be complex, or a degree drop may create
a projection artefact. The original pair of equations must be checked after
recovering s.

An identically zero resultant is reported as degenerate_resultant. This can
arise from a common polynomial factor, but can also reflect degree
degeneracies; this status does not assert a common curve component. If both
equations are independent of s, this routine rejects the input because the
appropriate projection calculation is a univariate polynomial gcd.

This stage does not yet recover or isolate paired real algebraic roots,
certify intersections in the (t,s) rectangle, or classify tangency and
coincident components. Runtime arithmetic is exact and uses only
int and fractions.Fraction.
