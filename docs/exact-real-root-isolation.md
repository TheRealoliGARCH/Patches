# Exact real-root isolation for spline eliminants

The same-parameter cubic eliminant uses a resultant to decide whether two coordinate-difference polynomials have a common root over the algebraic closure. A zero resultant alone does not show that the common root is real or belongs to the permitted spline parameter interval.

`g9prsf.real_roots.isolate_real_roots(coefficients, lower=0, upper=1)` provides an exact univariate real-root certificate for rational-polynomial coefficients and rational closed-interval bounds. Coefficients are listed in ascending power order, consistent with `cubic_eliminant.py`.

## Method

1. Compute the square-free part by dividing the polynomial by the gcd with its derivative. Repeated roots are therefore counted once.
2. Build the exact Sturm sequence using rational polynomial remainders.
3. Use sign-variation differences to count distinct real roots in rational intervals.
4. Return endpoint roots as exact singleton intervals. Subdivide intervals containing multiple roots until each returned non-singleton interval has exactly one root and rational endpoints that are not roots.

No floating-point arithmetic, numerical root solver, or approximate sign test is used. A non-singleton interval certifies exactly one distinct real root; it is not a decimal approximation.

## Interpretation for spline geometry

For a same-parameter eliminant, a certified root interval inside the allowed parameter domain establishes that the two coordinate-difference polynomials share a real parameter there, provided the isolated polynomial is their exact gcd (or otherwise known to vanish at every common root). Tangential contact and coincident spline portions require separate geometric interpretation. The same_parameter_real_roots API in cubic_eliminant.py computes the exact gcd of both coordinate differences and isolates roots of that gcd. This certifies real shared parameters in the requested interval. It still does not solve independent-parameter intersections C1(t)=C2(s).
