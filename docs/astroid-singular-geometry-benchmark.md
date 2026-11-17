# Astroid singular-geometry benchmark

## Exact reference geometry

For a positive scale parameter a, the astroid is the degree-six implicit
algebraic curve

    F_a(x,y) = (x^2+y^2-a^2)^3 + 27 a^2 x^2 y^2 = 0.

The implementation expands this polynomial into ten nonzero monomials and
evaluates it and all requested partial derivatives using exact
fractions.Fraction arithmetic. Floating-point inputs are rejected.

The four cusps are (a,0), (0,a), (-a,0), and (0,-a). At every cusp,
F_a = 0 and grad(F_a) = 0. At the right cusp, the Hessian is

    [ 0       0   ]
    [ 0    54 a^4 ]

with the nonzero diagonal entry exchanged at the top cusp. Thus the Hessian
has rank one, not rank zero. In local coordinates x=a+u, y=v, the leading
nonzero terms are 8 a^3 u^3 + 27 a^4 v^2, the characteristic semicubical
cusp signature.

## API

- astroid_polynomial_terms(a): exact sparse monomial representation.
- astroid_implicit_derivative(x, y, a, dx=0, dy=0): exact partial derivative.
- astroid_cusp_points(a): four exact cusp coordinates.

## Scope and interpretation

This module is a reference-geometry and singularity-validation layer. It does
not claim that a single G9-HB16 bicubic patch represents the degree-six
implicit curve exactly. It does not yet construct a piecewise patch cover,
derive boundary traces from patch coefficients, or define an approximation
error metric.

The astroid clarifies an important diagnostic distinction. A cusp is an
intrinsic singularity of the represented geometric locus: the implicit
gradient vanishes at the curve point. A corner or edge compatibility failure,
by contrast, is a mismatch between representations on adjacent patches.
Those phenomena must be diagnosed separately.

The next benchmark stage can use this exact implicit reference to evaluate
piecewise polynomial approximations, while the existing corner and edge
diagnostics test compatibility between their local representations.
