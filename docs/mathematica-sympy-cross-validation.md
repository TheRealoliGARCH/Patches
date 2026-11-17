# Mathematica-paper cross-validation with SymPy

## Scope and method

The three supplied PDFs contain the published equations and expanded
eliminants, but not the original Mathematica notebooks or executable source.
This work independently reconstructs the published mathematical expressions
in SymPy; it is not a comparison of two original software notebooks.

All checks are exact. Symbolic identities are simplified to zero, and numeric
specializations use integers or rational numbers only.

## Paper 1 — The parametric quadratic spline

### Three prescribed points

The six displayed coefficient formulas are compared symbolically with the
solutions of the two three-by-three Vandermonde systems for x and y. SymPy
verifies all six identities. The required nondegeneracy condition is that
the three parameter values be pairwise distinct.

### Two points, each with one slope

The six displayed formulas are compared with the exact solution of the
six-equation linear system comprising the two endpoint positions in each
coordinate and the two tangent constraints
\[
y'(t_i)-m_i x'(t_i)=0,\qquad m_i=\tan\theta_i.
\]
SymPy verifies all six formulas and both tangent constraints.

The formulas require
\[
(t_1-t_2)^2(m_1-m_2)\ne0.
\]
To interpret the cross-multiplied equation as the literal quotient
\(dy/dx=m_i\), one must additionally require \(x'(t_i)\ne0\).
The cross-multiplied equation alone also permits a zero tangent vector, at
which the quotient is undefined.

The paper's cases 3 and 4 are explicitly left as exercises; there are no
published closed-form formulas in the PDF to cross-validate.

## Paper 2 — Quadratic-spline common-point eliminant

Define the same-parameter coordinate differences
\[
P(t)=(a-\alpha)t^2+(b-\beta)t+(c-\chi),\quad
Q(t)=(e-\epsilon)t^2+(f-\phi)t+(g-\gamma).
\]
The displayed expanded eliminant is the negative of the standard Sylvester
resultant. Its sign does not affect the zero set. For
\(P=At^2+Bt+C\), \(Q=Dt^2+Et+F\), the compact form is
\[
-\left((AF-CD)^2-(AE-BD)(BF-CE)\right).
\]
SymPy verifies symbolically that this is exactly
\(-\operatorname{Res}_t(P,Q)\).

## Paper 3 — Cubic-spline common-point eliminant

Define
\[
P(t)=(a-\alpha)t^3+(b-\beta)t^2+(c-\chi)t+(d-\delta),
\]
\[
Q(t)=(e-\epsilon)t^3+(f-\phi)t^2+(g-\gamma)t+(h-\eta).
\]
SymPy independently computes the six-by-six Sylvester determinant and the
polynomial resultant; their symbolic difference is exactly zero. The tests
also verify eight leading monomial coefficients transcribed from the
published four-page expansion in the specialization where the second spline
is zero, including \(-d^3e^3\), \(+cd^2e^2f\), and \(-bd^2ef^2\).

The repository's exact-rational determinant implementation is additionally
compared with SymPy over 70 deterministic integer polynomial pairs of degree
one through three, 30 deterministic spline-pair coordinate-difference
specializations, and rational specializations.

The entire multi-page cubic expansion is not copied into a second handwritten
test fixture. Instead, its Sylvester determinant is reconstructed, checked
symbolically against SymPy's independent resultant algorithm, and anchored
to selected coefficients visible in the published expansion. This avoids
introducing a second transcription of a very long polynomial as a new source
of errors.

## Interpretation and limitations

- SymPy is used in the test extra only; the runtime package has no SymPy
  dependency.
- A zero resultant establishes a common root over the complex algebraic
  closure (with degree-degenerate cases treated separately). It does not by
  itself certify a real root or membership in a prescribed spline interval.
- All three papers impose equality at the same parameter t. General
  independent-parameter intersections \(C_1(t)=C_2(s)\) require bivariate
  elimination and are outside the scope of these papers.
