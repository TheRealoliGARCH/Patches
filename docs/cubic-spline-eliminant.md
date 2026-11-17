# Same-parameter cubic-spline eliminant

This module independently reconstructs the eliminant in the supplied paper
*The eliminant of two two-dimensional cubic splines with a common point*.

## Problem stated in the paper

The paper defines two planar cubic splines

\[
\begin{aligned}
x(t)&=at^3+bt^2+ct+d, &
y(t)&=et^3+ft^2+gt+h,\\
\xi(t)&=\alpha t^3+\beta t^2+\chi t+\delta, &
\psi(t)&=\epsilon t^3+\phi t^2+\gamma t+\eta,
\end{aligned}
\]

and imposes the two equations at the **same parameter**:

\[
x(t)-\xi(t)=0,\qquad y(t)-\psi(t)=0.
\]

The displayed coefficient polynomial is an expanded eliminant for this
simultaneous univariate-root problem. The implementation reconstructs it
structurally through the degree-aware Sylvester resultant rather than
hard-coding the long expansion.

## Exact construction

Write the coordinate differences in ascending coefficient order,

\[
P(t)=p_0+p_1t+p_2t^2+p_3t^3,\qquad
Q(t)=q_0+q_1t+q_2t^2+q_3t^3.
\]

For nonzero polynomials of degrees \(m\) and \(n\), the resultant is the
determinant of the \((m+n)\times(m+n)\) Sylvester matrix. Therefore

\[
\operatorname{Res}_t(P,Q)=0
\]

if and only if \(P\) and \(Q\) have a common root over the algebraic
closure. Leading zero coefficients are trimmed before constructing the
matrix, so lower-degree inputs are treated at their actual degrees.

All arithmetic uses fractions.Fraction. Floating-point and Boolean
coefficients are rejected.

## API

- polynomial_resultant(first, second) computes the exact univariate
  resultant for coefficient sequences in ascending powers.
- same_parameter_cubic_eliminant(first_x, first_y, second_x, second_y)
  computes the coordinate differences and returns a SameParameterEliminant
  containing the exact resultant and status.

The paper writes cubic coefficients in descending order. Thus
\(at^3+bt^2+ct+d\) is passed as (d, c, b, a).

The result status is common_root, no_common_root, or all_parameters.
Explicit zero-polynomial and nonzero-constant cases are handled separately.

## What the resultant does not establish

A zero resultant certifies a common root over the complex numbers; it does
not establish that the common parameter is real, lies in a specified segment,
or corresponds to a geometrically admissible point. Real-root isolation and
interval restrictions are a separate certification layer.

This module does not solve the more general geometric intersection problem
for independently parameterized curves,

\[
x_1(t)-x_2(s)=0,\qquad y_1(t)-y_2(s)=0.
\]

That problem has two parameters and requires bivariate elimination (for
example, a resultant or Groebner-basis construction) followed by real-domain
analysis. The uploaded quadratic and cubic eliminant papers use the
same-parameter formulation.

## Verification

Tests cover common and non-common cubic roots, non-real common roots,
degree-degenerate inputs, zero polynomials, constants, rational coefficients,
input validation, and deterministic cross-checks against SymPy's independent
resultant implementation. SymPy is used only by the test suite; it is not a
runtime dependency.
