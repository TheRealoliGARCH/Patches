# G1 — General Local Representation Spaces

## Objective

Separate a patch's finite-dimensional representation space from the
interpolation or measurement data used to determine its coefficients. The
construction is not restricted to nine or sixteen degrees of freedom, nor to
polynomial basis functions.

## Local representation

For a patch domain \(\Omega_i\), choose a finite-dimensional space

\[
V_i=\operatorname{span}\{\phi_{i,1},\ldots,\phi_{i,n_i}\}.
\]

A represented object has coefficient vector \(\mathbf a_i\):

\[
S_i=\sum_{j=1}^{n_i}a_{ij}\phi_{i,j}.
\]

A linear functional \(\ell_{i,r}\in V_i^*\) is represented in the chosen
basis by the row

\[
m_{i,rj}=\ell_{i,r}(\phi_{i,j}).
\]

Collecting the rows gives \(M_i\mathbf a_i=\mathbf d_i\).

## Solvability

The data are consistent exactly when they lie in the range of \(M_i\).
When consistent, the solution set is affine:

\[
\mathbf a_i=\mathbf a_{i,0}+\ker M_i.
\]

Its dimension is \(n_i-\operatorname{rank}(M_i)\). Uniqueness holds exactly
when the matrix has full column rank. In particular, a square full-rank
interpolation matrix gives unisolvence.

An underdetermined system is retained as an affine family. The implementation
does not silently select one member of that family.

## Implementation

The module src/g9prsf/local_spaces.py provides:

- FiniteDimensionalSpace: ordered basis labels and dimension checks;
- LinearFunctional: exact dual-coordinate weights;
- solve_interpolation: exact rational RREF, consistency checks, one
  particular solution and a basis for the nullspace;
- evaluate_functional: exact evaluation on coefficient coordinates.

The basis labels are intentionally abstract. Polynomial, Hermite, spline,
finite-element and rational bases can use the same linear-algebra interface
once their functionals have been evaluated on the basis.

## Exact example

The cubic Hermite space \(P_3=\operatorname{span}\{1,t,t^2,t^3\}\) with
endpoint values and endpoint first derivatives has interpolation matrix

\[
M=
\begin{pmatrix}
1&0&0&0\\
0&1&0&0\\
1&1&1&1\\
0&1&2&3
\end{pmatrix},
\qquad \det M=1.
\]

The tests verify its exact solution, an underdetermined three-coefficient
example with one free direction, rejection of inconsistent data, and
dimension validation.

## Scope and cautions

This module handles finite-dimensional linear representation and linear
functionals. It does not yet implement automatic evaluation of arbitrary
basis functions, spline knot insertion, NURBS weights, nonlinear constraints,
or global interface compatibility. Those belong to subsequent stages and
must preserve the distinctions between representation, coordinate
transformation and compatibility.
