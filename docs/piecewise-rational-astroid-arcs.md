# Piecewise-rational astroid arcs

## Exact representation

The astroid is parameterized by

    x = a cos^3(theta),   y = a sin^3(theta).

With the half-angle variable t = tan(theta/2),

    cos(theta) = (1-t^2)/(1+t^2),
    sin(theta) = 2t/(1+t^2).

Consequently both coordinates are rational functions of t. Four Möbius
reparameterizations compactify the four cusp-to-cusp arcs to s in [0, 1]:

1. left to bottom: t = -1/s;
2. bottom to right: t = s - 1;
3. right to top: t = s;
4. top to left: t = 1/(1-s).

After clearing removable endpoint factors, each coordinate has a polynomial
numerator and a common strictly positive polynomial denominator. The
implementation stores exact integer coefficients in ascending powers and
evaluates with fractions.Fraction arithmetic.

## API

- `astroid_piecewise_arcs(a)`: four exact rational arcs in counterclockwise
  traversal order.
- `AstroidArc.evaluate(s)`: exact point on an arc for s in [0, 1].
- `AstroidArc.implicit_residual(s)`: exact evaluation of the degree-six
  implicit astroid polynomial at the arc point.
- `AstroidArc.endpoints()`: exact start and end points.
- `astroid_arc_vertices(a)`: the four shared cusp vertices.

## Singularity preservation and joins

The four shared vertices are the exact cusp points. The endpoint of each arc
is the start point of the next arc, including the final-to-first join. The
piecewise representation therefore preserves the four intrinsic singular
vertices instead of replacing them with smoothed regular points.

This is a geometric curve representation, not a scalar patch field. The
ordinary C0/C1/C2 compatibility rules for scalar patch fields must not be
applied indiscriminately to the parameterized curve at a cusp. On each open
regular arc, regularity and approximation quality can be assessed separately;
at the four declared vertices, the cusp signature is assessed using the
singularity diagnostics.

## Scope

This stage is an exact reference cover, not yet a G9-HB16 approximation.
It does not yet produce bicubic patch coefficients, impose regular-arc
Hermite interpolation constraints, or compute approximation error bounds.
Those are the next approximation stage. The rational reference arcs provide
the exact target against which such patches can be tested.
