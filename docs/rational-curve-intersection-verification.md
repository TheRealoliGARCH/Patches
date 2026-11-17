# Exact rational-parameter intersection verification

The same-parameter routines solve C1(t)=C2(t). This module addresses the
independent-parameter question C1(t)=C2(s).

## API

verify_rational_parameter_pairs(first_x, first_y, second_x, second_y,
candidate_pairs, first_interval=(0, 1), second_interval=(0, 1))

Each coordinate is a polynomial of degree at most three, with exact integer
or Fraction coefficients in ascending-power order. The caller supplies a
finite sequence of rational candidate pairs (t,s). The function evaluates
both curves exactly and retains a pair only when both coordinates agree
exactly and both parameters lie in their respective closed intervals.

Each result includes the common point and the tangent cross product

    x1'(t)y2'(s)-y1'(t)x2'(s).

A nonzero value certifies a transverse intersection of the two regular
parametric branches at that pair. A zero value is labelled
non_transverse_or_singular; it does not distinguish tangency, a singular
parameterization, or coincident curve portions.

## Scope limitation

This is an exact candidate verifier, not an intersection-discovery algorithm.
It is exhaustive only relative to the finite candidate list provided by the
caller. It does not discover rational candidates, isolate irrational
algebraic parameter pairs, perform bivariate elimination, or classify
coincident curve components. A future elimination layer must generate
candidates and then certify them against the original two equations to remove
projection artifacts and handle degree drops.

The implementation uses only int and fractions.Fraction at runtime.
