"""Exact lifting of rational resultant projections to real s-fibres."""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction
from .bivariate_eliminant import IndependentParameterEliminant
from .real_roots import RealRootInterval, isolate_real_roots, polynomial_gcd

@dataclass(frozen=True)
class RationalProjectionFiber:
    """Real common-s-root fibre above an exact rational t projection."""
    t: Fraction
    t_projection: RealRootInterval
    s_roots: tuple[RealRootInterval, ...]
    status: str

@dataclass(frozen=True)
class RationalFiberLifting:
    """Lifted rational projections and unresolved algebraic projections."""
    fibers: tuple[RationalProjectionFiber, ...]
    unresolved_t_projections: tuple[RealRootInterval, ...]
    s_interval: tuple[Fraction, Fraction]

def _evaluate(poly: tuple[Fraction, ...], value: Fraction) -> Fraction:
    result = Fraction(0)
    for coefficient in reversed(poly):
        result = result * value + coefficient
    return result

def _specialize(equation, t: Fraction) -> tuple[Fraction, ...]:
    return tuple(_evaluate(coefficient, t) for coefficient in equation)

def lift_rational_projection_roots(
    eliminant: IndependentParameterEliminant,
    s_interval: tuple[int | Fraction, int | Fraction] = (0, 1),
) -> RationalFiberLifting:
    """Lift exact rational t-roots; leave irrational algebraic roots unresolved.

    At rational t, specialize both equations in Q[s], take their exact gcd,
    and isolate all distinct real common s-roots in the closed interval.
    """
    lower, upper = s_interval
    if isinstance(lower, bool) or not isinstance(lower, (int, Fraction)):
        raise TypeError("s interval bounds must be integers or Fraction values")
    if isinstance(upper, bool) or not isinstance(upper, (int, Fraction)):
        raise TypeError("s interval bounds must be integers or Fraction values")
    left, right = Fraction(lower), Fraction(upper)
    if left >= right:
        raise ValueError("s interval must have positive length")
    fibers, unresolved = [], []
    for projection in eliminant.projection_roots:
        if not projection.exact:
            unresolved.append(projection)
            continue
        t = projection.lower
        first = _specialize(eliminant.first_equation, t)
        second = _specialize(eliminant.second_equation, t)
        if not any(first) and not any(second):
            fibers.append(RationalProjectionFiber(t, projection, (), "all_s_values_in_interval"))
            continue
        common = polynomial_gcd(first, second)
        roots = isolate_real_roots(common, left, right) if len(common) > 1 else ()
        status = "certified_real_s_fibers" if roots else "no_real_s_fiber"
        fibers.append(RationalProjectionFiber(t, projection, roots, status))
    return RationalFiberLifting(tuple(fibers), tuple(unresolved), (left, right))
