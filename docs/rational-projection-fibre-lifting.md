# Rational projection-fibre lifting

The bivariate resultant isolates real projections in t. This stage lifts
projections represented by exact rational singleton intervals. At t=q, both
original equations are specialized exactly to Q[s]. Their polynomial gcd
contains precisely their common finite s-roots; Sturm isolation certifies all
distinct real roots in the requested closed s-interval.

API: lift_rational_projection_roots(eliminant, s_interval=(0, 1)).

Statuses are certified_real_s_fibers, no_real_s_fiber, and
all_s_values_in_interval. Non-singleton (irrational) t-root intervals are
returned separately as unresolved_t_projections.

This is an exact partial lifting algorithm, not a complete algebraic
intersection solver. It handles specialization-induced degree drops because
specialization precedes gcd computation. It does not yet represent algebraic
numbers, lift irrational t-roots, classify local intersection multiplicity,
or resolve every degenerate resultant. Every reported s-root satisfies both
specialized original equations, not merely the resultant.
