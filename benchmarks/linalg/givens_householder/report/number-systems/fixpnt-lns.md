# Fixed point and logarithmic numbers

Fixed-point and logarithmic numbers are opposites with respect to precision. A
fixed-point type has constant absolute precision. A logarithmic type has
constant relative precision over its whole range.

![Orthogonality error of three reflectors in fixpnt and lns](../../figures/report_fixpnt_lns_reflectors.svg)

**Figure 1.** Worst orthogonality error of the three reflectors against the
magnitude of the input, in a 32-bit fixed-point and a 32-bit logarithmic type.
Points in the shaded band are failures.

## Fixed point

In fixed point, a small intermediate has few significant bits. Every
construction that forms one is inaccurate:

- **Max- and safe-scaled rotations** reach 1.6×10⁴ and 1.0×10³ eps in
  fixpnt<32,16,sat>, for inputs well below 1.
- **The Parlett-sign reflector** is inaccurate across the whole range, not only
  at its ends. Its error reaches 2.9×10³ eps on random vectors of unit length,
  the most ordinary input in the study.

The power-of-two rotation stays within 2 eps and the LAPACK-sign reflector
within 4.5 eps. Scaling up a small input is exact in fixed point, and it moves
the input to where the type has its resolution.

Wrapping and saturating arithmetic differ only once a result leaves the range.
The unscaled rotation then fails in both, but the wrapped result bears no
relation to the correct one.

## Logarithmic numbers

Multiplication and division in an lns are additions of logarithms, and the
relative precision does not depend on magnitude. All scaled constructions are
therefore accurate over the whole range. The rotations stay within 1.5 eps and
the reflectors within 3.4 eps, and the sign of the reflector makes no practical
difference.

The unscaled forms remain limited to half the range. Like the formats without
subnormals, an lns has no gradual underflow. Near the bottom of its usable range
the unscaled rotation reaches 5.7×10⁵ eps in lns<32,23>.
