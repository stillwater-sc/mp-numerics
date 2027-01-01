# Posits and takums

Posits and takums have tapered precision: the number of significant bits is
largest for magnitudes near 1 and decreases toward the ends of the range. An
algorithm is accurate in these types only if its intermediate results stay
near 1.

![Worst error against width for posits, takums and cfloats](../../figures/report_tapered_width.svg)

**Figure 1.** Worst orthogonality error over the scale and tail sweeps against
the width of the type, for two rotations and two reflectors. The cfloats shown
are E4M3, binary16, binary32 and binary64. Failures are not included: the
safe-scaled rotation in takum<8> and, at two exponents each, in three posits,
and the reflectors in the top binade of E4M3
and binary16.

## Two constructions degrade with width

The safe-scaled rotation and the Parlett-sign reflector both allow intermediates
far from 1. In a posit, a wider type has a wider range and hence more bits to
lose. The error in eps then increases with width, for the rotation on the scale
sweep and for the reflector on the tail sweep. A 64-bit posit with the
safe-scaled rotation reaches 5×10⁸ eps, although the same construction is
accurate to 2 eps in binary64.

Takums show the same pattern in a much weaker form, because their precision
decreases more slowly toward the ends of the range.

**Table 1.** Worst orthogonality error over the scale sweep, in eps.

| construction | posit<32,2> | takum<32> | posit<64,2> | takum<64> |
|---|---|---|---|---|
| max-scaled | 3.4×10⁷ | 130 | 1.4×10¹⁷ | 120 |
| safe-scaled | 9.1×10³ | 56 | 5.0×10⁸ | 95 |
| power-of-two | 2.0 | 3.7 | 2.0 | 3.7 |
| Parlett sign | 70 | 54 | 34 | 61 |
| LAPACK sign | 4.8 | 7.9 | 4.3 | 7.6 |

The Parlett-sign reflector is far worse on the
[tail sweep](../reflectors/sign.md), where it reaches 8×10⁵ eps in posit<64,2>
and 210 eps in takum<64>.

## Two constructions do not

The power-of-two rotation and the LAPACK-sign reflector keep every intermediate
near or below 1 by construction. Their errors are independent of width and
comparable to those in IEEE-like formats.

## The 8-bit takum

At the 8-bit width, takum<8> has an eps of 1/8. A finite result is counted as
failed only when its error exceeds 2; infinite and NaN results always count as
failures. Most of the distinctions drawn in this report are not resolved at that
precision. It is the only takum in which the safe-scaled rotation fails.
