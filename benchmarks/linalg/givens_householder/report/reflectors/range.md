# Usable range of reflectors

![Usable part of the exponent range for three constructions of the reflector](../../figures/report_reflector_range.svg)

**Figure 1.** Usable range of each reflector in ten representative types. The
grey bar is the full exponent range of the type; the coloured part is where no
sample fails.

## The effect of scaling

The textbook reflector forms its sum of squares without scaling, and it is
limited to the middle half of the range for the same reason as the
[unscaled rotation](../rotations/range.md). In posits its usable range is
narrower still: exponents −49 to 49 in posit<32,2>, against −60 to 60 for the
unscaled rotation.

The Parlett-sign and LAPACK-sign reflectors scale their input. They are usable
over the whole range in 74 of the 81 types.

## The top binade of narrow formats

The seven exceptions are E4M3 and E5M2 without saturation, in three variants
each, and cfloat<16,5> in its IEEE variant. There, samples overflow in the last
binade, and with Parlett's sign in the last two or three binades of E5M2. Scaling cannot prevent this, because a value that the
reflector has to form, ‖x‖ itself or the dot product in its application, exceeds
the largest value of the type.

**Table 1.** Largest usable exponent of the LAPACK-sign reflector, and the
largest exponent of the type.

| format | IEEE | nosub | sat | maxexp |
|---|---|---|---|---|
| cfloat<8,4> | 6 of 7 | 6 of 7 | 7 of 7 | 7 of 8 |
| cfloat<8,5> | 14 of 15 | 14 of 15 | 15 of 15 | 15 of 16 |
| cfloat<16,5> | 14 of 15 | 15 of 15 | 15 of 15 | 16 of 16 |

Saturation avoids the infinity but not the error, which is then finite. Its
consequences are examined under
[repeated application](../repeated-application.md). Using the top exponent for
values moves the limit up by one binade. In cfloat<16,5> this is enough for
every sample to succeed.
