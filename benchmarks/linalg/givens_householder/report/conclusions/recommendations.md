# Recommendations

## Constructing the operators

1. **Scale by an exact power of two before squaring.** For rotations, this is
   the only form of scaling that was both free of failures and accurate in all
   81 types. For reflectors with LAPACK's sign, it leaves only the overflow in
   the [top binade](../reflectors/range.md) of seven narrow formats. In IEEE
   arithmetic it needs only exponent manipulation and removes the restriction to
   half the range.
2. **Use LAPACK's sign for the reflector.** It bounds every entry of the
   normalized vector by 1 and makes the result insensitive to small tails. The
   diagonal of R then takes either sign. Where a positive diagonal is required,
   it can be restored afterwards.
3. **Do not derive scaling thresholds from the overflow limits alone.** For
   posits and takums, the region of full precision is much smaller than the
   region without overflow, and no limit of the type marks where it ends. In
   double-double and quad-double the smallest normal value does mark it, and
   thresholds derived from that value are sound.

## Choosing a number system

- **IEEE-like formats** of 16 bits or more tolerate any scaled construction that
  avoids a subnormal norm.
- **Posits and fixed point** reward careful construction the most. The best and
  the worst scaled constructions differ by many orders of magnitude.
- **Takums** show the same effects as posits, but the penalty for an unsuitable
  construction is a factor of 10 to 100 rather than several orders of magnitude.
- **Saturating formats** need a separate check for overflow, because their
  results give no sign of it.
- **Eight-bit types** can represent a single operator, but not the accumulated
  product of many.

## Limits of this study

- Except in the accumulation test, operators are built from vectors of length
  two. Longer reflectors add the rounding errors of a longer sum of squares.
- All results are worst cases over finite samples, and not bounds. The scale
  sweep uses 32 samples per exponent, so a worst error can vary by a small
  factor between sample sets.
- Execution time is not considered. All types except the hardware formats are
  emulated in software, and their timings would describe the emulation.
