# Measures and inputs

## Exact measurement

Computed values are read out of the number type as exact floating-point
expansions, and the errors are evaluated on those expansions. A reported error
is therefore the error of the operator that the arithmetic produced, rounded
once to double precision. Logarithmic numbers are the exception: their values
are not binary fractions, so they are read through double precision, which
resolves far more than lns<32,23> does.

## Error measures

- **Orthogonality error:** ‖QᵀQ − I‖₂.
- **Length error:** the relative error of the entry stored in place of ‖x‖.
- **Annihilation error:** the size of the second entry of Qx, relative to ‖x‖.

The orthogonality error is the principal measure, and the figures show its
largest value over all samples of an input.

Errors are expressed in units of **eps**, the distance from 1 to the next larger
value of the type. Two cautions apply. Posits and takums are coarser below 1
than at 1, so rounding alone can cost a few eps. Double-double and quad-double
hold slightly more precision than their stated eps, so their errors can fall
below 1 eps.

An operator **fails** on an input if a result is infinite or NaN, or if the
orthogonality or annihilation error exceeds both 1/2 and 16 eps. The second
bound matters only for the 8-bit types. The **usable range** of an operator is
the range of input magnitudes over which no sample fails.

## Inputs

- The **base** input consists of 10,000 random directions with ‖x‖ = 1.
- The **scale sweep** uses random directions with ‖x‖ = 2ᵏ, 32 for each k. It
  covers the whole exponent range of each type and exposes overflow, underflow
  and loss of precision far from 1.
- The **tail sweep** uses x = (±1, ±2⁻ʲ(1 + u)) with u random, 32 for each j. The
  second entry becomes progressively smaller, from j = 0 to eight binades beyond
  the type's precision. This exposes the effect of the reflector's sign.
- In the **power** test, each of 8 operators is applied up to 4,096 times to 16 unit
  vectors, and the deviation is the change in their length. In the **product**
  test, up to 1,024 different operators are accumulated into an 8 × 8 matrix Q,
  as rotations in random planes or reflectors of random vectors of length 8,
  and the deviation is ‖QᵀQ − I‖ in the Frobenius norm. There are 4 trials.
