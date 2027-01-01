# Measures and inputs

## Exact measurement

Computed values are read out of the number type as exact floating-point
expansions, and the errors are evaluated on those expansions. A reported error
is therefore the error of the operator that the arithmetic produced, rounded
once to double precision. Logarithmic numbers are the exception: their values
are not binary fractions, so they are read through double precision, which
resolves far more than lns<32,23> does.

## Error measures

| measure | definition |
|---|---|
| orthogonality error | ‖QᵀQ − I‖₂ |
| length error | relative error of the entry stored in place of ‖x‖ |
| annihilation error | size of the second entry of Qx, relative to ‖x‖ |

The **orthogonality error** is the principal measure, and the figures show its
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

| input | vectors | samples |
|---|---|---|
| base | random directions, ‖x‖ = 1 | 10,000 |
| scale sweep | random directions, ‖x‖ = 2ᵏ | 32 per k |
| tail sweep | (±1, ±2⁻ʲ(1 + u)), u random | 32 per j |
| repetition, power | one operator applied k times | 8 operators |
| repetition, product | k operators accumulated | 4 trials |

- The **scale sweep** covers the whole exponent range of each type and exposes
  overflow, underflow and loss of precision far from 1.
- The **tail sweep** makes the second entry progressively smaller, from j = 0 to
  eight binades beyond the type's precision. It exposes the effect of the
  reflector's sign.
- In the **power** test, each operator is applied up to 4,096 times to 16 unit
  vectors, and the deviation is the change in their length. In the **product**
  test, up to 1,024 different operators are accumulated into an 8 × 8 matrix Q,
  as rotations in random planes or reflectors of random vectors of length 8,
  and the deviation is ‖QᵀQ − I‖ in the Frobenius norm.
