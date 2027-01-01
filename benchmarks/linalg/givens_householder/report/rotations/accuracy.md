# Accuracy and scaling of rotations

Within its usable range, a rotation should be orthogonal to within a few eps.
Whether it is depends on where its intermediate results fall in the exponent
range, and hence on the form of scaling.

![Orthogonality error of four rotations across the exponent range of six types](../../figures/report_rotation_accuracy.svg)

**Figure 1.** Worst orthogonality error against the magnitude of the input, in
six 32-bit types. Points in the shaded band are failures.

## Max-scaling loses accuracy at the ends of the range

The max-scaled form computes c = a/r from a value of r that has been rounded at
the magnitude of the input. Near the subnormal range of an IEEE type, or far from
1 in a posit, r has few significant bits, and its error passes directly into c.
The orthogonality error reaches 0.25 in absolute terms before the operator is
counted as failed.

Subnormals are the cause in the IEEE-like formats. In every cfloat without
subnormals, the max-scaled rotation is accurate to 2.7 eps over the whole range.

## Safe-scaling protects the range, not the precision

In IEEE-like formats the safe-scaled form meets its design goal: it is accurate
to 2.1 eps over the whole range, from 8 to 256 bits. Its thresholds, however,
describe where a type overflows. Within them it squares the input unscaled. In a
posit, those squares fall where few bits remain, which produces the V-shaped
error in the posit<32,2> panel of Figure 1. The same mechanism appears more
mildly in takums. In
[double-double and quad-double](../number-systems/multi-component.md), where the
smallest normal value marks the end of full precision, the thresholds work as
they do in IEEE arithmetic.

## Power-of-two scaling is accurate everywhere

Scaling by an exact power of two places the squares near 1, where every type
considered here is at its most precise, and adds no rounding error of its own
in floating-point types. It is the only construction that is accurate over the
whole range of all 81 types.

**Table 1.** Worst orthogonality error over the usable range, in eps.

| type | max-scaled | safe-scaled | power-of-two |
|---|---|---|---|
| float | 2.1×10⁶ | 2.0 | 2.0 |
| double | 1.1×10¹⁵ | 1.9 | 1.5 |
| posit<16,2> | 510 | 43 | 1.8 |
| posit<32,2> | 3.4×10⁷ | 9.1×10³ | 2.0 |
| posit<64,2> | 1.4×10¹⁷ | 5.0×10⁸ | 2.0 |
| takum<32> | 130 | 56 | 3.7 |
| lns<32,23> | 1.5 | 1.5 | 1.0 |
| fixpnt<32,16,sat> | 1.6×10⁴ | 1.0×10³ | 1.8 |
| dd | 1.0×10³¹ | 2.0 | 1.8 |

Over all inputs, the power-of-two form stays within 3.9 eps in takums, and within
2.2 eps in every other type.
