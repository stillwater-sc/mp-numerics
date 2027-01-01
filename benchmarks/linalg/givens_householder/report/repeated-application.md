# Repeated application

Factorizations and iterative methods apply many operators in sequence. Two
extremes are measured: applying one operator k times to a vector, and
accumulating k different operators into a matrix.

![Growth of the deviation with the number of applications](../figures/report_repeat_growth.svg)

**Figure 1.** Worst deviation against the number of applications k, for the
power-of-two rotation and the LAPACK-sign reflector in six types. The dotted and
dashed lines show growth proportional to k and to √k.

## One operator applied repeatedly

A rounded rotation stretches or shrinks every vector by a fixed factor of about
1 + (c² + s² − 1)/2. Applied k times, the factor compounds, and the error grows
linearly in k. This holds in every number system, and the constructions perform
similarly, because their errors at ordinary magnitudes are similar. After 4,096
applications the median deviation over the types of 16 bits or more is
1.5×10³ eps for the power-of-two rotation, and the largest is 3.3×10⁴ eps.

A reflector is its own inverse, so successive errors can cancel. Whether they do
depends on the individual operator and on the type. In Figure 1, the deviation
levels off in posit<32,2>, takum<32> and fixpnt<32,16,sat> and grows linearly in
the other three types.

## Different operators accumulated

When the operators differ, their errors are largely independent, and growth is
much slower. After 1,024 operators the deviation is between 20 and 520 eps in
every construction and every type of 16 bits or more, with the exception of
quad-double, which stays near 1 to 3 eps.

Eight-bit types are not adequate for this task. The best result among them is
230 eps, in takum<8> with the power-of-two rotation. This corresponds to an
absolute error of about 29 for a matrix that should be orthogonal.

## Saturation conceals overflow

A slightly expansive operator, applied often enough, makes a vector grow until
it overflows. How this appears depends on the format.

![Deviation reported by three variants of the narrow cfloats](../figures/report_repeat_overflow.svg)

**Figure 2.** Worst deviation over the trials that stayed finite, for three
variants of the narrow cfloats. A cross marks a value of k at which at least one
trial overflowed. The curves fall where the worst trials are lost to overflow
and no longer counted.

- In the **IEEE** variant, the overflowed trials end at infinity and can be
  detected.
- With **saturation**, the same trials end at the largest value. The result is
  finite and wrong, by 2.7×10⁵ eps for the rotation in cfloat<8,5,sat> and by
  3.9×10⁶ eps for the reflector in cfloat<16,5,sat>. Nothing in the value
  indicates it.
- Using the **top exponent** for values lets a trial grow for slightly longer
  before it overflows.
