# Number systems compared

Graded matrices separate the number systems. Their small columns test whether a
type keeps its relative precision away from 1, which neither its width nor its
eps reveals.

![Columnwise backward error on graded matrices for tapered and narrow-range types](../../figures/report_qr_number_systems.svg)

**Figure 1.** Worst columnwise backward error of Householder QR on graded 16 × 16
matrices, for types with tapered precision (left) and with a narrow exponent
range (right). `float` is shown for comparison.

## Posits and takums

Posits and takums both hold fewer significant bits as a magnitude moves away
from 1, but at different rates. A posit with two exponent bits loses one bit for
each factor of 16. A takum loses bits with the logarithm of the exponent, so
that most of its loss occurs close to 1 and little is added far away.

Takums are therefore slightly less accurate than posits for mild grading, and far
more accurate for strong grading.

**Table 1.** Worst columnwise backward error of Householder QR on graded 16 × 16
matrices, in eps. A dash marks a condition number beyond the range tested for the
type.

| type | κ = 1 | κ = 10⁴ | κ = 10⁸ | κ = 10¹² | κ = 10¹⁶ |
|---|---|---|---|---|---|
| posit<32,2> | 4.4 | 16 | 160 | 2.2×10³ | – |
| takum<32> | 5.9 | 26 | 33 | 110 | – |
| posit<64,2> | 4.1 | 16 | 240 | 2.6×10³ | 1.7×10⁴ |
| takum<64> | 6.0 | 20 | 32 | 71 | 84 |

## Narrow exponent ranges

With five exponent bits, the normal numbers of cfloat<16,5> end at 6.1×10⁻⁵.
Once the grading reaches 10⁵, the small columns consist of subnormal numbers,
which have an absolute precision like that of fixed point, and the columnwise
error grows with the grading.

Without subnormals the entries below this limit become zero, and the error rises
from a grading of 10² on. lns<16,10>, which has a similar range and no subnormals,
behaves in the same way from 10³ on.

cfloat<24,8> has the exponent range of `float`. Although it is only 8 bits wider
than cfloat<16,5>, its error does not grow at all. For a graded matrix, the
exponent bits matter as much as the precision.

## Size and variant of a cfloat

From 24 to 256 bits, the cfloats are all columnwise stable, with errors of 4 to
9 eps for the scaled reflector and for Givens rotations. In units of
eps the error does not depend on the width. cfloat<32,8> and cfloat<64,11> reproduce every result of `float` and
`double` exactly.

The three variants (with subnormals, without them, and saturating) give identical
results from 32 bits on. At 24 bits, omitting subnormals changes one result. The
variant matters at 8 and 16 bits only, where the exponent range is as short as
the range of the data.

## Logarithmic numbers and multi-component types

- **lns<32,23>** is as accurate as `float`, with a columnwise error of up to 7 eps.
- **`dd`** stays below 6 eps, and **`qd`** below 1 eps, because their arithmetic is
  usually more accurate than the stated eps.
