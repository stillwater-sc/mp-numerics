# Backward error of QR

A factorization is backward stable if the computed factors are the exact factors
of a nearby matrix. Nearby can be measured over the whole matrix or column by
column. In posits the two measures lead to different conclusions.

![Columnwise backward error of Householder QR against condition number](../../figures/report_qr_columnwise.svg)

**Figure 1.** Worst columnwise backward error of Householder QR for 16 × 16
matrices whose columns are of similar size (left) and graded (right).

## IEEE arithmetic

Every method is columnwise stable at every condition number. At n = 16 the worst
columnwise error in the hardware types lies between 5 and 9 eps. Householder QR is slightly more
accurate than Givens QR and the textbook form, by less than a factor of two.

## Posits

When the columns are of similar size, Householder and Givens QR behave as in
IEEE arithmetic, with columnwise errors of 5 to 10 eps in posits of 16 bits or
more.

When the columns are graded, the columnwise error grows with the condition
number, while the normwise error stays near 3 eps. The cause is the tapered
precision of the type. With two exponent bits, a posit loses one fraction bit
each time its magnitude moves away from 1 by a factor of 16. A column of size
1/κ is therefore stored and updated with fewer bits than eps suggests. The
expected growth is proportional to the fourth root of κ, a factor of 10 for every
four decades, which agrees with the measurements.

**Table 1.** Worst columnwise backward error of Householder QR on graded 16 × 16
matrices, in eps. The dash marks a condition number beyond the range tested for the
type.

| type | κ = 1 | κ = 10⁴ | κ = 10⁸ | κ = 10¹² | κ = 10¹⁶ |
|---|---|---|---|---|---|
| double | 4.1 | 4.1 | 3.2 | 5.7 | 5.1 |
| posit<32,2> | 4.4 | 16 | 160 | 2.2×10³ | – |
| posit<64,2> | 4.1 | 16 | 240 | 2.6×10³ | 1.7×10⁴ |

Givens QR shows the same growth. The loss is a property of the type and not of
the method. Takums lose far less, and narrow floating-point formats lose
accuracy for another reason. The [next page](number-systems.md) compares them.

The practical consequence concerns scaling. Columnwise stability is what makes
Householder QR insensitive to the scaling of the columns, and a posit does not
provide it. If the columns of a matrix differ greatly in size, they should be
scaled to similar size before the factorization.

## Fixed point

Fixed point has a constant absolute precision, so a small column has few
significant bits from the start. The columnwise error exceeds 10⁴ eps in
fixpnt<32,16> once the grading reaches four decades. Even for columns of similar
size, it is larger than in the other types, reaching about 170 eps.
