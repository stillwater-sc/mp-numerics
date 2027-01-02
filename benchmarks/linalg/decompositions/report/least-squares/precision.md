# Reach and precision

The [usable range](../methods/measures.md#usable-range) of a method can be
predicted from the precision of the type alone, for most number systems and over
30 orders of magnitude.

![Largest usable condition number against the reciprocal of eps for all types](../../figures/report_lstsq_precision.svg)

**Figure 1.** Largest condition number with an error of at most 10%, against 1/eps,
for 32 × 16 problems. Each marker is one type. The 8-bit floating-point types do
not appear, because they reach this accuracy at no condition number. The variants
of a cfloat share the marker of their base type.

## A common rule

- **Small residual.** The reach of QR follows 1/eps, and that of the normal
  equations its square root.
- **Large residual.** Both follow the square root.

In floating-point types of 16 bits or more, the reach of Householder QR lies within
two decades of this prediction. The rule holds for IEEE-like formats, posits,
takums, logarithmic numbers and `dd` alike. These matrices have columns of similar
size, so the differences seen on
[graded matrices](../factorization/number-systems.md) play no part.

**Table 1.** Largest condition number with an error of at most 10%, for 32 × 16
problems with zero residual.

| type | 1/eps | Householder | Givens | normal eq. |
|---|---|---|---|---|
| cfloat<16,5> | 1.0×10³ | 10² | 10² | 10¹ |
| float | 8.4×10⁶ | 10⁷ | 10⁶ | 10³ |
| double | 4.5×10¹⁵ | 10¹⁵ | 10¹⁵ | 10⁷ |
| cfloat<128,15> | 5.2×10³³ | 10³³ | 10³⁴ | 10¹⁶ |
| dd | 4.1×10³¹ | 10³¹ | 10³² | 10¹⁶ |
| posit<32,2> | 1.3×10⁸ | 10⁸ | 10⁸ | 10³ |
| posit<64,2> | 5.8×10¹⁷ | 10¹⁶ | 10¹⁷ | 10⁸ |
| takum<64> | 5.8×10¹⁷ | 10¹⁷ | 10¹⁷ | 10⁸ |
| lns<32,23> | 1.2×10⁷ | 10⁶ | 10⁷ | 10³ |
| fixpnt<32,16,sat> | 6.6×10⁴ | 10³ | 10² | 10¹ |

## Fixed point

Fixed point falls short by about two decades. The eps of fixpnt<32,16> is its
resolution, 1.5×10⁻⁵, but this is an absolute quantity. Entries smaller than 1, of
which these matrices consist, have a lower relative precision.

## Choosing a type

The rule can be read in reverse. To solve a least-squares problem with condition
number κ and a small residual by QR, a floating-point type needs an eps of about
1/(100 κ), which allows for the margin of two decades. The normal equations need
about 1/(1000 κ²), or roughly twice the number of significant bits.
