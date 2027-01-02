# Orthogonality of Q

The orthogonality of Q does not depend on the condition number of A in theory,
only on the accuracy of the individual operators. The form of the reflector is
therefore decisive.

![Worst orthogonality error of Q for three QR methods](../../figures/report_qr_orthogonality.svg)

**Figure 1.** Worst orthogonality error of Q over all 16 × 16 test matrices.

## Scaled reflectors and rotations

With the scaled reflector or with Givens rotations, Q is orthogonal to within 20
eps in the IEEE-like types and posits of 16 bits or more, and within 40 eps in
every type. This holds for every class of matrix, including graded ones:
unlike the columnwise backward error, orthogonality is not affected by the
tapered precision of posits.

## The textbook reflector

The textbook reflector forms v and vᵀv without scaling. In the IEEE-like types of
32 bits or more this costs less than a factor of two. Elsewhere the squares fall
where few bits remain, and orthogonality is lost, even for matrices with columns
of similar size. In cfloat<16,5> the squares become subnormal or zero. In posits
the loss grows with the width of the type, because a wider posit has a wider
range and hence more bits to lose. Takums lose far less.

**Table 1.** Worst orthogonality error of the textbook reflector for 16 × 16
matrices, in eps.

| type | similar columns | graded columns |
|---|---|---|
| double | 15 | 15 |
| cfloat<16,5> | 6.8×10³ | 2.0×10³ |
| posit<16,2> | 350 | 3.5×10³ |
| posit<32,2> | 1.1×10⁵ | 7.8×10⁵ |
| posit<64,2> | 3.3×10⁹ | 1.2×10¹⁰ |
| takum<64> | 520 | 410 |
| fixpnt<16,8,sat> | 4.7×10³ | 3.1×10³ |
| fixpnt<32,16,sat> | 6.0×10⁵ | 3.1×10⁵ |

The study of single operators observed the same effect for
[one unscaled reflector](../../../givens_householder/report/reflectors/range.md).
These results show that it carries over to the factorization in full.
