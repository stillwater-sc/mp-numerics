# Accuracy on structured matrices

The matrices are tridiagonal, band, Hessenberg, periodic and arrow matrices of size 24 × 24, with columns
of similar size and with columns graded over up to 16 decades. Both methods skip the zeros
([fill-in and operation counts](cost.md)).

![Worst backward and orthogonality errors on structured matrices](../../figures/report_band_errors.svg)

**Figure 1.** Worst errors over all structured matrices.

Both methods are normwise backward stable in every floating-point, posit, takum and
logarithmic type. The backward error is at most 5.1 eps for Householder and 4.4 eps for Givens, and the
orthogonality error at most 29 and 18 eps. In most types the backward error is smaller than for
[dense matrices](../factorization/backward-error.md) of size 16 × 16, although these matrices are larger. Each entry takes part in
fewer operations. Neither method fails on any matrix, in fixed point included.

**Givens is slightly more accurate where its rotations are few.** On tridiagonal, Hessenberg and
arrow matrices its errors are smaller by a factor of about 1.5 to 2 in the median type. On band matrices with
four diagonals on each side there is no difference.

**Table 1.** Worst errors by structure in eps, for Householder (H) and Givens (G).

| type | matrix | backward, H | G | orthogonality, H | G |
|---|---|---|---|---|---|
| double | tridiagonal | 1.3 | 0.9 | 9.2 | 6.9 |
| double | band | 1.6 | 1.5 | 11 | 12 |
| double | arrow | 2.0 | 1.3 | 17 | 9.6 |
| posit<64,2> | tridiagonal | 1.2 | 0.7 | 9.7 | 6.5 |
| posit<64,2> | band | 1.6 | 1.6 | 13 | 12 |
| posit<64,2> | arrow | 2.0 | 1.2 | 19 | 8.7 |
| fixpnt<32,16,sat> | tridiagonal | 4.6 | 2.9 | 18 | 13 |
| fixpnt<32,16,sat> | band | 8.3 | 7.5 | 32 | 31 |
| fixpnt<32,16,sat> | arrow | 20 | 6.1 | 79 | 23 |

The difference is largest in fixed point on arrow matrices, where a reflector has many small entries. The likely
reason is that a fixed-point type holds these with few significant digits.

## Columnwise error

The structure does not change what was found for dense matrices. On graded columns posits lose
[columnwise stability](../factorization/number-systems.md) with either method. In posit<64,2> the
columnwise error reaches about 10⁴ eps. In `double` it stays below 5 eps.
