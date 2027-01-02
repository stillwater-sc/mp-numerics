# Small singular values

A backward stable method computes every singular value to within a few eps of the
*largest* one. A singular value near eps σ₁ can then have no correct digit. One-sided
Jacobi promises more. If A = BD with a diagonal D and a well-conditioned B, it
computes every singular value to high *relative* accuracy, however small [1]. Graded
matrices have this form.

## Results

![Relative error of the smallest singular value against the condition number](../../figures/report_svd_small.svg)

**Figure 1.** Worst relative error of the smallest singular value of 16 × 16 matrices.
The dotted line marks an error of 100%.

**Columns of similar size.** Both methods lose accuracy in proportion to the condition
number, in every type. The smallest singular value is lost at about 1/eps, and
neither method has an advantage.

**Graded columns.** The methods separate. In `double`, Jacobi computes the smallest singular value to
about 1 eps at every condition number tested. Golub–Kahan loses accuracy
steadily. Its reflectors mix the columns, and the information in the small ones is
overwritten by rounding errors of the large ones. The steep rise near 1/eps is due to its
convergence test, which discards quantities below 4 eps of the norm.

**Table 1.** Relative error of the smallest singular value of graded matrices, for
Jacobi (J) and Golub–Kahan (GK) at condition number κ.

| type | κ | J | J (eps) | GK |
|---|---|---|---|---|
| cfloat<16,5> | 10⁴ | 5.7×10⁻⁴ | 0.6 | 0.79 |
| posit<16,2> | 10⁴ | 1.6×10⁻³ | 3.3 | 0.53 |
| float | 10⁸ | 9.1×10⁻⁸ | 0.8 | 1.7 |
| posit<32,2> | 10⁸ | 1.2×10⁻⁷ | 16 | 0.32 |
| takum<32> | 10⁸ | 2.0×10⁻⁸ | 2.7 | 0.028 |
| double | 10¹⁶ | 1.8×10⁻¹⁶ | 0.8 | 0.010 |
| posit<64,2> | 10¹⁶ | 1.8×10⁻¹⁵ | 1000 | 9.8×10⁻¹⁰ |
| takum<64> | 10¹⁶ | 1.6×10⁻¹⁷ | 9.4 | 1.1×10⁻⁶ |

## Effect of tapered precision

The advantage of Jacobi carries over to tapered types, with a limit set by the type.
The smallest singular value is the length of a small column, and a posit holds small
numbers with fewer significant bits. The error in posit<64,2> therefore grows with the grading, to
1000 eps at a condition number of 10¹⁶. This is the same
loss that QR shows in its
[columnwise error](../factorization/number-systems.md), and no algorithm that stores the small
columns in the type can avoid it.

Takums taper more slowly. The error in takum<64> stays below 30 eps at every condition number tested. At a condition number of 10¹⁶ takum<64> is
ten times as accurate as `double`, and posit<64,2> ten times less accurate,
although both have a smaller eps.

## Consequence

For a matrix with columns of very different size, one-sided Jacobi is the method of
choice in every floating-point type tested. A 16-bit float with Jacobi resolves singular values over four
decades to three digits, where Golub–Kahan returns none.

## Reference

[1] J. Demmel and K. Veselić, "Jacobi's method is more accurate than QR", *SIAM J.
Matrix Anal. Appl.*, 13(4), 1992.
