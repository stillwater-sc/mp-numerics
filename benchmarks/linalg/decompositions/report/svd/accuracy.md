# Accuracy of the singular value decomposition

The singular value decomposition A = USVᵀ has two classical algorithms. One-sided
Jacobi rotates pairs of columns of A until all are orthogonal. Golub–Kahan
reduces A to bidiagonal form with reflectors and then applies a QR iteration
([algorithms](../methods/algorithms.md)). In IEEE arithmetic both are normwise backward
stable.

## Results by type

![Worst backward and orthogonality errors of two singular value decompositions](../../figures/report_svd_errors.svg)

**Figure 1.** Worst errors over all 16 × 16 test matrices on which the iteration
converged. Golub–Kahan fails to converge for some matrices in fixed point, and for one
in cfloat<16,5,nosub> ([convergence](convergence.md)).

Both methods are backward stable in every floating-point, posit, takum and logarithmic
type. Jacobi has a backward error of at most 10 eps in these types, and Golub–Kahan of at
most 16 eps.

They divide the remaining errors differently. Jacobi gives the more orthogonal U in
nearly every type, because each column of U is a column of the rotated matrix,
normalized. V is the accumulated product of all rotations, and is less orthogonal than that of
Golub–Kahan.

**Table 1.** Worst errors for 16 × 16 matrices, in eps: the backward error E and the
orthogonality errors of U and V, for Jacobi (J) and Golub–Kahan (GK).

| type | E, J | E, GK | U, J | U, GK | V, J | V, GK |
|---|---|---|---|---|---|---|
| double | 4.5 | 9.2 | 6.9 | 25 | 73 | 22 |
| cfloat<8,4> | 3.4 | 6.4 | 6.4 | 14 | 110 | 15 |
| cfloat<16,5> | 3.1 | 9.1 | 7.5 | 17 | 73 | 16 |
| posit<8,2> | 2.8 | 7.1 | 6.6 | 14 | 79 | 16 |
| posit<16,1> | 7.8 | 9.5 | 8.5 | 22 | 67 | 22 |
| posit<64,2> | 5.3 | 8.9 | 8.0 | 27 | 66 | 24 |
| takum<64> | 9.6 | 13 | 10 | 40 | 74 | 33 |
| lns<16,10> | 7.8 | 9.7 | 19 | 21 | 96 | 22 |
| fixpnt<32,16,sat> | 103 | 30 | 28 | 81 | 377 | 72 |

The singular values themselves are accurate to within about 14 eps of the largest one in
both methods and in every type compared but fixed point, where Jacobi errs by up to 26 eps.

## Right singular vectors in 8-bit types

An error in eps has to be read together with eps. In `double` a V that is orthogonal to
73 eps is orthogonal to 14 digits. In cfloat<8,4> eps is 1/8, and the worst V, at 110
eps, has no useful orthogonality. The cause is the number of rotations. Each one adds a rounding error to V,
and for a 16 × 16 matrix a single sweep applies up to 120 of them.

Golub–Kahan uses fewer transformations and keeps V within 16 eps. This too is a large error in an 8-bit type.
When V is needed, it should be accumulated in a wider type than the one that holds A.
