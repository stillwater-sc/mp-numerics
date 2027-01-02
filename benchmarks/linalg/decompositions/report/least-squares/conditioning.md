# Conditioning and method

The classical theory distinguishes two cases [1, Section 5.3]. If the residual is
small, the error of a QR solution is proportional to κ, and that of the normal
equations to κ². If the residual is large, the problem itself is sensitive to κ²,
and the choice of method matters little.

![Forward error against condition number for three methods in three types](../../figures/report_lstsq_error.svg)

**Figure 1.** Worst forward error against the condition number of the stored
matrix, for 32 × 16 problems. The black lines show κ·eps and κ²·eps, and the
grey line marks an error of 10%. Points at which a sample failed are omitted,
which ends the curves of the normal equations.

## The two cases in practice

Figure 1 shows both cases in all three families of types. With a zero residual,
the QR methods follow κ·eps and the normal equations follow κ²·eps. With a large
residual, all methods follow κ²·eps.

The limits of use follow directly:

- **Zero residual.** QR is usable up to κ of about 1/eps: 10¹⁵ in `double` and 10⁸
  in posit<32,2>. The normal equations are usable up to 10⁷ and 10³.
- **Large residual.** QR is usable up to 10⁸ in `double` and 10⁴ in posit<32,2>,
  no more than one decade beyond the normal equations.

The [next page](precision.md) shows that the same rule holds for nearly every type.

Beyond their limit, the normal equations fail visibly. AᵀA is no longer positive
definite in the type, and the Cholesky factorization breaks down.

## Householder and Givens

The two QR methods reach condition numbers within one decade of each other in
every type and for both problem sizes. Neither is consistently better: Householder
QR reaches one decade further in `float`, and Givens QR one decade further in
posit<16,2>. With [eight samples per decade](../methods/measures.md#usable-range),
differences of this size are not significant.

For dense matrices, accuracy is therefore no reason to prefer one over the other.
Banded and sparse matrices, where rotations preserve zeros that reflectors
destroy, are the subject of a later part of the series.

## Narrow types

- **The 8-bit types**, posit<8,2> and cfloat<8,4>, do not reach an error of 10% at
  any condition number.
- **The 16-bit floating-point types** are usable up to 10² to 10³ with QR and a zero
  residual, and up to 10 to 10² with a large one.
- **fixpnt<16,8>** is usable only for κ close to 1.
- **fixpnt<32,16>** is usable up to 10² to 10³ with QR and a zero residual,
  although 1/eps is 6.6×10⁴. Its absolute precision, and not the method, is the
  limit.

## Reference

[1] G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins
University Press, 2013.
