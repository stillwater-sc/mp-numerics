# Rounded problems

Before an algorithm runs, the matrix must be stored. In a narrow type this
changes the problem, sometimes more than the algorithm does.

![Condition number of stored Hilbert and Kahan matrices by type](../../figures/report_stored_kappa.svg)

**Figure 1.** Condition number of three ill-conditioned matrices after rounding
into each type, against that of the generated matrix. For Kahan's matrix the
median of eight samples is shown, and *singular* means that at least one sample
became singular.

## Ill-conditioned matrices do not survive rounding

A matrix with a condition number far above 1/eps cannot be represented faithfully.
Rounding perturbs its smallest singular values by about eps, which usually
replaces it by a better-conditioned neighbour. The 16 × 8 Hilbert matrix has a
condition number of 6.5×10⁸. Stored as posit<16,2> it has one of 8.0×10⁴, and as
fixpnt<16,8> one of 720.

Kahan's matrix has very small entries. In fixed point and in narrow formats, a
column or row of them can round to zero or become dependent on the others, and the
stored matrix is singular.

## Consequences for the errors reported

A solver can only solve the stored problem. The forward errors in this report
are therefore measured against the solution of that problem. A small forward
error does not imply that the original problem has been solved: that requires a
type whose precision matches the condition number of the data.

**Table 1.** Forward error on the 16 × 8 Hilbert matrix with zero residual,
against the exact solution of the stored problem. A dash marks a breakdown of the
Cholesky factorization.

| type | stored κ | Householder | Givens | normal eq. |
|---|---|---|---|---|
| float | 3.9×10⁸ | 0.67 | 2.0 | – |
| double | 6.5×10⁸ | 2.5×10⁻⁹ | 6.8×10⁻⁹ | – |
| long double | 6.5×10⁸ | 1.4×10⁻¹² | 4.4×10⁻¹² | 9.9×10⁻³ |
| posit<16,2> | 8.0×10⁴ | 1.3 | 0.76 | – |
| posit<32,2> | 6.6×10⁸ | 0.14 | 0.0099 | – |
| posit<64,2> | 6.5×10⁸ | 6.0×10⁻¹¹ | 1.2×10⁻¹⁰ | 0.17 |

The table also confirms the limits found for matrices with
[prescribed condition numbers](conditioning.md). The normal equations break down
in `double`, where QR still delivers eight digits.
