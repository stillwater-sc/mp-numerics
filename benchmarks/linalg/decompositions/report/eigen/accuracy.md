# Accuracy of the Hessenberg and Schur forms

Both decompositions are similarity transformations A = QBQᵀ with an orthogonal Q.
For the Hessenberg form, B is zero below its first subdiagonal and is reached by a
fixed sequence of reflectors. For the real Schur form, B is quasi-triangular, and its
diagonal blocks hold the eigenvalues. It is reached from the Hessenberg form by the
QR iteration, whose length depends on the matrix. In theory both are normwise
backward stable.

## Results by type

![Worst backward and orthogonality errors of the Hessenberg and Schur forms](../../figures/report_schur_errors.svg)

**Figure 1.** Worst errors over all 16 × 16 test matrices on which the iteration
converged. All matrices converge in every type but fixed point
([convergence](convergence.md)).

The Hessenberg form is accurate in every type. It takes a short, fixed sequence of the
scaled reflectors that QR uses, and its backward error stays within 6 eps in the IEEE-like
types, posits and lns, and within 9 eps in takums.

The iteration adds many more transformations, and their rounding errors accumulate. In
the types of 24 bits or more, fixed point excepted, the error of the Schur form is two to
six times that of the Hessenberg form. Posits of 32 and 64 bits are
as accurate as IEEE-like types of the same size, when both are measured in their own
eps. Takums are less accurate by a factor of up to about two.

**Table 1.** Worst errors for 16 × 16 matrices, in eps: the backward error E and the
orthogonality error O of each form.

| type | E, Hessenberg | E, Schur | O, Hessenberg | O, Schur |
|---|---|---|---|---|
| double | 3.9 | 14 | 11 | 38 |
| cfloat<16,5> | 2.6 | 8.6 | 10 | 49 |
| posit<16,1> | 5.4 | 13 | 13 | 135 |
| posit<64,2> | 4.3 | 13 | 10 | 41 |
| takum<64> | 8.5 | 18 | 19 | 49 |
| lns<16,10> | 3.4 | 28 | 11 | 124 |
| fixpnt<16,8,sat> | 27 | 64 | 35 | 246 |
| fixpnt<32,16,sat> | 30 | 221 | 32 | 346 |

Two groups stand out. In posit<16,1> and lns<16,10> the orthogonality of the Schur
form is worst on strongly graded matrices, where most eigenvalues are tiny and
little precision or range is left for them. In fixed point a rounding error is absolute. It is
as large for the small entries of Q as for the large ones, and the errors exceed
those of the floating-point types several times.

## Effect of the condition number

![Backward error of the Schur form against the condition number](../../figures/report_schur_kappa.svg)

**Figure 2.** Worst backward error of the Schur form of 16 × 16 matrices.

The backward error does not grow with the condition number, and grading the columns
does not increase it. This differs from the
[columnwise error of QR](../factorization/number-systems.md), which grows by many
orders of magnitude in posits. The difference lies in the measure. Transformations
from the right mix the columns of A, so a similarity reduction has no columnwise
bound to lose. Only the normwise error is meaningful, and tapered precision does
not harm it.

A small backward error does not imply accurate eigenvalues. An eigenvalue that
is sensitive to perturbations of A, or that is far smaller than ‖A‖, can have a large
relative error in every type.
