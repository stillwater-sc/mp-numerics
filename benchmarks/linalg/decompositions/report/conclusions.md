# Conclusions

## Recommendations

1. **Use QR for least squares when the residual is small.** In every
   floating-point type of 16 bits or more, it is usable up to a condition number
   at least ten times that of the normal equations. In the wider types the
   advantage is many decades.
2. **Choose the precision from the condition number.** For QR and a small residual,
   a floating-point type needs an eps of about 1/(100 κ).
3. **Scale the reflector.** The textbook form is acceptable only in IEEE-like types
   of 32 bits or more. Elsewhere it can destroy the orthogonality of Q.
4. **Equilibrate the columns before factoring in posits or in formats with a narrow
   exponent range.** These do not provide the columnwise stability that makes this
   unnecessary in `float` and `double`.
5. **Store the pivot, and do not recompute it.** This costs nothing and avoids
   zero pivots in types that round small products to zero.
6. **Choose Householder or Givens for reasons other than accuracy.** For dense
   matrices, no significant difference was found. For structured ones Givens is more accurate
   by a factor of about two in some cases.
7. **Use the structure, whichever method applies it.** In band matrices both methods create the same
   fill-in, and their costs differ by a factor of about two at most. Givens is clearly better where one
   column is dense and the rest are not, as in an arrow matrix.
8. **Check the condition number of the stored matrix in narrow types.** Rounding
   can change the problem more than the algorithm does.
9. **Use the Schur form in any floating-point type or posit, but not in fixed
   point.** Elsewhere its backward error is a modest multiple of eps. In fixed point
   the iteration can fail to converge, even for an orthogonal matrix.
10. **Use one-sided Jacobi when small singular values matter.** For columns of very different
   size it computes them to high relative accuracy, and Golub–Kahan does not. In posits,
   the accuracy still falls with the size of the column.
11. **Accumulate the right singular vectors in a wider type when A is held in 8 bits.** In
    the 8-bit type itself one-sided Jacobi leaves them without useful orthogonality, and
    those of Golub–Kahan are also inaccurate.
12. **Test an iteration in narrow and tapered types, and not only in IEEE formats.** The
    defects found here were hidden, or nearly so, in `float` and `double`.

## Method or type

Whether the method or the type sets the limit has a different answer for each measure.
Orthogonality is decided by the method, through the scaling of the reflector. The
columnwise backward error on graded matrices is decided by the type. The limit of
a least-squares solution depends on both. In floating-point types of 16 bits or
more, the type sets eps, and the method and the residual determine
whether the limit is near 1/eps or near its square root. Fixed point falls short
of this: with QR and a zero residual, fixpnt<32,16> is usable up to 10² to 10³,
although its 1/eps is 6.6×10⁴.

## Limits of this study

- The matrices whose errors are measured are small, at most 32 × 16, or 24 × 24 if structured. Error
  constants grow with the dimension. Only the operation counts extend to 256 × 256.
- There are eight samples for each condition number. Worst cases are observed
  values and not bounds, and differences of one decade are not significant.
- `qd` and cfloat<256,19> are tested up to a condition number of 10⁴⁰, far below
  their 1/eps.
- The eigenvalues themselves are not compared with reference values. The backward and
  orthogonality errors of the Schur form are measured.
- Execution time is not considered, because posits and fixed point are emulated
  in software.
