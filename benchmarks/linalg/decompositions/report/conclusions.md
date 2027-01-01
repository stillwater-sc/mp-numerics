# Conclusions

## Recommendations

1. **Use QR for least squares when the residual is small.** In every
   floating-point type of 16 bits or more, it is usable up to a condition number
   at least ten times that of the normal equations. In the wider types the
   advantage is many decades.
2. **Scale the reflector.** The textbook form is acceptable only in IEEE
   arithmetic. In posits and fixed point it destroys the orthogonality of Q.
3. **Equilibrate the columns before factoring in posits.** Posits do not provide
   the columnwise stability that makes this unnecessary in IEEE arithmetic.
4. **Store the pivot, and do not recompute it.** This costs nothing and avoids
   zero pivots in types with a coarse absolute resolution.
5. **Choose Householder or Givens for reasons other than accuracy.** For dense
   matrices, no significant difference was found.
6. **Check the condition number of the stored matrix in narrow types.** Rounding
   can change the problem more than the algorithm does.

## Method or type

The question posed in the introduction has a different answer for each measure.
Orthogonality is decided by the method, through the scaling of the reflector. The
columnwise backward error on graded matrices is decided by the type. The limit of
a least-squares solution depends on both. In the IEEE types and in posits of 16
bits or more, the type sets eps, and the method and the residual determine
whether the limit is near 1/eps or near its square root. Fixed point falls short
of this: with QR and a zero residual, fixpnt<32,16> is usable up to 10² to 10³,
although its 1/eps is 6.6×10⁴.

## Limits of this study

- The matrices are small, at most 32 × 16. Error constants grow with the
  dimension.
- There are eight samples for each condition number. Worst cases are observed
  values and not bounds, and differences of one decade are not significant.
- Only three of the eight families of number systems in the
  [study of single operators](../../givens_householder/report/methods/number-systems.md)
  are covered.
- Execution time is not considered, because posits and fixed point are emulated
  in software.
