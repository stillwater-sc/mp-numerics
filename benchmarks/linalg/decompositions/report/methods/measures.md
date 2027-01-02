# Measures

## Errors

Errors are measured against the matrix that the type stores, not against the one
that was generated. They describe the algorithm and not the initial rounding of
its input, which is examined
[separately](../least-squares/rounded-problems.md).

- **Normwise backward error:** ‖A − QR‖ / ‖A‖ in the Frobenius norm.
- **Columnwise backward error:** the same ratio for each column of A, of which
  the largest is reported. Higham [1, Theorem 19.4] proves that Householder QR
  bounds it.
- **Orthogonality error:** ‖QᵀQ − I‖ in the Frobenius norm.
- **Forward error:** ‖x − x̂‖ / ‖x‖ for the computed solution x̂, where the
  reference x is computed by QR in quad-double arithmetic.

For the first three, every entry of A − QR and QᵀQ − I is formed exactly, with
floating-point expansions, and rounded once to double precision. The norms are
then computed in double precision, whose rounding error is negligible beside the
quantities measured. Values of an lns are not binary fractions, and are read
through double precision, which is far finer than the types tested.

Backward and orthogonality errors are stated in units of **eps**, the distance
from 1 to the next larger value of the type. Figures and tables give the worst
case over the samples.

## Usable range

A least-squares method is called **usable** up to a condition number κ if every
solution for every smaller condition number also has a forward error of at most
10%. The tests proceed in decades of κ with eight samples each. A difference of
one decade between two methods can therefore be caused by a single sample.

## Failures

A solver can fail to return a solution in three ways, which are counted
separately: a non-finite result, a division by zero in fixed point, and a
breakdown of the Cholesky factorization. Problems whose stored matrix is singular
have no unique solution and are excluded.

## Reference

[1] N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed.,
SIAM, 2002.
