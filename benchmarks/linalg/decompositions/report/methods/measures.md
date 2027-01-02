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
- **Backward error of a similarity:** ‖AQ − QB‖ / ‖A‖ for A = QBQᵀ. It differs
  from ‖A − QBQᵀ‖ / ‖A‖ by a term of the order of the orthogonality error, which is
  reported separately.
- **Backward error of a singular value decomposition:** ‖AV − US‖ / ‖A‖, for the same
  reason. The orthogonality errors of U and V are reported separately.
- **Error of a singular value:** |σᵢ − σ̂ᵢ|, relative to σ₁ or to σᵢ itself. The reference
  is a one-sided Jacobi decomposition of the stored matrix in quad-double arithmetic. A matrix
  with a singular value below 10⁻⁵⁰ σ₁ counts as singular and has no relative error.
- **Forward error:** ‖x − x̂‖ / ‖x‖ for the computed solution x̂, where the
  reference x is computed by QR in quad-double arithmetic.

For all but the last two, every entry of the residual and of QᵀQ − I is formed exactly, with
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

The Schur form and the singular value decompositions fail if their iteration does not
converge. The errors are then those of the remaining samples.

## Reference

[1] N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed.,
SIAM, 2002.
