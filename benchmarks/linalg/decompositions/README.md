# QR and least squares across number systems

**Abstract.** QR factorization and the least-squares solution built on it are
backward stable in IEEE arithmetic. This report measures how far that holds in
61 number types: IEEE-like formats from 8 to 256 bits, posits, takums,
logarithmic and fixed-point numbers, and double-double and quad-double. Householder and Givens QR are compared on matrices of known condition
number, and both are compared with the normal equations. The residuals of the
factorization are formed exactly, entry by entry. Householder QR with a scaled reflector and
Givens QR are normwise stable in every floating-point type. In posits, and in
formats with a narrow exponent range, they lose the columnwise stability that IEEE
arithmetic gives them, and an unscaled reflector loses orthogonality altogether. In least squares, the choice between
QR and the normal equations matters far more than the choice between Householder
and Givens, which reach condition numbers within a factor of ten of each other
in every type.

## The question

The study of
[single rotations and reflectors](../givens_householder/README.md) found large
differences between number systems for one operator at a time. This report asks
what becomes of those differences in an algorithm that applies many operators:

- Is a computed QR factorization as accurate in posits and fixed point as in
  IEEE arithmetic?
- Up to which condition number can a least-squares problem be solved in a given
  type?
- Is that limit set by the method or by the type?

It is the first part of a series on orthogonal decompositions
([#14](https://github.com/stillwater-sc/mp-numerics/issues/14)). The Hessenberg,
Schur and singular value decompositions, and banded matrices, follow in later
parts.

## Principal results

![Largest condition number at which each least-squares method is usable](figures/report_lstsq_reach.svg)

**Figure 1.** Largest condition number up to which every least-squares solution
has a relative error of at most 10%, for 32 × 16 problems. The vertical bar marks
1/eps, the reciprocal of the type's relative precision.

1. **The method sets the limit when the residual is small.** QR is usable up to
   a condition number of about 1/eps, and the normal equations up to about its
   square root ([conditioning and method](report/least-squares/conditioning.md)).
   This holds from 16 to 128 bits, in every floating-point number system
   ([reach and precision](report/least-squares/precision.md)).
2. **The problem sets the limit when the residual is large.** All methods then
   stop near the square root of 1/eps, as theory predicts.
3. **Posits lose columnwise stability, and takums lose much less.** The error of a
   small column grows with the grading of the matrix, whichever method is used. At
   64 bits it reaches 3×10⁵ eps in posits and 160 eps in takums
   ([number systems compared](report/factorization/number-systems.md)).
4. **An unscaled reflector is not usable in posits, fixed point or 16-bit floating
   point.** Its loss of
   orthogonality reaches 10¹⁰ eps in a 64-bit posit
   ([orthogonality](report/factorization/orthogonality.md)).
5. **The pivot must be stored, not recomputed.** Otherwise nonsingular problems fail
   with a division by zero in types that round small products to zero
   ([zero pivots](report/least-squares/zero-pivots.md)).

## Contents

**Methods**

- [Algorithms](report/methods/algorithms.md): the factorizations and solvers
  compared
- [Test problems](report/methods/problems.md): matrices, right-hand sides and
  number types
- [Measures](report/methods/measures.md): the errors reported

**QR factorization**

- [Backward error](report/factorization/backward-error.md): normwise and
  columnwise stability
- [Number systems compared](report/factorization/number-systems.md): tapered
  precision and narrow exponent ranges
- [Orthogonality](report/factorization/orthogonality.md): the effect of scaling
  the reflector

**Least squares**

- [Conditioning and method](report/least-squares/conditioning.md): QR against
  the normal equations
- [Reach and precision](report/least-squares/precision.md): one rule for all types
- [Zero pivots](report/least-squares/zero-pivots.md): why the pivot is stored
- [Rounded problems](report/least-squares/rounded-problems.md): how storing a
  matrix changes it

**Closing**

- [Conclusions](report/conclusions.md): recommendations, and the limits of this
  study
- [Reproducibility and data](report/reproducibility.md): running the study,
  provenance, and the complete data
