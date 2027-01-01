# Givens rotations and Householder reflectors across number systems

**Abstract.** Givens rotations and Householder reflectors are the elementary
orthogonal operators from which QR, Hessenberg, Schur and singular value
decompositions are built. Their textbook analysis assumes IEEE floating-point
arithmetic. This report measures how a single operator behaves in 81 number
types: hardware IEEE formats, posits, takums, fixed point, logarithmic numbers,
custom IEEE-like formats from 8 to 256 bits, and double-double and quad-double.
Four constructions of the rotation and three of the reflector are compared, and
every error is measured exactly. Two design choices decide the outcome: how the
input is scaled before it is squared, and which sign the reflector uses. Scaling
by an exact power of two makes the rotation accurate in all 81 types. The same
scaling, combined with LAPACK's sign, makes the reflector accurate in every
type, apart from overflow in the top binades of seven 8- and 16-bit formats.

## The question

An orthogonal operator Q is useful because QᵀQ = I: applying it does not amplify
errors. The computed operator satisfies this only approximately. In IEEE double
precision the defect is a few units of rounding, provided the input is not near
the ends of the exponent range. Two properties of other number systems can
break that assumption:

- **Short exponent ranges.** Squaring the input overflows or underflows early in
  an 8- or 16-bit format.
- **Non-uniform precision.** Posits and takums carry most bits near 1 and fewer
  toward the ends of their range. An intermediate that is harmless in IEEE
  arithmetic can land where few bits remain.

The report asks, for each construction and each number system, over what part of
the range the operator is usable, how accurate it is there, and how its errors
accumulate when it is applied repeatedly. Operators are studied in isolation;
the [QR and least-squares study](../decompositions/README.md) examines the
factorizations built from them.

## Principal results

![Number of types for which each operator is accurate, usable or failing](figures/report_outcomes.svg)

**Figure 1.** Outcome of the scale sweep for each construction over the 81
types. A construction *fails* when, at some input magnitude, the operator it
returns is not finite or is wrong beyond what rounding explains.

1. **Squaring unscaled input limits an operator to about half the exponent
   range.** This holds in every type measured
   ([usable range of rotations](report/rotations/range.md)).
2. **Scaling removes most failures, but only power-of-two scaling is free of
   them and accurate in every type.** Dividing by the largest entry loses accuracy near the subnormals
   and in posits. LAPACK's thresholds protect the range, except in an
   8-bit takum, but not the precision
   ([accuracy of rotations](report/rotations/accuracy.md)).
3. **The sign of the reflector matters outside IEEE-like arithmetic.**
   Parlett's sign costs up to 8×10⁵ eps in a 64-bit posit and 3×10³ eps in
   32-bit fixed point, while LAPACK's sign stays within 9 eps in every type,
   wherever the result does not overflow
   ([choice of sign](report/reflectors/sign.md)).
4. **Repeating one rotation accumulates error linearly in every number system,**
   whichever construction produced it
   ([repeated application](report/repeated-application.md)).
5. **Both remedies were adopted in MTL5,** and a rerun verifies them
   ([verification in MTL5](report/conclusions/mtl5-verification.md)).

## Contents

**Methods**

- [Operators](report/methods/operators.md): the seven constructions compared
- [Measures and inputs](report/methods/measures.md): what is computed, and on
  which vectors
- [Number systems](report/methods/number-systems.md): the 81 types

**Rotations**

- [Usable range](report/rotations/range.md): where each construction fails
- [Accuracy and scaling](report/rotations/accuracy.md): what each form of
  scaling costs

**Reflectors**

- [Usable range](report/reflectors/range.md): scaling, and the top binade
- [Choice of sign](report/reflectors/sign.md): accuracy on small tails

**Results by number system**

- [IEEE-like formats](report/number-systems/cfloat.md): width, subnormals,
  saturation and the top exponent
- [Posits and takums](report/number-systems/tapered.md): the effect of tapered
  precision
- [Fixed point and logarithmic numbers](report/number-systems/fixpnt-lns.md)
- [Double-double and quad-double](report/number-systems/multi-component.md)

**Repeated application**

- [Repeated application](report/repeated-application.md): error growth, and
  overflow hidden by saturation

**Conclusions**

- [Recommendations](report/conclusions/recommendations.md): which construction
  to use, and the limits of this study
- [Verification in MTL5](report/conclusions/mtl5-verification.md): the remedies
  as adopted in MTL5

**Appendices**

- [Reproducibility and data](report/appendices/reproducibility.md): running the
  study, provenance, and the complete data
- [Defects found in Universal](report/appendices/universal-defects.md)
