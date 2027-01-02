# Convergence of the QR iteration

The Schur form is the first algorithm in this report that can fail to finish. MTL5
allows 100 sweeps for each eigenvalue and raises an exception beyond that. With the
present version, the iteration converges for every test matrix in every
floating-point, posit, takum and logarithmic type. Only fixed point still fails.

## Two defects found and corrected

A first run of this study, with MTL5 f52b129, gave markedly worse results in some
types. Both causes were assumptions that hold in IEEE arithmetic of 32 bits or more.
They were [corrected in MTL5](https://github.com/stillwater-sc/mtl5/issues/1231).
Results in `float`, `double` and `long double` did not change.

**Table 1.** Schur form before and after the correction, over all matrices of both
sizes: the matrices that failed to converge, and the worst orthogonality error O, in eps.

| type | failed, before | failed, after | O, before | O, after |
|---|---|---|---|---|
| cfloat<16,5> | 6 of 324 | 0 | 41 | 49 |
| cfloat<16,5,nosub> | 9 of 324 | 0 | 39 | 80 |
| posit<16,1> | 9 of 324 | 0 | 78 | 135 |
| lns<16,10> | 10 of 324 | 0 | 74 | 124 |
| posit<32,2> | 0 of 484 | 0 | 144 | 32 |
| posit<64,2> | 0 of 772 | 0 | 3.8×10⁴ | 41 |
| fixpnt<16,8,sat> | 13 of 292 | 5 | 312 | 246 |
| fixpnt<32,16,sat> | 52 of 356 | 24 | 6.2×10⁴ | 346 |

The orthogonality error rises in the first four types because the matrices that
failed before are now included.

**Rotations formed from tiny lengths.** Each 2 × 2 diagonal block is brought to
standard form by a rotation, which is normalized by a length computed from the block.
For some blocks that length is itself of the order of eps. In IEEE arithmetic it has full relative
precision. In a posit it has few significant bits, and the rotation is orthogonal
only to those bits. The pair is now scaled by a power of two before it is
normalized, as the [scaled reflector](../factorization/orthogonality.md) does.

**A deflation test that cannot be met.** An eigenvalue is accepted when a
subdiagonal entry is below eps times the sum of its two diagonal neighbors. The test
preserves the accuracy of small eigenvalues. If the neighbors are near the
bottom of the type's range, rounding can keep the entry above this bound
indefinitely. This occurs in types whose range is not much wider than 1/eps. Where
the iteration would give up, MTL5 now also accepts an entry below eps times the
largest entry of the matrix, which is still backward stable.

## Fixed point

Fixed point has a uniform absolute precision, and MTL5 does not list it as supported
for the Schur form. In fixpnt<32,16,sat> 24 of 356 matrices still fail, and in
fixpnt<16,8,sat> 5 of 292. Of the 24 failures, 13 are orthogonal matrices, whose
condition number is 1. The cause was not established. A likely one is that the
deflation threshold is only one or two units in the last place, which is below the
rounding error of a single sweep.

The Hessenberg form has no iteration and completes in fixed point for every matrix.
