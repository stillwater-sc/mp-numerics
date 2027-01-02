# Convergence of the singular value decompositions

With the present version of MTL5, one-sided Jacobi returns a result for every test matrix
in every type. That was not so at first. This study found three defects in its
implementation, all of them hidden or nearly so in `double`.

## Three defects found and corrected

The corrections in MTL5 ([#1236](https://github.com/stillwater-sc/mtl5/issues/1236),
[#1239](https://github.com/stillwater-sc/mtl5/issues/1239)) leave the results of `float` and
`double` for the square matrices tested here unchanged, except where the matrix is singular or nearly so.

**Table 1.** One-sided Jacobi before (old) and after (new) the corrections, over all
matrices of both sizes: the worst backward error E and the worst orthogonality errors of U
and V, in eps.

| type | E, old | E, new | U, old | U, new | V, old | V, new |
|---|---|---|---|---|---|---|
| float | 30 | 3.8 | 6.7 | 6.7 | 73 | 73 |
| double | 16 | 4.5 | 6.9 | 6.9 | 73 | 73 |
| cfloat<8,4> | 17 | 3.4 | 0 | 6.4 | 9.9×10⁴ | 110 |
| posit<8,2> | 18 | 2.8 | 0 | 6.6 | 87 | 79 |
| cfloat<16,5> | 32 | 3.1 | 248 | 7.5 | 138 | 73 |
| posit<16,1> | 28 | 7.8 | 19 | 8.5 | 336 | 67 |
| posit<32,2> | 31 | 4.6 | 120 | 7.7 | 76 | 75 |
| posit<64,2> | 20 | 5.3 | 2.1×10⁴ | 8.0 | 85 | 66 |
| takum<64> | 19 | 9.6 | 71 | 10 | 74 | 74 |
| lns<16,10> | 36 | 7.8 | 62 | 19 | 408 | 96 |
| fixpnt<16,8,sat> | 191 | 77 | 193 | 29 | 1777 | 626 |
| fixpnt<32,16,sat> | 185 | 103 | 7.6×10⁴ | 28 | 790 | 377 |

In fixed point, the iteration also failed to converge for 126 of 354 matrices in
fixpnt<32,16,sat> and for one of 290 in fixpnt<16,8,sat>. It now converges for all.

**A rank test that rejects everything.** Columns with a singular value below
n eps σ₁ were taken for zero, and U was completed with arbitrary orthogonal columns in
their place. In an 8-bit type eps is 1/8. For n = 16 the bound is then 2σ₁, and every column was
rejected. U was the identity for every matrix, which explains its perfect orthogonality in
the table. The backward error was 12 eps, or about 150%, even for an orthogonal A.
The columns below the bound are now kept, and are orthogonalized
against the larger ones.

**Squares of small columns.** A rotation is computed from the squared lengths of two
columns. If one column is much smaller, its square has few significant bits in a posit, and
can be zero in fixed point. The rotation was then inaccurate, and U lost its orthogonality or the
iteration did not end. Each column is now divided by its own largest entry where the type
lacks its full precision.

**An iteration that does not know it has finished.** The iteration ended with a sweep that
rotates no pair of columns. In a narrow type, rounding alone keeps small columns above that test, and the
iteration ran to its limit of 60 sweeps. The extra sweeps gained nothing, and each added its
rounding errors to V. In cfloat<8,4> the columns of V grew to 90 times their length. The iteration now also ends when three
sweeps have brought no progress and the matrix passes a test relative to its norm. On average it needs 5 to 9
sweeps in the narrow and tapered types examined, where it used 15 to 47.

## Golub–Kahan

Golub–Kahan converges in every type but fixed point, with one exception in
cfloat<16,5,nosub>. In fixpnt<32,16,sat> 40 of 354 matrices fail, and in
fixpnt<16,8,sat> 25 of 290. Nearly all are orthogonal or well conditioned, with singular
values that are equal or close together.

The convergence test is the likely reason. A superdiagonal entry is taken for zero below
a small multiple of eps times the norm. With a factor of 1, as in EISPACK, several orthogonal
matrices also failed in lns<16,10> and in takums, because the rounding errors of each sweep
kept the entries above the bound. With a factor of 4, which is used here, these
converge. In fixed point the rounding errors of a sweep are larger still.

The same explanation was suggested for the
[Schur form in fixed point](../eigen/convergence.md), which also fails on orthogonal matrices.
