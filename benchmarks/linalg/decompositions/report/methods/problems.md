# Test problems

## Matrices

Every matrix is generated in quad-double arithmetic and then rounded into each
type, so that all types start from the same matrices. An entry is converted as
the sum of its two leading components, which can round twice. This does not
affect the results, because all errors are measured against the matrix that the
type stores. Four classes are used.

- **Prescribed singular values** (`randsvd`). A = UΣVᵀ, with random orthogonal U
  and V and singular values that decrease geometrically from 1 to 1/κ. Its
  columns are of similar size.
- **Graded** (`graded`). A = UΣ, orthonormal columns scaled from 1 down to 1/κ.
- **Kahan** (`kahan`). A random orthogonal matrix times Kahan's upper triangular
  matrix, for four values of its angle θ. The condition number grows as θ
  decreases.
- **Hilbert** (`hilbert`). The entries are 1/(i + j + 1). The size alone
  determines the condition number.

The Hessenberg and Schur forms are also computed for the **cyclic** permutation matrix
(`cyclic`), which a QR step without an exceptional shift leaves unchanged.

In the first two classes the condition number κ increases by decades from 1 to
10⁴⁰. Each type stops four decades past the reciprocal of its precision, where
that comes first. There
are eight random matrices for each class, size and parameter, and a single
Hilbert matrix for each size.

All decompositions are measured on 8 × 8 and 16 × 16 matrices, and least squares on
16 × 8 and 32 × 16 problems.

## Structured matrices

QR is also computed for matrices with many zeros, of size 24 × 24. Their nonzero entries are random, with magnitudes
between 1/4 and 1.

- **Tridiagonal** (`tridiagonal`), and **band** (`band`) with four diagonals on each side of
  the main one.
- **Hessenberg** (`hessenberg`). One diagonal below the main one, and a full upper triangle.
- **Periodic** (`periodic`). Tridiagonal, with an entry in each of the two far corners, as in
  a problem with periodic boundary conditions.
- **Arrow** (`arrow`). The first row, the first column and the diagonal.

The columns are graded over 0, 2, 4, 8 and 16 decades, as far as the type reaches. There are eight matrices for each
structure and grading. Operations are counted for sizes from 32 to 256, and for bandwidths
from one diagonal on each side to a full matrix.

## Right-hand sides

Each least-squares matrix is paired with two right-hand sides, named after the
residual of the problem as generated:

- **Zero residual.** b = Ax for a random unit vector x.
- **Large residual.** A component orthogonal to the range of A, as long as Ax, is
  added. The angle between b and the range of A is then 45°.

The matrix and the right-hand side are rounded into the type separately. The
stored problem of a zero-residual pair can therefore have a small residual, of
the order of the rounding error.

## Number types

The study covers 61 types.

- **IEEE:** `float`, `double`, and `long double` in its 80-bit x87 format.
- **cfloat:** IEEE-like formats at 14 sizes from 8 to 256 bits: 8, 16, 24, 32, 40,
  44, 48, 52, 56, 60, 64, 80, 128 and 256. The exponent is
  that of the IEEE format of the same size, or of the next larger one, and has
  4 bits in the 8-bit format. Each size has three variants: with subnormals, without them (`nosub`), and with
  saturating overflow (`sat`).
- **Posit:** posit<8,2>, posit<16,2>, posit<32,2> and posit<64,2>, following the
  2022 standard, and posit<16,1>.
- **Fixed point:** fixpnt<16,8> and fixpnt<32,16>, where the second parameter is
  the number of fraction bits, each with wrapping and with saturating overflow.

- **Logarithmic:** lns<16,10> and lns<32,23>.
- **Takum:** linear takums of 16, 32 and 64 bits.
- **Multi-component:** `dd` (double-double) and `qd` (quad-double).

The two overflow modes of fixed point give identical QR factorizations. They differ in
three least-squares results, all of which are already unusable, and in which matrices
the Schur iteration fails on. The figures show the
saturating types.

The least-squares reference solution is computed in quad-double arithmetic, which
is too coarse to judge `qd` itself and cfloat<256,19>. These types have no least-squares
results, and no errors of singular values. For cfloat<128,15>, the widest type judged, a comparison with
256-bit arithmetic puts the error of the reference below 10⁻²⁸ on the matrices with
columns of similar size, at every condition number.

Fixed-point division by zero is configured to raise an exception, so that it can
be counted.
