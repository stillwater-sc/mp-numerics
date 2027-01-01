# Test problems

## Matrices

Every matrix is generated in quad-double arithmetic and rounded once into each
type, so that all types factor the same matrices. Four classes are used.

- **Prescribed singular values** (`randsvd`). A = UΣVᵀ, with random orthogonal U
  and V and singular values that decrease geometrically from 1 to 1/κ. Its
  columns are of similar size.
- **Graded** (`graded`). A = UΣ, orthonormal columns scaled from 1 down to 1/κ.
- **Kahan** (`kahan`). A random orthogonal matrix times Kahan's upper triangular
  matrix, for four values of its angle θ. The condition number grows as θ
  decreases.
- **Hilbert** (`hilbert`). The entries are 1/(i + j + 1). The size alone
  determines the condition number.

In the first two classes the condition number κ increases by decades from 1 to
10²⁴. Each type stops four decades past the reciprocal of its precision. There
are eight random matrices for each class, size and parameter, and a single
Hilbert matrix for each size.

QR is measured on 8 × 8 and 16 × 16 matrices, and least squares on 16 × 8 and
32 × 16 problems.

## Right-hand sides

Each least-squares matrix is paired with two right-hand sides:

- **Zero residual.** b = Ax for a random unit vector x.
- **Large residual.** A component orthogonal to the range of A, as long as Ax, is
  added. The angle between b and the range of A is then 45°.

## Number types

- **IEEE:** `float`, `double`, and `long double` in its 80-bit x87 format.
- **Posit:** posit<8,2>, posit<16,2>, posit<32,2> and posit<64,2>, following the
  2022 standard, and posit<16,1>.
- **Fixed point:** fixpnt<16,8> and fixpnt<32,16>, where the second parameter is
  the number of fraction bits, each with wrapping and with saturating overflow.

The two overflow modes give identical factorizations and differ in three
least-squares results, all of which are already unusable. The figures show the
saturating types.

Fixed-point division by zero is configured to raise an exception, so that it can
be counted.
