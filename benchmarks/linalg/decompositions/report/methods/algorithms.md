# Algorithms

The names used in the data files are given in parentheses.

## QR factorization

Four methods compute A = QR, with Q formed explicitly.

- **Householder** (`householder_mtl5`). MTL5's `qr_factor`. The reflectors use the
  sign of LAPACK's `dlarfg` and are scaled by an exact power of two. The diagonal
  entry of R is set to the value the reflector was built to produce, as in
  LAPACK's `dgeqr2`.
- **Householder with recomputed pivot** (`householder_recomputed`). The same
  reflectors, but each is also applied to its own column, which recomputes the
  diagonal entry. The difference matters in types that round small products to
  zero ([zero pivots](../least-squares/zero-pivots.md)).
- **Textbook Householder** (`householder_textbook`). MTL5's `qr_factor` with the
  reflector v = x − αe₁, neither scaled nor normalized.
- **Givens** (`givens_mtl5`). Entries are eliminated column by column from the
  bottom up, with rotations from MTL5. MTL5 has no Givens QR, so the
  factorization itself is implemented in mp-numerics. Because its rotations are
  MTL5's own, a difference from Householder QR reflects the method.

## QR of structured matrices

Two methods compute A = QR for a matrix with many zeros. Both skip the rows and columns that
are zero, and are implemented in mp-numerics from MTL5's reflectors and rotations.

- **Householder** (`householder`). One reflector acts on the rows that are nonzero in the
  column. It is applied as in LAPACK's `dlarf`.
- **Givens** (`givens`). Each nonzero entry is eliminated against the next nonzero row
  above it, from the bottom up.

Operations are counted by running both on a `double` that counts them. Additions,
multiplications, divisions, square roots and scalings by a power of two count as one each.

## Least squares

Four methods minimize ‖Ax − b‖.

- **Householder QR** (`qr_householder`). The factorization above, followed by
  MTL5's `qr_solve`.
- **Householder QR with recomputed pivot** (`qr_householder_recomputed`). The same
  solver on the second factorization.
- **Givens QR** (`qr_givens`). The rotations are applied to b as they are
  formed, followed by back substitution.
- **Normal equations** (`normal_equations`). AᵀA and Aᵀb are formed in the type,
  and the system is solved by Cholesky factorization.

The normal equations are included as the classical alternative. They are
cheaper, but forming AᵀA squares the condition number.

## Hessenberg and Schur forms

Two methods compute A = QBQᵀ for a square A, with Q formed explicitly.

- **Hessenberg** (`hessenberg`). MTL5's `hessenberg_factor`, which applies n − 2
  scaled Householder reflectors from both sides.
- **Schur** (`schur`). MTL5's `schur`. A is scaled by a power of two, reduced to
  Hessenberg form, and then reduced to quasi-triangular form by the Francis double-shift
  QR iteration, with at most 100 sweeps for each eigenvalue.

## Singular value decomposition

Two methods compute A = USVᵀ.

- **One-sided Jacobi** (`jacobi`). MTL5's `svd`. Plane rotations from the right make the
  columns of A orthogonal, pair by pair, in at most 60 sweeps. The iteration ends when a sweep
  rotates no pair, or when three sweeps bring no progress. The singular values are the
  lengths of the final columns, U holds the normalized columns, and V the product of
  the rotations.
- **Golub–Kahan** (`golub_kahan`). A is reduced to upper bidiagonal form by reflectors from
  both sides, and then to diagonal form by an implicit QR iteration, with at most 60 sweeps for
  each singular value. MTL5 offers this method only through LAPACK, so it is implemented in
  mp-numerics from MTL5's reflectors and rotations. A superdiagonal entry is set to zero
  below 4 eps of the norm.
