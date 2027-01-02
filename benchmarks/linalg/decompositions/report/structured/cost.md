# Fill-in and operation counts

A matrix with many zeros is often given as the reason to prefer Givens rotations. A rotation
acts on two rows, and a reflector on all the rows it reduces. This page tests the argument on
five [structures](../methods/problems.md). Both methods skip the rows and columns that are
zero, so that each has the benefit of the structure.

## Band matrices

For a matrix with p diagonals below the main one and q above it, R has p + q diagonals above
its main one. This holds for both methods. The number of nonzeros during the
factorization is also the same, in all the band, Hessenberg and periodic matrices tested.

![Operations of both methods, and fill-in of an arrow matrix](../../figures/report_band_cost.svg)

**Figure 1.** Left: operations to compute R for a band matrix, against the number of diagonals
on each side of the main one. The dashed line is MTL5's `qr_factor`, which treats the matrix as
dense. Right: the largest number of nonzeros during the factorization of an arrow matrix.

The operation counts cross. Givens is cheaper for one or two diagonals on each side, and
Householder from four on. Two effects compete:

- **Applying the transformations.** A reflector on k rows takes 4k − 2 operations per
  column, and the k − 1 rotations that replace it take 6(k − 1). For two rows both take 6. For many
  rows the reflector takes two thirds of the operations.
- **Forming them.** A rotation takes 6 operations in `double`. MTL5 scales a reflector before
  forming it and checks its orthogonality afterwards, which takes 23 operations for two rows. This dominates
  in a tridiagonal matrix.

The costs of the two methods differ by a factor of about two at most. The use of the structure matters far more. For
a tridiagonal matrix of size 256, the dense Householder factorization takes
3000 times the operations of the structured one.

## Arrow matrices

An arrow matrix has a dense first row, a dense first column and a diagonal. The first reflector combines all
rows, and the matrix is then full. Rotations of neighboring rows fill only the upper triangle and one
diagonal below it. Here the argument for Givens holds, and the cost grows as n² instead of n³.

**Table 1.** Cost of computing R for n = 256, for Householder (H) and Givens (G): operations in
thousands (ops), the largest number of nonzeros (fill), and the numbers stored to represent Q (Q).

| matrix | ops, H | G | fill, H | G | Q, H | G |
|---|---|---|---|---|---|---|
| tridiagonal | 8.9 | 4.6 | 766 | 766 | 510 | 510 |
| band, p = 4 | 49 | 54 | 2290 | 2290 | 1269 | 2028 |
| Hessenberg | 202 | 197 | 33151 | 33151 | 510 | 510 |
| periodic | 18 | 15 | 1274 | 1274 | 764 | 1018 |
| arrow | 22602 | 395 | 65281 | 33151 | 32895 | 1018 |

## Scope of the counts

The counts are those of `double`, and include the scaling that guards against overflow. In a
posit, a takum or an lns, MTL5 scales each rotation as well, which adds up to three operations to its
6. A rotation is counted with both c and s, although one number can represent it.
