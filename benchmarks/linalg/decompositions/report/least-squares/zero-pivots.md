# Zero pivots

Householder QR can divide by zero on a problem that is not singular. Whether it
does depends on one detail of the factorization, and on whether the type rounds
small products to zero.

## The pivot is known in advance

A reflector is constructed to map a column x onto βe₁, with |β| = ‖x‖. The
diagonal entry of R is therefore known to be β. LAPACK's `dgeqr2` and MTL5 store
this value. The alternative is to apply the reflector to its own column as well,
which recomputes the entry as x₀ − τ(vᵀx).

In floating-point arithmetic the two usually agree up to rounding. In fixed point,
a column may have shrunk to a few units of the last place. The products in vᵀx then
round to zero, and so can the recomputed entry, although β is representable. The
smallest example is the column x = (0, u, u, u, u) in fixpnt<16,8>, where u = 2⁻⁸
is the resolution. The recomputed entry is 0, and β is −2u.

## Consequences for least squares

**Table 1.** Problems with a nonsingular stored matrix for which the solver
divided by zero or returned a value that is not finite.

| type | problems | recomputed | stored | Givens |
|---|---|---|---|---|
| fixpnt<16,8> | 404 | 72 | 0 | 0 |
| fixpnt<32,16> | 558 | 12 | 0 | 0 |
| cfloat<8,4,nosub> | 306 | 100 | 6 | 16 |
| cfloat<16,5,nosub> | 488 | 48 | 0 | 2 |
| cfloat<16,5> | 616 | 19 | 15 | 11 |
| lns<16,10> | 522 | 18 | 0 | 2 |
| posit<8,2> | 404 | 14 | 0 | 2 |

Storing the pivot removes every failure in fixed point, lns<16,10> and
posit<8,2>, and most of the others. The types affected most round small results to
zero: fixed point, and the narrow cfloats without subnormals. With subnormals,
cfloat<16,5> is hardly affected, and the cfloats of 24 bits or more do not fail at
all. A posit never rounds to zero, but the recomputed entry can still cancel to
zero, as it does in posit<8,2>.

In every type of Table 1 but cfloat<16,5>, each failure of the recomputed form has
an exact zero on the diagonal of R. In cfloat<16,5> this holds for 8 of the 19.

Where both solutions are usable, their errors differ by a factor of less than
three in every type. Storing the pivot costs nothing, and saves the update of one
column.

MTL5 recomputed the pivot until this study found the failures in fixed point
([mtl5#678](https://github.com/stillwater-sc/mtl5/issues/678)). It has stored the
pivot since version 5.23.0. The recomputed form is kept in mp-numerics for this
comparison.

## Detection

The failures were nearly overlooked. By default, Universal's fixed-point types
printed a message on division by zero and returned an ordinary value, which the
study first recorded as a solution with a large error. Only after division by
zero was configured to raise an exception did the cause become apparent. A study
of failures should use types that report them.
