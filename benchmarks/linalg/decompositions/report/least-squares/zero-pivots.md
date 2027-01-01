# Zero pivots in fixed point

In fixed point, MTL5's Householder solver divided by zero on problems that the
other QR methods solved without difficulty. The cause was a detail of the
factorization that floating-point arithmetic conceals.

**Table 1.** Problems with a nonsingular stored matrix on which the solver
divided by zero.

| type | problems | Householder | stored pivot | Givens |
|---|---|---|---|---|
| fixpnt<16,8> | 404 | 72 | 0 | 0 |
| fixpnt<32,16> | 558 | 12 | 0 | 0 |

The counts are the same with wrapping and with saturating overflow.

## Cause

A reflector is constructed to map a column x onto βe₁, with |β| = ‖x‖. The
diagonal entry of R is therefore known to be β. LAPACK's `dgeqr2` stores this
value. MTL5 5.22.0 instead applied the reflector to the column and stored the
result, x₀ − τ(vᵀx).

In floating-point arithmetic the two agree up to rounding. In fixed point, a
column may have shrunk to a few units of the last place. The products in vᵀx then
round to zero, and so can the recomputed entry, although β is representable. The
smallest example is the column x = (0, u, u, u, u) in fixpnt<16,8>, where u = 2⁻⁸
is the resolution. The recomputed entry is 0, and β is −2u.

## Remedy

Storing β removes every zero pivot. Where the solution is usable, it leaves the
accuracy unchanged to within a factor of two in all types. The remedy was
reported as [mtl5#678](https://github.com/stillwater-sc/mtl5/issues/678) and
adopted in MTL5 5.23.0
([mtl5#679](https://github.com/stillwater-sc/mtl5/pull/679)).

The 8-bit posit benefits as well. With the recomputed entry, 14 of 404 solutions
were not finite, and with the stored pivot none were.

## Detection

The defect was nearly overlooked. By default, Universal's fixed-point types
printed a message on division by zero and returned an ordinary value, which the
study first recorded as a solution with a large error. Only after division by
zero was configured to raise an exception did the cause become apparent. The
default behaviour was reported as
[universal#1894](https://github.com/stillwater-sc/universal/issues/1894).
