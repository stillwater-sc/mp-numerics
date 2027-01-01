# Operators

All operators are built for a vector x = (a, b) and map it onto the first
coordinate axis. Seven constructions are compared: four rotations and three
reflectors.

| operator | name in this report | name in the data |
|---|---|---|
| rotation | unscaled | `givens_mtl5` |
| rotation | max-scaled | `givens_max_scaled` |
| rotation | safe-scaled | `givens_safe_scaled` |
| rotation | power-of-two | `givens_pow2_scaled` |
| reflector | Parlett sign | `householder_mtl5` |
| reflector | textbook | `householder_textbook` |
| reflector | LAPACK sign | `householder_lapack_pow2` |

The unscaled rotation, and the Parlett-sign and textbook reflectors, are MTL5's
own kernels as of version 5.21.0. The other forms are implemented in
mp-numerics.

## Rotations

A Givens rotation has the rows (c, s) and (−s, c), with c = a/r, s = b/r and
r = ‖x‖. The constructions differ only in how r is formed.

- **Unscaled.** r = √(a² + b²), evaluated as written.
- **Max-scaled.** The entries are first divided by m = max(|a|, |b|), as in
  LAPACK's `lapy2`. Then r = m √((a/m)² + (b/m)²), and c and s are computed from
  the original a, b and r.
- **Safe-scaled.** Anderson's algorithm [1], as in LAPACK's `dlartg` since
  version 3.10. The entries are scaled only when one of them lies outside
  thresholds derived from the type's overflow and underflow limits.
- **Power-of-two.** The entries are multiplied by 2⁻ᵉ, where
  2ᵉ ≤ max(|a|, |b|) < 2ᵉ⁺¹. In a floating-point type this is exact, unless the
  smaller entry underflows, and it places the larger square near 1. Both c and s are computed from the scaled entries.

## Reflectors

A Householder reflector is H = I − τ v vᵀ. It maps x onto ±‖x‖e₁, and the choice
of sign is free.

- **Parlett sign.** x is mapped onto +‖x‖e₁. For a > 0 this implies a
  subtraction, a − ‖x‖, which is avoided by writing v₀ = −σ/(a + ‖x‖), where σ is
  the sum of squares of the tail. The vector is max-scaled first and normalized to v₀ = 1.
- **Textbook.** v = x − αe₁ with α = −sign(a)‖x‖, neither scaled nor normalized.
- **LAPACK sign.** x is mapped onto −sign(a)‖x‖e₁, as in LAPACK's `dlarfg`. The
  vector is scaled by an exact power of two first and normalized to v₀ = 1.

The normalized reflectors are applied as MTL5's `qr_solve` applies them. When
the Parlett-sign routine cannot represent a useful reflector, it returns the
identity.

## Reference

[1] E. Anderson, "Algorithm 978: Safe Scaling in the Level 1 BLAS," *ACM
Transactions on Mathematical Software* 44(1), 2017.
