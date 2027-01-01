# Choice of sign in the reflector

A reflector can map x onto +‖x‖e₁ or −‖x‖e₁. In IEEE arithmetic both choices can
be made accurate. In posits, takums and fixed point they cannot.

![Orthogonality error of three reflectors on vectors with small tails](../../figures/report_reflector_tail.svg)

**Figure 1.** Worst orthogonality error of the three reflectors on
x = (±1, ±2⁻ʲ), as the tail shrinks. Errors below 0.1 eps are drawn at 0.1.

## Why Parlett's sign is sensitive

For x₀ > 0, Parlett's sign gives v₀ = −σ/(x₀ + ‖x‖), where σ is the squared
length of the tail. This is small when the tail is small. Normalizing to v₀ = 1 divides by it,
so that the second entry becomes v₁ ≈ −2x₀/x₁, which is large. The reflector then
depends on v₁ and 1 + v₁², two large numbers.

- In **IEEE-like formats** large numbers are as precise as any others, and the
  error stays within about 9 eps.
- In **posits and takums** large numbers have fewer bits, and the error grows
  with the width of the type.
- In **fixed point** the absolute precision is constant. The small quotients from
  which v is formed carry few significant bits.

On this input the scaling divides by 1 and rounds nothing, so the sign alone
accounts for the difference.

## Why LAPACK's sign is not

With LAPACK's sign, |v₀| = |x₀| + ‖x‖ ≥ ‖x‖ before normalization. Every entry of
the normalized vector is then at most 1 in magnitude, and no large intermediate
arises. The textbook reflector uses the same sign and is equally insensitive to
the tail, but it is unscaled and
[limited in range](range.md).

**Table 1.** Worst orthogonality error over the tail sweep, in eps.

| type | Parlett sign | textbook | LAPACK sign |
|---|---|---|---|
| float | 8.3 | 3.5 | 4.1 |
| double | 7.4 | 3.9 | 4.0 |
| posit<16,2> | 23 | 3.7 | 4.0 |
| posit<32,2> | 510 | 3.6 | 3.8 |
| posit<64,2> | 8.0×10⁵ | 3.9 | 4.1 |
| takum<32> | 97 | 8.9 | 5.8 |
| takum<64> | 210 | 8.8 | 6.1 |
| lns<32,23> | 3.1 | 2.0 | 3.1 |
| fixpnt<32,16,sat> | 2.4×10³ | 0.9 | 2.8 |

Over all inputs for which the result is finite, the LAPACK-sign reflector stays
within 8.7 eps in every type, and within 5.4 eps outside takums. The exceptions
are the overflows in the [top binade](range.md#the-top-binade-of-narrow-formats)
of seven narrow formats.

## The identity fallback

MTL5 returns the identity when it detects that the type cannot represent the
Parlett-sign reflector
([mtl5#662](https://github.com/stillwater-sc/mtl5/pull/662)). The fallback
removes the worst cases, but it applies only once the tail is smaller than the
error: from j = 8 in posit<16,2> and from j = 40 in posit<64,2>. In these
types the largest errors occur just before it takes effect.
