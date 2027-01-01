# Verification in MTL5

The unscaled rotation and the Parlett-sign and textbook reflectors in this report
are those of MTL5 5.21.0. Both remedies were then adopted
in MTL5: power-of-two scaling of the rotation
([mtl5#673](https://github.com/stillwater-sc/mtl5/pull/673)), and LAPACK's sign
with power-of-two scaling for the reflector
([mtl5#675](https://github.com/stillwater-sc/mtl5/pull/675)). They were released
in version 5.22.0. The study was rerun to check that MTL5's kernels now
reproduce the reference forms implemented here.

## Version 5.22.0

In five tapered types, MTL5's rotation and reflector were far less accurate than
the reference forms near the ends of the range, or failed there.

The scaling itself was exact. The fault lay in the search for the exponent to
scale by. The search halved the value repeatedly and stopped when halving no
longer changed it. Near the ends of a tapered type's range, a halved value can
round back to itself. The search then stopped too early, and the squares were
formed on unscaled values. The same search took one multiplication per binade,
which made it slow in types with a wide range.

## After the correction

The exponent search was replaced in
[mtl5#681](https://github.com/stillwater-sc/mtl5/pull/681), and the rerun against
MTL5's main branch shows no failures.

**Table 1.** Worst orthogonality error of MTL5's rotation over the scale sweep,
in eps, before and after the correction.

| type | version 5.22.0 | corrected |
|---|---|---|
| posit<8,2> | 2.7×10⁸ | 1.3 |
| posit<16,2> | 3.0×10²⁰ | 1.8 |
| posit<32,2> | 3.6×10⁴⁴ | 2.0 |
| posit<64,2> | 5.2×10⁹² | 2.0 |
| takum<8> | 7.1×10⁷² | 1.1 |

**Table 2.** The same for MTL5's reflector.

| type | version 5.22.0 | corrected |
|---|---|---|
| posit<8,2> | 8.0 | 3.2 |
| posit<16,2> | 2.0×10³ | 3.8 |
| posit<32,2> | 1.3×10⁸ | 4.8 |
| posit<64,2> | 5.8×10¹⁷ | 4.3 |
| takum<8> | 8.0 | 3.3 |

## Agreement with the reference forms

**Table 3.** Result rows in which MTL5's main branch and the reference form are
identical in every column.

| input | rotation | reflector |
|---|---|---|
| base | 81 of 81 | 66 of 81 |
| scale sweep | 10,791 of 10,827 | 10,776 of 10,827 |
| tail sweep | 4,460 of 4,460 | 4,364 of 4,460 |
| repetition | 1,944 of 1,944 | 1,258 of 1,944 |

The remaining rows differ at the level of rounding. Two causes account for them.
MTL5 adds the squares of the reflector's input in a different order. In takums
at the extreme ends of the range, the scale factor itself is not representable,
and the two implementations round it differently. The largest such difference is
in the length error of takum<32> and takum<64> at 2⁻²⁵⁴: 86 to 88 eps, against 58
to 62 eps for the reference form.

The commits used for each run are listed under
[reproducibility](../appendices/reproducibility.md#provenance).
