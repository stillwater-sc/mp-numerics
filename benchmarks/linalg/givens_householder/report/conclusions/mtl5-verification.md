# Verification in MTL5

The results in this report describe MTL5 5.21.0. Both remedies were then adopted
in MTL5: power-of-two scaling of the rotation
([mtl5#673](https://github.com/stillwater-sc/mtl5/pull/673)), and LAPACK's sign
with power-of-two scaling for the reflector
([mtl5#675](https://github.com/stillwater-sc/mtl5/pull/675)). They were released
in version 5.22.0. The study was rerun to check that MTL5's kernels now
reproduce the reference forms implemented here. The reruns covered the 57 types
that the study contained at the time.

## Version 5.22.0

MTL5's rotation and reflector matched the reference forms to within rounding in
52 of the 57 types. In the other five, they failed near the ends of the range.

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
| posit<8,2> | 1.1×10⁶ | 1.3 |
| posit<16,2> | 1.2×10¹⁸ | 1.8 |
| posit<32,2> | 1.4×10⁴² | 2.0 |
| posit<64,2> | 2.0×10⁹⁰ | 2.0 |
| takum<8> | 7.1×10⁷² | 1.1 |

**Table 2.** The same for MTL5's reflector.

| type | version 5.22.0 | corrected |
|---|---|---|
| posit<8,2> | 8.0 | 3.2 |
| posit<16,2> | 2.1×10³ | 3.8 |
| posit<32,2> | 1.3×10⁸ | 4.8 |
| posit<64,2> | 5.8×10¹⁷ | 4.3 |
| takum<8> | 8.0 | 3.3 |

## Agreement with the reference forms

**Table 3.** Result rows in which MTL5's main branch and the reference form are
identical in every column.

| input | rotation | reflector |
|---|---|---|
| base | 57 of 57 | 44 of 57 |
| scale sweep | 7,152 of 7,177 | 7,131 of 7,177 |
| tail sweep | 3,139 of 3,139 | 3,057 of 3,139 |
| repetition | 1,368 of 1,368 | 905 of 1,368 |

The remaining rows differ at the level of rounding. Two causes account for them.
MTL5 adds the squares of the reflector's input in a different order. In takums
at the extreme ends of the range, the scale factor itself is not representable,
and the two implementations round it differently. The largest such difference is
in the length error of takum<32> and takum<64> at 2⁻²⁵⁴: 86 to 88 eps, against 58
to 62 eps for the reference form.

The commits used for each run are listed under
[reproducibility](../appendices/reproducibility.md#provenance).
