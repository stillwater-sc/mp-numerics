# Defects found in Universal

The exact measurements exposed several defects in Universal's double-double and
quad-double types. The results in this report were obtained with Universal at
commit 2d5c785, before they were corrected. The study avoids the first two by
taking dd's largest value from double and by scaling dd and qd component by
component.

| issue | defect |
|---|---|
| [#1881](https://github.com/stillwater-sc/universal/issues/1881) | dd and qd products near the largest double return NaN |
| [#1882](https://github.com/stillwater-sc/universal/issues/1882) | the limits reported for dd are inconsistent |
| [#1883](https://github.com/stillwater-sc/universal/issues/1883) | the dd square root is not correctly rounded |

- **Products (#1881).** The splitting step of the exact product rounds a value
  near the largest double up to 2¹⁰²⁴, which is an infinity. The quotient of the
  related type dd_cascade is affected in the same way.
- **Limits (#1882).** The reported largest dd is not a normalized pair and
  converts to an infinity. The reported smallest normal value, 2⁻⁹⁶⁹, is correct
  with respect to precision, but the reported minimum exponent is that of a
  double. The consequence for scaling is discussed under
  [double-double and quad-double](../number-systems/multi-component.md).
- **Square root (#1883).** The error reaches 4.0 eps on [1, 4), compared with a
  quad-double reference. This contributes to the errors of dd reported here. The
  square roots of cfloat, lns, takum and qd are correctly rounded.

All three were corrected before commit 85172d9, which the
[verification runs](../conclusions/mtl5-verification.md) used. The corrections
changed the dd and qd results of the reference forms in those runs.
