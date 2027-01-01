# Number systems

The study covers 81 types in eight families, all provided by the hardware or by
the [Universal](https://stillwater-sc.github.io/universal/) library.

| family | types | widths (bits) | character |
|---|---|---|---|
| IEEE | 3 | 32, 64, 80 | hardware floating point |
| cfloat | 60 | 8 to 256 | IEEE-like, configurable |
| posit | 5 | 8 to 64 | tapered precision |
| takum | 4 | 8 to 64 | tapered precision, wide range |
| fixpnt | 4 | 16, 32 | uniform absolute precision |
| lns | 3 | 8, 16, 32 | logarithmic |
| dd | 1 | 128 | unevaluated sum of two doubles |
| qd | 1 | 256 | unevaluated sum of four doubles |

## IEEE-like formats

A type cfloat<n,e> has n bits, of which e are exponent bits. Fifteen formats are
measured. They include both 8-bit machine-learning formats (cfloat<8,4>, known
as E4M3, and cfloat<8,5>, known as E5M2), the standard IEEE widths from 16 to
128 bits, and intermediate widths such as 24, 40 and 56 bits. Each is measured
in four variants:

- **IEEE:** gradual underflow through subnormals, overflow to infinity;
- **nosub:** no subnormals, so underflow is abrupt;
- **sat:** overflow saturates to the largest value;
- **maxexp:** as IEEE, but the all-ones exponent also holds finite values, which
  adds one binade at the top of the range.

The four variants of a format receive the same inputs. The cfloat<32,8> and
cfloat<64,11> operators reproduce those of hardware `float` and `double` bit for
bit, which a unit test checks. The cfloat results can therefore be read as
results for the corresponding IEEE formats.

## Other families

- **Posits** are measured at 8, 16, 32 and 64 bits with two exponent bits, as
  standardized in 2022. A posit<16,1> is added for comparison with earlier work.
- **Takums** are linear takums at 8, 16, 32 and 64 bits. They keep a range of
  about 2^±255 at nearly every width.
- **Fixed point** is measured as fixpnt<16,8> and fixpnt<32,16>, where the second
  parameter is the number of fraction bits. Each is measured with wrapping
  (`mod`) and with saturating (`sat`) overflow.
- **Logarithmic numbers** lns<8,3>, lns<16,10> and lns<32,23> are chosen to match
  the ranges of E4M3, binary16 and binary32.
- **Double-double and quad-double** have the range of a double and two and four
  times its precision.
