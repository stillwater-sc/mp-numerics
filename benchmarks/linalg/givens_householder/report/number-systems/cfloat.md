# IEEE-like formats

The cfloat family isolates the effect of individual format parameters, because
width, subnormals, overflow behaviour and the use of the top exponent can be
varied separately.

## Width

From 16 to 256 bits, width changes the magnitude of errors but not the
behaviour of any construction. The unscaled forms are usable over about half the
range. The safe-scaled and power-of-two rotations are accurate to 2.2 eps
everywhere. The Parlett-sign reflector stays within about 9 eps, except
where it [overflows](../reflectors/range.md) in the top binade of cfloat<16,5>.

![Worst rotation error against precision for cfloats with and without subnormals](../../figures/report_cfloat_precision.svg)

**Figure 1.** Worst orthogonality error of the four rotations within their usable
range, against precision, for cfloats from 16 to 64 bits. Failures, such as those
of the unscaled rotation outside that range, are not included.

Where an error does grow with precision, it does so because the absolute error
is fixed by the exponent range. Measured in eps, it then doubles with every bit
of precision. This is the case for one construction in each panel of Figure 1,
and the two are not the same.

## Subnormals

Subnormals help the unscaled rotation and harm the max-scaled one.

- **With subnormals,** the max-scaled rotation takes its error from a subnormal
  r, which has few significant bits.
- **Without subnormals,** r is always fully precise, and the max-scaled rotation
  is accurate. The unscaled rotation instead loses a square that is flushed to
  zero, while the other square is still representable. At the bottom of its
  usable range its error reaches 6.6×10¹³ eps in cfloat<64,11,nosub>, against
  1.2 eps with subnormals.

An exception occurs in cfloat<128,15>, where the squares at the edge of the
usable range are themselves subnormal. There the unscaled rotation reaches
1.8×10¹⁹ eps even with subnormals.

## Saturation

In a single application, a saturating format behaves like its IEEE counterpart
except at the very top of the range, where the norm is clamped instead of
becoming infinite. The difference matters under
[repeated application](../repeated-application.md), where saturation conceals
overflow.

## The top exponent

Using the all-ones exponent for finite values extends the range by one binade.
On the base and tail inputs the results are identical to those of the IEEE
variant in all 15 formats. In the scale sweep, the thresholds move:

- The upper limit of the **unscaled forms** rises by about half a binade,
  because a² has one more binade to occupy.
- The **reflector's overflow** in the top binade moves up by one. It remains in
  E4M3 and E5M2 and disappears in
  [cfloat<16,5>](../reflectors/range.md#the-top-binade-of-narrow-formats).
