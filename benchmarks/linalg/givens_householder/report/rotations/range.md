# Usable range of rotations

The norm ‖x‖ is representable whenever x is, apart from the very top of the
range. Its square is not. This page shows how much of the exponent range each
construction of the rotation loses to that difference.

![Usable part of the exponent range for four constructions of the rotation](../../figures/report_rotation_range.svg)

**Figure 1.** Usable range of each construction in ten representative types. The
grey bar is the full exponent range of the type; the coloured part is where no
sample fails.

## The unscaled form loses half the range

The square a² overflows once |a| exceeds the square root of the largest value,
and underflows below the square root of the smallest. The unscaled rotation is
therefore usable over the middle half of the range in every type of 16 bits or
more. In `float` the usable exponents are −74 to 63, out of −149 to 127. In
posit<16,2> they are −26 to 26. Exponents −28 and 28 also succeed, but −27 and 27
fail in every sample, which leaves the gaps in Figure 1.

The form of the failure depends on the arithmetic:

- **IEEE, large inputs:** r becomes infinite, so c = s = 0 and the operator is
  the zero matrix.
- **IEEE, fixed point and lns, small inputs:** r underflows to zero, and the
  routine returns the identity with a stored length of zero.
- **Posits, takums and lns, large inputs:** the square saturates, and the result
  is finite and wrong.
- **Posits and takums, small inputs:** the square is rounded up to the smallest
  positive value. The computed r is then far too large, and c and s are close to
  zero.
- **Fixed point, large inputs:** the square wraps or saturates, depending on the variant.

Only IEEE overflow announces itself through an infinity. In the other cases the
operator is wrong without any indication in its value.

## Scaling restores the range

Max-scaling removes the overflow. What remains are failures close to the ends of
the range, where r itself has few bits. They are confined to the last few
exponents in most types but reach further in narrow posits: posit<16,2> is
usable for exponents −43 to 44, out of −56 to 56.

Safe-scaling is free of failures in 77 of the 81 types. Three of the exceptions
are posits: posit<8,2>, posit<16,2> and posit<64,2> each fail at two isolated
exponents, ±11, ±27 and ±123. There the input lies just inside the thresholds
and is squared unscaled. The square is representable, as the thresholds promise,
but so close to the end of the posit's range that neighbouring values are
several binades apart, and rounding it destroys the result. The fourth is
takum<8>, whose precision is too low for the thresholds to be meaningful.
Power-of-two scaling has no failures in any type.

Freedom from failure is a weak requirement. The
[next section](accuracy.md) examines how accurate the operators are within their
usable range.
