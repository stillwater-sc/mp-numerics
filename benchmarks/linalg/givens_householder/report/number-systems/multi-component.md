# Double-double and quad-double

Double-double (dd) and quad-double (qd) represent a value as an unevaluated sum
of two or four doubles. They have the exponent range of a double, but not its
full precision over that range.

![Orthogonality error of four rotations in dd and qd](../../figures/report_dd_qd.svg)

**Figure 1.** Worst orthogonality error of the four rotations against the
exponent of the input. Points in the shaded band are failures.

## Precision is lost before the range ends

The low-order components of a dd are about 2⁻⁵³ times the size of the leading
one. Below about 2⁻⁹⁶⁹ they underflow, and the precision of the sum falls toward
that of a single double. In qd the effect begins earlier, below about 2⁻⁸⁶³,
because its last component is smaller still. The type can represent values down
to 2⁻¹⁰⁷⁴, but not to full precision.

Any intermediate in that zone carries its error into the result:

- The **unscaled** rotation squares its input. At the lower end of its usable
  range, for inputs of about 2⁻⁵²⁰, the squares lie in the zone. The error
  reaches 4.7×10²¹ eps in dd and 9.6×10⁵² eps in qd. In absolute terms both are
  about 2⁻³³, far worse than an ordinary double.
- The **max-scaled** rotation computes c and s from a rounded r, which lies in
  the zone when the input does. Its error grows steadily toward the bottom of
  the range.

## Thresholds that know where precision ends

The safe-scaled rotation scales its input whenever the larger square could fall
below the smallest *normal* value of the type. For dd and qd that value is
defined as the smallest magnitude at which all components are fully precise,
2⁻⁹⁶⁹ and 2⁻⁸⁶³, and not as the smallest normal double. With thresholds derived
from it, the larger square always stays out of the zone. The smaller one can
still enter it, but is then negligible in the sum. The rotation is accurate to
2.0 eps in dd and 0.13 eps in qd over the whole range.

This is the same role that the smallest normal value plays in an IEEE format:
below it, results are still representable but lose precision. Posits and takums
have no such value, because their precision decreases gradually from 1 outward.
That is why the same algorithm [fails to be accurate there](tapered.md).

## Scaling by a power of two

The power-of-two rotation keeps the squares near 1, where all components are
fully precise, and needs no thresholds. It is accurate to 1.8 eps in dd over the
whole range, and to 0.13 eps in qd. The LAPACK-sign reflector is accurate to 2.5
and 0.15 eps.
