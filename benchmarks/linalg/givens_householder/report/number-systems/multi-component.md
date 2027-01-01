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
that of a single double. In qd the effect begins earlier, because its last
component is smaller still.

The type's reported exponent range does not reveal this. The thresholds of the
safe-scaled rotation are derived from that range and admit squares that lie in
the zone of reduced precision. Near k = −507 the error reaches 6.5×10¹³ eps in
dd and 1.4×10⁴⁵ eps in qd. In absolute terms both are about 2⁻⁵⁹, close to the
precision of an ordinary double.

The unscaled and max-scaled rotations are affected in the same way, at the
exponents where their own intermediates enter that zone.

## Scaling by a power of two

The power-of-two rotation keeps the squares near 1, where all components are
fully precise. It is accurate to 3.8 eps in dd over the whole range, and to
0.13 eps in qd. The LAPACK-sign reflector is accurate to 4.2 and 0.15 eps.

These results lead to a general observation. The limits reported by
`std::numeric_limits` state where a type overflows, not where it is precise. For
multi-component types, as for posits and takums, a scaling algorithm needs the
second.
