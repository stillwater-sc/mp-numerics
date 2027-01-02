#pragma once
// mp-numerics -- a double that counts its operations.
//
// Running a generic algorithm on `counted` gives the double result and the number of
// operations it took, which the decompositions study (mp-numerics#14) compares between
// methods. + - * /, sqrt and a scaling by a power of two count as one operation each.
// Comparisons, abs and negation do not count. The counter is per thread.
//
// MTL5 scales a built-in type with ilogb and ldexp, and any other type with arithmetic that
// builds a table on first use. The specialization at the end gives `counted` the first form,
// so that it counts what double does.

#include <cmath>
#include <compare>
#include <cstdint>
#include <limits>
#include <type_traits>

#include <mtl/math/pow2_scaling.hpp>

namespace sw::mp_numerics {

class counted {
    double v;

    static counted of(double x) {
        ++operations();
        return counted(x);
    }

public:
    counted() = default;
    template <typename A>
        requires std::is_arithmetic_v<A>
    constexpr explicit counted(A a) noexcept : v(static_cast<double>(a)) {}
    constexpr explicit operator double() const noexcept { return v; }

    /// This thread's count. Assign 0 to start again.
    static std::uint64_t& operations() {
        static thread_local std::uint64_t n = 0;
        return n;
    }

    friend counted operator+(counted a, counted b) { return of(a.v + b.v); }
    friend counted operator-(counted a, counted b) { return of(a.v - b.v); }
    friend counted operator*(counted a, counted b) { return of(a.v * b.v); }
    friend counted operator/(counted a, counted b) { return of(a.v / b.v); }
    friend constexpr counted operator-(counted a) { return counted(-a.v); }
    counted& operator+=(counted o) { return *this = *this + o; }
    counted& operator-=(counted o) { return *this = *this - o; }
    counted& operator*=(counted o) { return *this = *this * o; }
    counted& operator/=(counted o) { return *this = *this / o; }

    friend constexpr bool operator==(counted a, counted b) noexcept { return a.v == b.v; }
    friend constexpr std::partial_ordering operator<=>(counted a, counted b) noexcept { return a.v <=> b.v; }

    friend counted sqrt(counted a) { return of(std::sqrt(a.v)); }
    friend counted ldexp(counted a, int e) { return of(std::ldexp(a.v, e)); }
    friend counted abs(counted a) { return counted(std::fabs(a.v)); }
    friend counted fabs(counted a) { return counted(std::fabs(a.v)); }
    friend counted frexp(counted a, int* e) { return counted(std::frexp(a.v, e)); }
    friend int ilogb(counted a) { return std::ilogb(a.v); }
    friend bool isnan(counted a) { return std::isnan(a.v); }
    friend bool isinf(counted a) { return std::isinf(a.v); }
    friend bool isfinite(counted a) { return std::isfinite(a.v); }
    friend bool signbit(counted a) { return std::signbit(a.v); }
};

} // namespace sw::mp_numerics

/// double's limits, as values of the counting type.
template <>
class std::numeric_limits<sw::mp_numerics::counted> : public std::numeric_limits<double> {
    using L = std::numeric_limits<double>;
    using C = sw::mp_numerics::counted;

public:
    static constexpr C min() noexcept { return C(L::min()); }
    static constexpr C max() noexcept { return C(L::max()); }
    static constexpr C lowest() noexcept { return C(L::lowest()); }
    static constexpr C epsilon() noexcept { return C(L::epsilon()); }
    static constexpr C round_error() noexcept { return C(L::round_error()); }
    static constexpr C infinity() noexcept { return C(L::infinity()); }
    static constexpr C quiet_NaN() noexcept { return C(L::quiet_NaN()); }
    static constexpr C signaling_NaN() noexcept { return C(L::signaling_NaN()); }
    static constexpr C denorm_min() noexcept { return C(L::denorm_min()); }
};

/// The scaling MTL5 uses for double.
template <>
struct mtl::math::pow2_scaling<sw::mp_numerics::counted> {
    using C = sw::mp_numerics::counted;
    static int exponent(C m) { return pow2_scaling<double>::exponent(double(m)); }
    static C scale(C x, int k) { return ldexp(x, k); }
};
