#ifndef CFORMX_HXX
#define CFORMX_HXX

#include <loop_device.hxx>

#include <algorithm>
#include <cmath>
#include <type_traits>

namespace CFormX {

template <typename T, typename U>
CCTK_DEVICE CCTK_HOST constexpr T Power(T x, U y) {
  // If y is an integer, use exponentiation by squaring
  if constexpr (std::is_integral<U>::value) {
    if (y < 0) {
      return static_cast<T>(1) / Power(x, -y); // Handle negative exponents
    }
    T result = 1;
    while (y) {
      if (y % 2) {
        result *= x;
      }
      x *= x;
      y /= 2;
    }
    return result;
  } else {
    // Use std::pow for non-integer exponents
    return std::pow(x, y);
  }
}

CCTK_DEVICE CCTK_HOST constexpr CCTK_REAL Sqrt(CCTK_REAL x) {
  return std::sqrt(x);
}

CCTK_DEVICE CCTK_HOST constexpr CCTK_REAL Max(CCTK_REAL x, CCTK_REAL y) {
  return std::max(x, y);
}

} // namespace CFormX

#endif // #ifndef CFORMX_HXX
