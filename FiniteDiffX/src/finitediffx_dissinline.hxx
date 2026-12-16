/* finitediffx_dissinline.hxx */
/* Produced with Generato */

#ifndef FINITEDIFFX_DISSINLINE_HXX
#define FINITEDIFFX_DISSINLINE_HXX

#include <loop_device.hxx>

#include <array>
#include <cmath>

#include "finitediffx_derivsinline.hxx"

namespace FiniteDiffX {
using namespace Arith;
using namespace Loop;

// The dissipation term of a point from its three line stencils: s1, s2
// and s3 are diss_N_oN<D>, or diss_N_oN_line, of the three directions,
// with N = deriv_order + 2. calc_diss computes the three and calls this;
// a kernel which has loaded the points itself calls it with its own
// (calc_derivs1st_diss in finitediffx_derivsGF3D5.hxx).
template <int deriv_order, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
calc_diss_lines(const T s1, const T s2, const T s3) {
  constexpr int diss_order = deriv_order + 2;
  constexpr int sign = diss_order % 4 == 0 ? -1 : +1;
  return sign / T(pown(2, deriv_order + 2)) * (s1 + s2 + s3);
}

template <int deriv_order, typename T>
CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T
calc_diss(const GF3D2layout &layout, const T *gf, int i, int j, int k,
          const std::array<T, 3> &invDx) {
  if constexpr (deriv_order == 2) {
    return calc_diss_lines<deriv_order>(
        diss_4_o4<1>(layout, gf, i, j, k, invDx),
        diss_4_o4<2>(layout, gf, i, j, k, invDx),
        diss_4_o4<3>(layout, gf, i, j, k, invDx));
  } else if constexpr (deriv_order == 4) {
    return calc_diss_lines<deriv_order>(
        diss_6_o6<1>(layout, gf, i, j, k, invDx),
        diss_6_o6<2>(layout, gf, i, j, k, invDx),
        diss_6_o6<3>(layout, gf, i, j, k, invDx));
  } else if constexpr (deriv_order == 6) {
    return calc_diss_lines<deriv_order>(
        diss_8_o8<1>(layout, gf, i, j, k, invDx),
        diss_8_o8<2>(layout, gf, i, j, k, invDx),
        diss_8_o8<3>(layout, gf, i, j, k, invDx));
  } else if constexpr (deriv_order == 8) {
    return calc_diss_lines<deriv_order>(
        diss_10_o10<1>(layout, gf, i, j, k, invDx),
        diss_10_o10<2>(layout, gf, i, j, k, invDx),
        diss_10_o10<3>(layout, gf, i, j, k, invDx));
  } else {
    assert(0);
  }
}

} // namespace FiniteDiffX

#endif // #ifndef FINITEDIFFX_DISSINLINE_HXX

/* finitediffx_dissinline.hxx */
