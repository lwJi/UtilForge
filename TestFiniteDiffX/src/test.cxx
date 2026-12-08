#include <loop_device.hxx>

#include <defs.hxx>

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <cformx.hxx>
#include <finitediffx_derivsGF3D5.hxx>
#include <finitediffx_derivsinline.hxx>
#include <finitediffx_dissinline.hxx>
#include <finitediffx_gf3d5factory.hxx>
#include <finitediffx_storedfields.hxx>

namespace TestFiniteDiffX {
using namespace Loop;
using namespace FiniteDiffX;
using namespace CFormX;

template <typename T>
constexpr T poly(const T kxx, const T kxy, const T kxz, const T kyy,
                 const T kyz, const T kzz, const T x, const T y, const T z) {
  const T cosx = cos(x);
  const T siny = sin(y);
  const T sinz = sin(z);
  return kxx * cosx * cosx + kxy * cosx * siny + kxz * cosx * sinz +
         kyy * siny * siny + kyz * siny * sinz + kzz * sinz * sinz;
}

template <typename T>
constexpr void poly_derivs(const T kxx, const T kxy, const T kxz, const T kyy,
                           const T kyz, const T kzz, const T x, const T y,
                           const T z, std::array<T, 3> &du,
                           std::array<T, 6> &ddu) {
  using std::sin, std::cos, std::sqrt;
  const T sinx = sin(x);
  const T siny = sin(y);
  const T sinz = sin(z);
  const T cosx = cos(x);
  const T cosy = cos(y);
  const T cosz = cos(z);
  du[0] = -2 * kxx * cosx * sinx - kxy * sinx * siny - kxz * sinx * sinz;
  du[1] = kxy * cosx * cosy + 2 * kyy * cosy * siny + kyz * cosy * sinz;
  du[2] = kxz * cosx * cosz + kyz * cosz * siny + 2 * kzz * cosz * sinz;
  ddu[0] = -2 * kxx * cosx * cosx + 2 * kxx * sinx * sinx - kxy * cosx * siny -
           kxz * cosx * sinz;
  ddu[1] = -kxy * cosy * sinx;
  ddu[2] = -kxz * cosz * sinx;
  ddu[3] = -kxy * cosx * siny + 2 * kyy * (cosy * cosy - siny * siny) -
           kyz * siny * sinz;
  ddu[4] = kyz * cosy * cosz;
  ddu[5] = -kxz * cosx * sinz - kyz * siny * sinz +
           2 * kzz * (cosz * cosz - sinz * sinz);
}

template <typename T>
constexpr T poly_diss(const T kxx, const T kxy, const T kxz, const T kyy,
                      const T kyz, const T kzz, const T x, const T y, const T z,
                      const int diss_order, const Arith::vect<T, dim> &dx) {
  using std::sin, std::cos, std::fabs;
  const T sinx = sin(x);
  const T siny = sin(y);
  const T sinz = sin(z);
  const T cosx = cos(x);
  const T cosy = cos(y);
  const T cosz = cos(z);
  int coeff = 0;

  switch (diss_order) {
  case 4:
    coeff = 8;
    break;
  case 6:
    coeff = -32;
    break;
  case 8:
    coeff = 128;
    break;
  case 10:
    coeff = -512;
    break;
  default:
    assert(0);
  }

  const int abc = fabs(coeff);
  const int sig = (abc == coeff) ? 1 : -1;
  return sig * ((abc * kxx * (cosx * cosx - sinx * sinx) + kxy * cosx * siny +
                 kxz * cosx * sinz) /
                    dx[0] +
                (-abc * kyy * (cosy * cosy - siny * siny) + kxy * cosx * siny +
                 kyz * siny * sinz) /
                    dx[1] +
                (-abc * kzz * (cosz * cosz - sinz * sinz) + kxz * cosx * sinz +
                 kyz * siny * sinz) /
                    dx[2]);
}

extern "C" void TestFiniteDiffX_SetError(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_TestFiniteDiffX_SetError;
  DECLARE_CCTK_PARAMETERS;

  loop_int<1, 1, 1>(cctkGH, [&](const PointDesc &p) {
    if (fabs(p.x) <= refined_radius && fabs(p.y) <= refined_radius &&
        fabs(p.z) <= refined_radius) {
      regrid_error(p.I) = 1;
    } else {
      regrid_error(p.I) = 0;
    }
  });
}

extern "C" void TestFiniteDiffX_Set(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_TestFiniteDiffX_Set;
  DECLARE_CCTK_PARAMETERS;

  using std::sin, std::cos;
  grid.loop_int_device<0, 0, 0>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const auto x0 = p.x + 0.1;
        const auto y0 = p.y + 0.1;
        const auto z0 = p.z + 0.1;
        chi(p.I) = poly(kxx, kxy, kxz, kyy, kyz, kzz, x0, y0, z0);
      });
}

extern "C" void TestFiniteDiffX_Sync(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_TestFiniteDiffX_Sync;
  // do nothing
}

// The live route: one kernel takes the derivatives where it uses them, and
// holds the stencils of the one order ORD. It is a named function template,
// as calc_derivs1st is (finitediffx_derivsGF3D5.hxx), and not a generic
// lambda: nvcc does not allow an extended lambda inside a generic lambda
// (CUDA Programming Guide, C++ language support, restrictions on extended
// lambdas).
template <int ORD> void derivs_live(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_TestFiniteDiffX_CalcDerivs;

  const array<CCTK_REAL, 3> invDxyz{1. / CCTK_DELTA_SPACE(0),
                                    1. / CCTK_DELTA_SPACE(1),
                                    1. / CCTK_DELTA_SPACE(2)};

  const GF3D2layout layout2(cctkGH, {0, 0, 0});

  const CCTK_REAL *gf_chi = chi;

  const GridDescBaseDevice grid(cctkGH);

  grid.loop_int_device<0, 0, 0>(
      grid.nghostzones, [=] ARITH_DEVICE(const PointDesc &p) ARITH_INLINE {
        const int ijk = layout2.linear(p.i, p.j, p.k);
        dxchi[ijk] = fd_1st<ORD, 1>(layout2, gf_chi, p.i, p.j, p.k, invDxyz);
        dychi[ijk] = fd_1st<ORD, 2>(layout2, gf_chi, p.i, p.j, p.k, invDxyz);
        dzchi[ijk] = fd_1st<ORD, 3>(layout2, gf_chi, p.i, p.j, p.k, invDxyz);
        dxxchi[ijk] =
            fd_2nd<ORD, 1, 1>(layout2, gf_chi, p.i, p.j, p.k, invDxyz);
        dxychi[ijk] =
            fd_2nd<ORD, 1, 2>(layout2, gf_chi, p.i, p.j, p.k, invDxyz);
        dxzchi[ijk] =
            fd_2nd<ORD, 1, 3>(layout2, gf_chi, p.i, p.j, p.k, invDxyz);
        dyychi[ijk] =
            fd_2nd<ORD, 2, 2>(layout2, gf_chi, p.i, p.j, p.k, invDxyz);
        dyzchi[ijk] =
            fd_2nd<ORD, 2, 3>(layout2, gf_chi, p.i, p.j, p.k, invDxyz);
        dzzchi[ijk] =
            fd_2nd<ORD, 3, 3>(layout2, gf_chi, p.i, p.j, p.k, invDxyz);
      });
}

// The stored route: one kernel stores d_y and d_z of chi, and a second one
// takes all nine derivatives where it uses them, the three mixed ones as
// stencils on the two stored arrays (finitediffx_storedfields.hxx).
template <int ORD> void derivs_stored(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_TestFiniteDiffX_CalcDerivs;

  const array<CCTK_REAL, 3> invDxyz{1. / CCTK_DELTA_SPACE(0),
                                    1. / CCTK_DELTA_SPACE(1),
                                    1. / CCTK_DELTA_SPACE(2)};

  const GF3D2layout layout2(cctkGH, {0, 0, 0});

  const CCTK_REAL *gf_chi = chi;

  const GridDescBaseDevice grid(cctkGH);

  // What is stored is this list: one field, so two arrays
  const GF3D5layout layout5 = get_GF3D5layout<0, 0, 0>(cctkGH);
  const StoredFields stored(layout5, gf_chi);
  stored.template store<ORD>(grid, layout2, invDxyz);

  const StoredStencils<CCTK_REAL> stencils{layout2, layout5, invDxyz};
  const Deriv1<ORD, 1, decltype(stencils)> calcderivs1_1{stencils};
  const Deriv1<ORD, 2, decltype(stencils)> calcderivs1_2{stencils};
  const Deriv1<ORD, 3, decltype(stencils)> calcderivs1_3{stencils};
  const Deriv2<ORD, 1, 1, decltype(stencils)> calcderivs2_11{stencils};
  const Deriv2<ORD, 1, 2, decltype(stencils)> calcderivs2_12{stencils};
  const Deriv2<ORD, 1, 3, decltype(stencils)> calcderivs2_13{stencils};
  const Deriv2<ORD, 2, 2, decltype(stencils)> calcderivs2_22{stencils};
  const Deriv2<ORD, 2, 3, decltype(stencils)> calcderivs2_23{stencils};
  const Deriv2<ORD, 3, 3, decltype(stencils)> calcderivs2_33{stencils};

  // The kernel captures a copy of the stored field, not the structured
  // binding, which a lambda cannot capture before C++20
  const auto &[stored_chi] = stored.fields();
  const auto schi = stored_chi;

  grid.loop_int_device<0, 0, 0>(
      grid.nghostzones, [=] ARITH_DEVICE(const PointDesc &p) ARITH_INLINE {
        const int ijk = layout2.linear(p.i, p.j, p.k);
        dxchi[ijk] = calcderivs1_1(schi, p.i, p.j, p.k);
        dychi[ijk] = calcderivs1_2(schi, p.i, p.j, p.k);
        dzchi[ijk] = calcderivs1_3(schi, p.i, p.j, p.k);
        dxxchi[ijk] = calcderivs2_11(schi, p.i, p.j, p.k);
        dxychi[ijk] = calcderivs2_12(schi, p.i, p.j, p.k);
        dxzchi[ijk] = calcderivs2_13(schi, p.i, p.j, p.k);
        dyychi[ijk] = calcderivs2_22(schi, p.i, p.j, p.k);
        dyzchi[ijk] = calcderivs2_23(schi, p.i, p.j, p.k);
        dzzchi[ijk] = calcderivs2_33(schi, p.i, p.j, p.k);
      });
}

extern "C" void TestFiniteDiffX_CalcDerivs(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_TestFiniteDiffX_CalcDerivs;
  DECLARE_CCTK_PARAMETERS;

  for (int d = 0; d < 3; ++d)
    if (cctk_nghostzones[d] < deriv_order / 2)
      CCTK_VERROR("Need at least %d ghost zones", deriv_order / 2);

  // The order is chosen here, on the host, once per call
  if (calc_derivs_live) {
    switch (deriv_order) {
    case 2:
      derivs_live<2>(CCTK_PASS_CTOC);
      break;
    case 4:
      derivs_live<4>(CCTK_PASS_CTOC);
      break;
    case 6:
      derivs_live<6>(CCTK_PASS_CTOC);
      break;
    case 8:
      derivs_live<8>(CCTK_PASS_CTOC);
      break;
    default:
      CCTK_VERROR("Unsupported deriv_order %d", int(deriv_order));
    }
  } else {
    switch (deriv_order) {
    case 2:
      derivs_stored<2>(CCTK_PASS_CTOC);
      break;
    case 4:
      derivs_stored<4>(CCTK_PASS_CTOC);
      break;
    case 6:
      derivs_stored<6>(CCTK_PASS_CTOC);
      break;
    case 8:
      derivs_stored<8>(CCTK_PASS_CTOC);
      break;
    default:
      CCTK_VERROR("Unsupported deriv_order %d", int(deriv_order));
    }
  }
}

extern "C" void TestFiniteDiffX_CalcDiss(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS_TestFiniteDiffX_CalcDiss;
  DECLARE_CCTK_PARAMETERS;

  for (int d = 0; d < 3; ++d)
    if (cctk_nghostzones[d] < deriv_order / 2)
      CCTK_VERROR("Need at least %d ghost zones", deriv_order / 2);

  const array<CCTK_REAL, 3> invDxyz{1. / CCTK_DELTA_SPACE(0),
                                    1. / CCTK_DELTA_SPACE(1),
                                    1. / CCTK_DELTA_SPACE(2)};

  const GF3D2layout layout2(cctkGH, {0, 0, 0});

  const GridDescBaseDevice grid(cctkGH);

  const int diss_order = deriv_order + 2;

  const auto calcdiss = [&](const CCTK_REAL *gf_, CCTK_REAL *gf_rhs_) {
    switch (diss_order) {
    case 4: {
      grid.loop_int_device<0, 0, 0>(
          grid.nghostzones,
          [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
            const int ijk = layout2.linear(p.i, p.j, p.k);
            gf_rhs_[ijk] = calc_diss<2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
          });
      break;
    }
    case 6: {
      grid.loop_int_device<0, 0, 0>(
          grid.nghostzones,
          [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
            const int ijk = layout2.linear(p.i, p.j, p.k);
            gf_rhs_[ijk] = calc_diss<4>(layout2, gf_, p.i, p.j, p.k, invDxyz);
          });
      break;
    }
    case 8: {
      grid.loop_int_device<0, 0, 0>(
          grid.nghostzones,
          [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
            const int ijk = layout2.linear(p.i, p.j, p.k);
            gf_rhs_[ijk] = calc_diss<6>(layout2, gf_, p.i, p.j, p.k, invDxyz);
          });
      break;
    }
    case 10: {
      grid.loop_int_device<0, 0, 0>(
          grid.nghostzones,
          [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
            const int ijk = layout2.linear(p.i, p.j, p.k);
            gf_rhs_[ijk] = calc_diss<8>(layout2, gf_, p.i, p.j, p.k, invDxyz);
          });
      break;
    }
    default:
      assert(0);
    }
  };

  calcdiss(chi, chi_diss);
}

extern "C" void TestFiniteDiffX_CalcError(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_TestFiniteDiffX_CalcError;
  DECLARE_CCTK_PARAMETERS;

  const Arith::vect<CCTK_REAL, dim> dx(std::array<CCTK_REAL, dim>{
      CCTK_DELTA_SPACE(0),
      CCTK_DELTA_SPACE(1),
      CCTK_DELTA_SPACE(2),
  });

  grid.loop_int_device<0, 0, 0>(
      grid.nghostzones, [=] ARITH_DEVICE(const PointDesc &p) ARITH_INLINE {
        const auto x0 = p.x + 0.1;
        const auto y0 = p.y + 0.1;
        const auto z0 = p.z + 0.1;

        // errors in derivs
        std::array<CCTK_REAL, 3> dchi;
        std::array<CCTK_REAL, 6> ddchi;
        poly_derivs(kxx, kxy, kxz, kyy, kyz, kzz, x0, y0, z0, dchi, ddchi);

        dxchi_error(p.I) = dxchi(p.I) - dchi[0];
        dychi_error(p.I) = dychi(p.I) - dchi[1];
        dzchi_error(p.I) = dzchi(p.I) - dchi[2];
        dxxchi_error(p.I) = dxxchi(p.I) - ddchi[0];
        dxychi_error(p.I) = dxychi(p.I) - ddchi[1];
        dxzchi_error(p.I) = dxzchi(p.I) - ddchi[2];
        dyychi_error(p.I) = dyychi(p.I) - ddchi[3];
        dyzchi_error(p.I) = dyzchi(p.I) - ddchi[4];
        dzzchi_error(p.I) = dzzchi(p.I) - ddchi[5];

        // errors in diss
        const int diss_order = deriv_order + 2;
        const CCTK_REAL diss =
            Power(-1, diss_order / 2 - 1) / Power(2, diss_order) *
            poly_diss(kxx, kxy, kxz, kyy, kyz, kzz, x0, y0, z0, diss_order, dx);
        chi_diss_error(p.I) = diss - chi_diss(p.I);
      });
}

} // namespace TestFiniteDiffX
