/* finitediffx_derivsGF3D5.hxx */
/* Produced with Generato */

#ifndef FINITEDIFFX_DERIVSGF3D5_HXX
#define FINITEDIFFX_DERIVSGF3D5_HXX

#include <loop_device.hxx>

#include <algorithm>
#include <array>
#include <cmath>

#include "finitediffx_derivsinline.hxx"
#include "finitediffx_dissinline.hxx"
#include "finitediffx_gf3d5factory.hxx"

namespace FiniteDiffX {
using namespace Loop;
using namespace std;

template <int CI, int CJ, int CK, typename T>
CCTK_ATTRIBUTE_NOINLINE void
calc_derivs1st(const GridDescBaseDevice &grid,
               const GF3D5layout &layout5,
               const array<GF3D5<T>, 3> &dgf,
               const GF3D2layout &layout2,
               const T *gf_,
               const array<T, 3> &invDxyz,
               const int deriv_order) {
  switch (deriv_order) {
  case 2: {
    grid.loop_int_device<CI, CJ, CK>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        dgf[0].ptr[ijk5] = fd_1_o2<1>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        dgf[1].ptr[ijk5] = fd_1_o2<2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        dgf[2].ptr[ijk5] = fd_1_o2<3>(layout2, gf_, p.i, p.j, p.k, invDxyz);
      });
    break;
  }
  case 4: {
    grid.loop_int_device<CI, CJ, CK>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        dgf[0].ptr[ijk5] = fd_1_o4<1>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        dgf[1].ptr[ijk5] = fd_1_o4<2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        dgf[2].ptr[ijk5] = fd_1_o4<3>(layout2, gf_, p.i, p.j, p.k, invDxyz);
      });
    break;
  }
  case 6: {
    grid.loop_int_device<CI, CJ, CK>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        dgf[0].ptr[ijk5] = fd_1_o6<1>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        dgf[1].ptr[ijk5] = fd_1_o6<2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        dgf[2].ptr[ijk5] = fd_1_o6<3>(layout2, gf_, p.i, p.j, p.k, invDxyz);
      });
    break;
  }
  case 8: {
    grid.loop_int_device<CI, CJ, CK>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        dgf[0].ptr[ijk5] = fd_1_o8<1>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        dgf[1].ptr[ijk5] = fd_1_o8<2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        dgf[2].ptr[ijk5] = fd_1_o8<3>(layout2, gf_, p.i, p.j, p.k, invDxyz);
      });
    break;
  }
  default:
    CCTK_VERROR("calc_derivs1st: unsupported deriv_order %d", deriv_order);
  }
}

template <int CI, int CJ, int CK, typename T>
CCTK_ATTRIBUTE_NOINLINE void
calc_derivs1st(const GridDescBaseDevice &grid,
               const GF3D5layout &layout5,
               const array<array<GF3D5<T>, 3>, 3> &dgf,
               const GF3D2layout &layout2,
               const array<const T *, 3> &gf_,
               const array<T, 3> &invDxyz,
               const int deriv_order) {
  for (int a = 0; a < 3; ++a)
    calc_derivs1st<CI, CJ, CK>(grid, layout5, dgf[a], layout2, gf_[a],
                               invDxyz, deriv_order);
}

template <int CI, int CJ, int CK, typename T>
CCTK_ATTRIBUTE_NOINLINE void
calc_derivs1st(const GridDescBaseDevice &grid,
               const GF3D5layout &layout5,
               const array<array<GF3D5<T>, 3>, 6> &dgf,
               const GF3D2layout &layout2,
               const array<const T *, 6> &gf_,
               const array<T, 3> &invDxyz,
               const int deriv_order) {
  for (int a = 0; a < 6; ++a)
    calc_derivs1st<CI, CJ, CK>(grid, layout5, dgf[a], layout2, gf_[a],
                               invDxyz, deriv_order);
}


// The three first derivatives on layout5 and, from the same kernel, the
// dissipation term of the field,
//
//   gf_diss_ = diss_coeff * calc_diss<diss_deriv_order>(gf_),
//
// on layout2, on the tile interior. diss_deriv_order is the template
// argument of calc_diss (finitediffx_dissinline.hxx), whose stencil reaches
// diss_deriv_order / 2 + 1 points. A kernel holds one derivative order and
// one dissipation order, and both are chosen here, on the host. It loads
// each point of gf_ once and calls the line forms of the stencils with the
// values: of two inlined stencils which load their own points, the device
// compiler did not share every load. A derivative is stored when its
// direction is done, which keeps the kernel from holding the points of
// all three lines at once.
template <int CI, int CJ, int CK, typename T>
CCTK_ATTRIBUTE_NOINLINE void
calc_derivs1st_diss(const GridDescBaseDevice &grid,
                    const GF3D5layout &layout5,
                    const array<GF3D5<T>, 3> &dgf,
                    const GF3D2layout &layout2,
                    const T *gf_,
                    T *gf_diss_,
                    const T diss_coeff,
                    const array<T, 3> &invDxyz,
                    const int deriv_order,
                    const int diss_deriv_order) {
  // The check of the ghost zones takes the stencil widths from the two
  // orders, so they are checked first
  if (deriv_order != 2 && deriv_order != 4 && deriv_order != 6 &&
      deriv_order != 8)
    CCTK_VERROR("calc_derivs1st_diss: unsupported deriv_order %d",
                deriv_order);
  if (diss_deriv_order != 2 && diss_deriv_order != 4 &&
      diss_deriv_order != 6 && diss_deriv_order != 8)
    CCTK_VERROR("calc_derivs1st_diss: unsupported diss_deriv_order %d",
                diss_deriv_order);

  // The kernel reads the grid function g points away in each direction:
  // the wider of the derivative stencil and the dissipation stencil
  const int g = std::max(deriv_order / 2, diss_deriv_order / 2 + 1);
  if (any(grid.nghostzones < g))
    CCTK_VERROR("calc_derivs1st_diss: deriv_order %d with diss_deriv_order "
                "%d needs at least %d ghost zones in each direction, and "
                "there are (%d, %d, %d)",
                deriv_order, diss_deriv_order, g, grid.nghostzones[0],
                grid.nghostzones[1], grid.nghostzones[2]);

  switch (deriv_order) {
  case 2: {
    switch (diss_deriv_order) {
    case 2: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T s1 = diss_4_o4_line(xm2, xm1, c0, xp1, xp2, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o2_line(xm1, xp1, invDxyz[0]);
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T s2 = diss_4_o4_line(ym2, ym1, c0, yp1, yp2, invDxyz[1]);
          dgf[1].ptr[ijk5] = fd_1_o2_line(ym1, yp1, invDxyz[1]);
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T s3 = diss_4_o4_line(zm2, zm1, c0, zp1, zp2, invDxyz[2]);
          dgf[2].ptr[ijk5] = fd_1_o2_line(zm1, zp1, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<2>(s1, s2, s3);
        });
      break;
    }
    case 4: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T s1 = diss_6_o6_line(xm3, xm2, xm1, c0, xp1, xp2, xp3, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o2_line(xm1, xp1, invDxyz[0]);
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T s2 = diss_6_o6_line(ym3, ym2, ym1, c0, yp1, yp2, yp3, invDxyz[1]);
          dgf[1].ptr[ijk5] = fd_1_o2_line(ym1, yp1, invDxyz[1]);
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T s3 = diss_6_o6_line(zm3, zm2, zm1, c0, zp1, zp2, zp3, invDxyz[2]);
          dgf[2].ptr[ijk5] = fd_1_o2_line(zm1, zp1, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<4>(s1, s2, s3);
        });
      break;
    }
    case 6: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T s1 = diss_8_o8_line(xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o2_line(xm1, xp1, invDxyz[0]);
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T s2 = diss_8_o8_line(ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, invDxyz[1]);
          dgf[1].ptr[ijk5] = fd_1_o2_line(ym1, yp1, invDxyz[1]);
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T s3 = diss_8_o8_line(zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, invDxyz[2]);
          dgf[2].ptr[ijk5] = fd_1_o2_line(zm1, zp1, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<6>(s1, s2, s3);
        });
      break;
    }
    case 8: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm5 = gf_[layout2.linear(p.i - 5, p.j, p.k)];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T xp5 = gf_[layout2.linear(p.i + 5, p.j, p.k)];
          const T s1 = diss_10_o10_line(xm5, xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, xp5, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o2_line(xm1, xp1, invDxyz[0]);
          const T ym5 = gf_[layout2.linear(p.i, p.j - 5, p.k)];
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T yp5 = gf_[layout2.linear(p.i, p.j + 5, p.k)];
          const T s2 = diss_10_o10_line(ym5, ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, yp5, invDxyz[1]);
          dgf[1].ptr[ijk5] = fd_1_o2_line(ym1, yp1, invDxyz[1]);
          const T zm5 = gf_[layout2.linear(p.i, p.j, p.k - 5)];
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T zp5 = gf_[layout2.linear(p.i, p.j, p.k + 5)];
          const T s3 = diss_10_o10_line(zm5, zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, zp5, invDxyz[2]);
          dgf[2].ptr[ijk5] = fd_1_o2_line(zm1, zp1, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<8>(s1, s2, s3);
        });
      break;
    }
    default:
      CCTK_VERROR("calc_derivs1st_diss: unsupported diss_deriv_order %d",
                  diss_deriv_order);
    }
    break;
  }
  case 4: {
    switch (diss_deriv_order) {
    case 2: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T s1 = diss_4_o4_line(xm2, xm1, c0, xp1, xp2, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o4_line(xm2, xm1, xp1, xp2, invDxyz[0]);
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T s2 = diss_4_o4_line(ym2, ym1, c0, yp1, yp2, invDxyz[1]);
          dgf[1].ptr[ijk5] = fd_1_o4_line(ym2, ym1, yp1, yp2, invDxyz[1]);
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T s3 = diss_4_o4_line(zm2, zm1, c0, zp1, zp2, invDxyz[2]);
          dgf[2].ptr[ijk5] = fd_1_o4_line(zm2, zm1, zp1, zp2, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<2>(s1, s2, s3);
        });
      break;
    }
    case 4: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T s1 = diss_6_o6_line(xm3, xm2, xm1, c0, xp1, xp2, xp3, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o4_line(xm2, xm1, xp1, xp2, invDxyz[0]);
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T s2 = diss_6_o6_line(ym3, ym2, ym1, c0, yp1, yp2, yp3, invDxyz[1]);
          dgf[1].ptr[ijk5] = fd_1_o4_line(ym2, ym1, yp1, yp2, invDxyz[1]);
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T s3 = diss_6_o6_line(zm3, zm2, zm1, c0, zp1, zp2, zp3, invDxyz[2]);
          dgf[2].ptr[ijk5] = fd_1_o4_line(zm2, zm1, zp1, zp2, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<4>(s1, s2, s3);
        });
      break;
    }
    case 6: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T s1 = diss_8_o8_line(xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o4_line(xm2, xm1, xp1, xp2, invDxyz[0]);
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T s2 = diss_8_o8_line(ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, invDxyz[1]);
          dgf[1].ptr[ijk5] = fd_1_o4_line(ym2, ym1, yp1, yp2, invDxyz[1]);
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T s3 = diss_8_o8_line(zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, invDxyz[2]);
          dgf[2].ptr[ijk5] = fd_1_o4_line(zm2, zm1, zp1, zp2, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<6>(s1, s2, s3);
        });
      break;
    }
    case 8: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm5 = gf_[layout2.linear(p.i - 5, p.j, p.k)];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T xp5 = gf_[layout2.linear(p.i + 5, p.j, p.k)];
          const T s1 = diss_10_o10_line(xm5, xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, xp5, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o4_line(xm2, xm1, xp1, xp2, invDxyz[0]);
          const T ym5 = gf_[layout2.linear(p.i, p.j - 5, p.k)];
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T yp5 = gf_[layout2.linear(p.i, p.j + 5, p.k)];
          const T s2 = diss_10_o10_line(ym5, ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, yp5, invDxyz[1]);
          dgf[1].ptr[ijk5] = fd_1_o4_line(ym2, ym1, yp1, yp2, invDxyz[1]);
          const T zm5 = gf_[layout2.linear(p.i, p.j, p.k - 5)];
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T zp5 = gf_[layout2.linear(p.i, p.j, p.k + 5)];
          const T s3 = diss_10_o10_line(zm5, zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, zp5, invDxyz[2]);
          dgf[2].ptr[ijk5] = fd_1_o4_line(zm2, zm1, zp1, zp2, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<8>(s1, s2, s3);
        });
      break;
    }
    default:
      CCTK_VERROR("calc_derivs1st_diss: unsupported diss_deriv_order %d",
                  diss_deriv_order);
    }
    break;
  }
  case 6: {
    switch (diss_deriv_order) {
    case 2: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T s1 = diss_4_o4_line(xm2, xm1, c0, xp1, xp2, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o6_line(xm3, xm2, xm1, xp1, xp2, xp3, invDxyz[0]);
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T s2 = diss_4_o4_line(ym2, ym1, c0, yp1, yp2, invDxyz[1]);
          dgf[1].ptr[ijk5] = fd_1_o6_line(ym3, ym2, ym1, yp1, yp2, yp3, invDxyz[1]);
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T s3 = diss_4_o4_line(zm2, zm1, c0, zp1, zp2, invDxyz[2]);
          dgf[2].ptr[ijk5] = fd_1_o6_line(zm3, zm2, zm1, zp1, zp2, zp3, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<2>(s1, s2, s3);
        });
      break;
    }
    case 4: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T s1 = diss_6_o6_line(xm3, xm2, xm1, c0, xp1, xp2, xp3, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o6_line(xm3, xm2, xm1, xp1, xp2, xp3, invDxyz[0]);
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T s2 = diss_6_o6_line(ym3, ym2, ym1, c0, yp1, yp2, yp3, invDxyz[1]);
          dgf[1].ptr[ijk5] = fd_1_o6_line(ym3, ym2, ym1, yp1, yp2, yp3, invDxyz[1]);
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T s3 = diss_6_o6_line(zm3, zm2, zm1, c0, zp1, zp2, zp3, invDxyz[2]);
          dgf[2].ptr[ijk5] = fd_1_o6_line(zm3, zm2, zm1, zp1, zp2, zp3, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<4>(s1, s2, s3);
        });
      break;
    }
    case 6: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T s1 = diss_8_o8_line(xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o6_line(xm3, xm2, xm1, xp1, xp2, xp3, invDxyz[0]);
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T s2 = diss_8_o8_line(ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, invDxyz[1]);
          dgf[1].ptr[ijk5] = fd_1_o6_line(ym3, ym2, ym1, yp1, yp2, yp3, invDxyz[1]);
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T s3 = diss_8_o8_line(zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, invDxyz[2]);
          dgf[2].ptr[ijk5] = fd_1_o6_line(zm3, zm2, zm1, zp1, zp2, zp3, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<6>(s1, s2, s3);
        });
      break;
    }
    case 8: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm5 = gf_[layout2.linear(p.i - 5, p.j, p.k)];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T xp5 = gf_[layout2.linear(p.i + 5, p.j, p.k)];
          const T s1 = diss_10_o10_line(xm5, xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, xp5, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o6_line(xm3, xm2, xm1, xp1, xp2, xp3, invDxyz[0]);
          const T ym5 = gf_[layout2.linear(p.i, p.j - 5, p.k)];
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T yp5 = gf_[layout2.linear(p.i, p.j + 5, p.k)];
          const T s2 = diss_10_o10_line(ym5, ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, yp5, invDxyz[1]);
          dgf[1].ptr[ijk5] = fd_1_o6_line(ym3, ym2, ym1, yp1, yp2, yp3, invDxyz[1]);
          const T zm5 = gf_[layout2.linear(p.i, p.j, p.k - 5)];
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T zp5 = gf_[layout2.linear(p.i, p.j, p.k + 5)];
          const T s3 = diss_10_o10_line(zm5, zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, zp5, invDxyz[2]);
          dgf[2].ptr[ijk5] = fd_1_o6_line(zm3, zm2, zm1, zp1, zp2, zp3, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<8>(s1, s2, s3);
        });
      break;
    }
    default:
      CCTK_VERROR("calc_derivs1st_diss: unsupported diss_deriv_order %d",
                  diss_deriv_order);
    }
    break;
  }
  case 8: {
    switch (diss_deriv_order) {
    case 2: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T s1 = diss_4_o4_line(xm2, xm1, c0, xp1, xp2, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o8_line(xm4, xm3, xm2, xm1, xp1, xp2, xp3, xp4, invDxyz[0]);
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T s2 = diss_4_o4_line(ym2, ym1, c0, yp1, yp2, invDxyz[1]);
          dgf[1].ptr[ijk5] = fd_1_o8_line(ym4, ym3, ym2, ym1, yp1, yp2, yp3, yp4, invDxyz[1]);
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T s3 = diss_4_o4_line(zm2, zm1, c0, zp1, zp2, invDxyz[2]);
          dgf[2].ptr[ijk5] = fd_1_o8_line(zm4, zm3, zm2, zm1, zp1, zp2, zp3, zp4, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<2>(s1, s2, s3);
        });
      break;
    }
    case 4: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T s1 = diss_6_o6_line(xm3, xm2, xm1, c0, xp1, xp2, xp3, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o8_line(xm4, xm3, xm2, xm1, xp1, xp2, xp3, xp4, invDxyz[0]);
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T s2 = diss_6_o6_line(ym3, ym2, ym1, c0, yp1, yp2, yp3, invDxyz[1]);
          dgf[1].ptr[ijk5] = fd_1_o8_line(ym4, ym3, ym2, ym1, yp1, yp2, yp3, yp4, invDxyz[1]);
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T s3 = diss_6_o6_line(zm3, zm2, zm1, c0, zp1, zp2, zp3, invDxyz[2]);
          dgf[2].ptr[ijk5] = fd_1_o8_line(zm4, zm3, zm2, zm1, zp1, zp2, zp3, zp4, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<4>(s1, s2, s3);
        });
      break;
    }
    case 6: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T s1 = diss_8_o8_line(xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o8_line(xm4, xm3, xm2, xm1, xp1, xp2, xp3, xp4, invDxyz[0]);
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T s2 = diss_8_o8_line(ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, invDxyz[1]);
          dgf[1].ptr[ijk5] = fd_1_o8_line(ym4, ym3, ym2, ym1, yp1, yp2, yp3, yp4, invDxyz[1]);
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T s3 = diss_8_o8_line(zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, invDxyz[2]);
          dgf[2].ptr[ijk5] = fd_1_o8_line(zm4, zm3, zm2, zm1, zp1, zp2, zp3, zp4, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<6>(s1, s2, s3);
        });
      break;
    }
    case 8: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm5 = gf_[layout2.linear(p.i - 5, p.j, p.k)];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T xp5 = gf_[layout2.linear(p.i + 5, p.j, p.k)];
          const T s1 = diss_10_o10_line(xm5, xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, xp5, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o8_line(xm4, xm3, xm2, xm1, xp1, xp2, xp3, xp4, invDxyz[0]);
          const T ym5 = gf_[layout2.linear(p.i, p.j - 5, p.k)];
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T yp5 = gf_[layout2.linear(p.i, p.j + 5, p.k)];
          const T s2 = diss_10_o10_line(ym5, ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, yp5, invDxyz[1]);
          dgf[1].ptr[ijk5] = fd_1_o8_line(ym4, ym3, ym2, ym1, yp1, yp2, yp3, yp4, invDxyz[1]);
          const T zm5 = gf_[layout2.linear(p.i, p.j, p.k - 5)];
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T zp5 = gf_[layout2.linear(p.i, p.j, p.k + 5)];
          const T s3 = diss_10_o10_line(zm5, zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, zp5, invDxyz[2]);
          dgf[2].ptr[ijk5] = fd_1_o8_line(zm4, zm3, zm2, zm1, zp1, zp2, zp3, zp4, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<8>(s1, s2, s3);
        });
      break;
    }
    default:
      CCTK_VERROR("calc_derivs1st_diss: unsupported diss_deriv_order %d",
                  diss_deriv_order);
    }
    break;
  }
  default:
    CCTK_VERROR("calc_derivs1st_diss: unsupported deriv_order %d",
                deriv_order);
  }
}

template <int CI, int CJ, int CK, typename T>
CCTK_ATTRIBUTE_NOINLINE void
calc_derivs1st_diss(const GridDescBaseDevice &grid,
                    const GF3D5layout &layout5,
                    const array<array<GF3D5<T>, 3>, 3> &dgf,
                    const GF3D2layout &layout2,
                    const array<const T *, 3> &gf_,
                    const array<T *, 3> &gf_diss_,
                    const T diss_coeff,
                    const array<T, 3> &invDxyz,
                    const int deriv_order,
                    const int diss_deriv_order) {
  for (int a = 0; a < 3; ++a)
    calc_derivs1st_diss<CI, CJ, CK>(grid, layout5, dgf[a], layout2, gf_[a],
                                    gf_diss_[a], diss_coeff, invDxyz,
                                    deriv_order, diss_deriv_order);
}

template <int CI, int CJ, int CK, typename T>
CCTK_ATTRIBUTE_NOINLINE void
calc_derivs1st_diss(const GridDescBaseDevice &grid,
                    const GF3D5layout &layout5,
                    const array<array<GF3D5<T>, 3>, 6> &dgf,
                    const GF3D2layout &layout2,
                    const array<const T *, 6> &gf_,
                    const array<T *, 6> &gf_diss_,
                    const T diss_coeff,
                    const array<T, 3> &invDxyz,
                    const int deriv_order,
                    const int diss_deriv_order) {
  for (int a = 0; a < 6; ++a)
    calc_derivs1st_diss<CI, CJ, CK>(grid, layout5, dgf[a], layout2, gf_[a],
                                    gf_diss_[a], diss_coeff, invDxyz,
                                    deriv_order, diss_deriv_order);
}


// The mixed second derivatives are first derivatives of stored first
// derivatives,
//
//   d_xy = D_x(d_y f),  d_xz = D_x(d_z f),  d_yz = D_y(d_z f),
//
// with D the first-derivative stencil of the order. The stencil of a mixed
// derivative in finitediffx_derivsinline.hxx is the product of two such
// stencils, so this reads the same field points and differs from it by
// roundoff. A call launches two kernels: the first stores d_y and d_z on
// the tile interior grown by deriv_order / 2 points in x and y, the second
// stores the other seven derivatives on the tile interior. layout5 must
// contain the grown box, as the one from get_GF3D5layout does.
template <int CI, int CJ, int CK, typename T>
CCTK_ATTRIBUTE_NOINLINE void
calc_derivs2nd(const GridDescBaseDevice &grid,
               const GF3D5layout &layout5,
               const array<GF3D5<T>, 3> &dgf,
               const array<GF3D5<T>, 6> &ddgf,
               const GF3D2layout &layout2,
               const T *gf_,
               const array<T, 3> &invDxyz,
               const int deriv_order) {
  // The checks below take the stencil width from deriv_order, so it is
  // checked first
  if (deriv_order != 2 && deriv_order != 4 && deriv_order != 6 &&
      deriv_order != 8)
    CCTK_VERROR("calc_derivs2nd: unsupported deriv_order %d", deriv_order);

  // Half the width of the stencils
  const int g = deriv_order / 2;

  // Both kernels read the grid function g points away in each direction
  if (any(grid.nghostzones < g))
    CCTK_VERROR("calc_derivs2nd: deriv_order %d needs at least %d ghost "
                "zones in each direction, and there are (%d, %d, %d)",
                deriv_order, g, grid.nghostzones[0], grid.nghostzones[1],
                grid.nghostzones[2]);

  // The tile interior: the box of the second kernel, and what the first
  // kernel tests its position against
  vect<int, dim> bnd_min, bnd_max;
  grid.boundary_box<CI, CJ, CK>(grid.nghostzones, bnd_min, bnd_max);
  vect<int, dim> imin, imax;
  grid.box_int<CI, CJ, CK>(grid.nghostzones, imin, imax);
  if (any(imax <= imin))
    return;
  // Plain copies for the kernel to capture, as the device loop makes of its
  // own bounds (loop_device.hxx)
  const int i0 = imin[0], i1 = imax[0];
  const int j0 = imin[1], j1 = imax[1];

  // The box of the first kernel
  vect<int, dim> gmin, gmax;
  box_int_grown_xy<CI, CJ, CK>(grid, g, g, gmin, gmax);

  // The first kernel writes outside the tile interior, and linear() checks
  // its indices under CCTK_DEBUG only. With enough ghost zones the layout
  // from get_GF3D5layout contains the box, so this is a layout built by
  // other means
  if (any(layout5.imin > gmin) || any(layout5.imax < gmax))
    CCTK_VERROR("calc_derivs2nd: the layout of the temporaries does not "
                "contain the tile interior grown by %d points in x and y. "
                "Build it with get_GF3D5layout",
                g);

  switch (deriv_order) {
  case 2: {
    // d_y and d_z, on the points where the second kernel reads them
    grid.loop_box_device<CI, CJ, CK>(
      bnd_min, bnd_max, gmin, gmax,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const bool xin = p.i >= i0 && p.i < i1;
        const bool yin = p.j >= j0 && p.j < j1;
        // A corner: nothing reads it
        if (!xin && !yin)
          return;
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        dgf[2].ptr[ijk5] = fd_1_o2<3>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        // d_y is read along x only
        if (yin)
          dgf[1].ptr[ijk5] = fd_1_o2<2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
      });
    // The rest: d_xy = D_x(d_y), d_xz = D_x(d_z), d_yz = D_y(d_z)
    grid.loop_int_device<CI, CJ, CK>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        dgf[0].ptr[ijk5] = fd_1_o2<1>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        ddgf[0].ptr[ijk5] = fd_2_o2<1, 1>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        ddgf[1].ptr[ijk5] = fd_1_o2<1>(layout5, dgf[1].ptr, p.i, p.j, p.k, invDxyz);
        ddgf[2].ptr[ijk5] = fd_1_o2<1>(layout5, dgf[2].ptr, p.i, p.j, p.k, invDxyz);
        ddgf[3].ptr[ijk5] = fd_2_o2<2, 2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        ddgf[4].ptr[ijk5] = fd_1_o2<2>(layout5, dgf[2].ptr, p.i, p.j, p.k, invDxyz);
        ddgf[5].ptr[ijk5] = fd_2_o2<3, 3>(layout2, gf_, p.i, p.j, p.k, invDxyz);
      });
    break;
  }
  case 4: {
    // d_y and d_z, on the points where the second kernel reads them
    grid.loop_box_device<CI, CJ, CK>(
      bnd_min, bnd_max, gmin, gmax,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const bool xin = p.i >= i0 && p.i < i1;
        const bool yin = p.j >= j0 && p.j < j1;
        // A corner: nothing reads it
        if (!xin && !yin)
          return;
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        dgf[2].ptr[ijk5] = fd_1_o4<3>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        // d_y is read along x only
        if (yin)
          dgf[1].ptr[ijk5] = fd_1_o4<2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
      });
    // The rest: d_xy = D_x(d_y), d_xz = D_x(d_z), d_yz = D_y(d_z)
    grid.loop_int_device<CI, CJ, CK>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        dgf[0].ptr[ijk5] = fd_1_o4<1>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        ddgf[0].ptr[ijk5] = fd_2_o4<1, 1>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        ddgf[1].ptr[ijk5] = fd_1_o4<1>(layout5, dgf[1].ptr, p.i, p.j, p.k, invDxyz);
        ddgf[2].ptr[ijk5] = fd_1_o4<1>(layout5, dgf[2].ptr, p.i, p.j, p.k, invDxyz);
        ddgf[3].ptr[ijk5] = fd_2_o4<2, 2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        ddgf[4].ptr[ijk5] = fd_1_o4<2>(layout5, dgf[2].ptr, p.i, p.j, p.k, invDxyz);
        ddgf[5].ptr[ijk5] = fd_2_o4<3, 3>(layout2, gf_, p.i, p.j, p.k, invDxyz);
      });
    break;
  }
  case 6: {
    // d_y and d_z, on the points where the second kernel reads them
    grid.loop_box_device<CI, CJ, CK>(
      bnd_min, bnd_max, gmin, gmax,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const bool xin = p.i >= i0 && p.i < i1;
        const bool yin = p.j >= j0 && p.j < j1;
        // A corner: nothing reads it
        if (!xin && !yin)
          return;
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        dgf[2].ptr[ijk5] = fd_1_o6<3>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        // d_y is read along x only
        if (yin)
          dgf[1].ptr[ijk5] = fd_1_o6<2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
      });
    // The rest: d_xy = D_x(d_y), d_xz = D_x(d_z), d_yz = D_y(d_z)
    grid.loop_int_device<CI, CJ, CK>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        dgf[0].ptr[ijk5] = fd_1_o6<1>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        ddgf[0].ptr[ijk5] = fd_2_o6<1, 1>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        ddgf[1].ptr[ijk5] = fd_1_o6<1>(layout5, dgf[1].ptr, p.i, p.j, p.k, invDxyz);
        ddgf[2].ptr[ijk5] = fd_1_o6<1>(layout5, dgf[2].ptr, p.i, p.j, p.k, invDxyz);
        ddgf[3].ptr[ijk5] = fd_2_o6<2, 2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        ddgf[4].ptr[ijk5] = fd_1_o6<2>(layout5, dgf[2].ptr, p.i, p.j, p.k, invDxyz);
        ddgf[5].ptr[ijk5] = fd_2_o6<3, 3>(layout2, gf_, p.i, p.j, p.k, invDxyz);
      });
    break;
  }
  case 8: {
    // d_y and d_z, on the points where the second kernel reads them
    grid.loop_box_device<CI, CJ, CK>(
      bnd_min, bnd_max, gmin, gmax,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const bool xin = p.i >= i0 && p.i < i1;
        const bool yin = p.j >= j0 && p.j < j1;
        // A corner: nothing reads it
        if (!xin && !yin)
          return;
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        dgf[2].ptr[ijk5] = fd_1_o8<3>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        // d_y is read along x only
        if (yin)
          dgf[1].ptr[ijk5] = fd_1_o8<2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
      });
    // The rest: d_xy = D_x(d_y), d_xz = D_x(d_z), d_yz = D_y(d_z)
    grid.loop_int_device<CI, CJ, CK>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        dgf[0].ptr[ijk5] = fd_1_o8<1>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        ddgf[0].ptr[ijk5] = fd_2_o8<1, 1>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        ddgf[1].ptr[ijk5] = fd_1_o8<1>(layout5, dgf[1].ptr, p.i, p.j, p.k, invDxyz);
        ddgf[2].ptr[ijk5] = fd_1_o8<1>(layout5, dgf[2].ptr, p.i, p.j, p.k, invDxyz);
        ddgf[3].ptr[ijk5] = fd_2_o8<2, 2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        ddgf[4].ptr[ijk5] = fd_1_o8<2>(layout5, dgf[2].ptr, p.i, p.j, p.k, invDxyz);
        ddgf[5].ptr[ijk5] = fd_2_o8<3, 3>(layout2, gf_, p.i, p.j, p.k, invDxyz);
      });
    break;
  }
  default:
    CCTK_VERROR("calc_derivs2nd: unsupported deriv_order %d", deriv_order);
  }
}

template <int CI, int CJ, int CK, typename T>
CCTK_ATTRIBUTE_NOINLINE void
calc_derivs2nd(const GridDescBaseDevice &grid,
               const GF3D5layout &layout5,
               const array<array<GF3D5<T>, 3>, 3> &dgf,
               const array<array<GF3D5<T>, 6>, 3> &ddgf,
               const GF3D2layout &layout2,
               const array<const T *, 3> &gf_,
               const array<T, 3> &invDxyz,
               const int deriv_order) {
  for (int a = 0; a < 3; ++a)
    calc_derivs2nd<CI, CJ, CK>(grid, layout5, dgf[a], ddgf[a],
                               layout2, gf_[a], invDxyz, deriv_order);
}

template <int CI, int CJ, int CK, typename T>
CCTK_ATTRIBUTE_NOINLINE void
calc_derivs2nd(const GridDescBaseDevice &grid,
               const GF3D5layout &layout5,
               const array<array<GF3D5<T>, 3>, 6> &dgf,
               const array<array<GF3D5<T>, 6>, 6> &ddgf,
               const GF3D2layout &layout2,
               const array<const T *, 6> &gf_,
               const array<T, 3> &invDxyz,
               const int deriv_order) {
  for (int a = 0; a < 6; ++a)
    calc_derivs2nd<CI, CJ, CK>(grid, layout5, dgf[a], ddgf[a],
                               layout2, gf_[a], invDxyz, deriv_order);
}


// calc_derivs2nd and, from its second kernel, the dissipation term of the
// field,
//
//   gf_diss_ = diss_coeff * calc_diss<diss_deriv_order>(gf_),
//
// on layout2, on the tile interior. The first kernel is that of
// calc_derivs2nd. The second holds one derivative order and one
// dissipation order, both chosen here, on the host. It loads each point of
// gf_ and of the two stored derivatives once and calls the line forms of
// the stencils with the values, as the kernel of calc_derivs1st_diss does,
// and stores a value when its line is done.
template <int CI, int CJ, int CK, typename T>
CCTK_ATTRIBUTE_NOINLINE void
calc_derivs2nd_diss(const GridDescBaseDevice &grid,
                    const GF3D5layout &layout5,
                    const array<GF3D5<T>, 3> &dgf,
                    const array<GF3D5<T>, 6> &ddgf,
                    const GF3D2layout &layout2,
                    const T *gf_,
                    T *gf_diss_,
                    const T diss_coeff,
                    const array<T, 3> &invDxyz,
                    const int deriv_order,
                    const int diss_deriv_order) {
  // The checks below take the stencil widths from the two orders, so they
  // are checked first
  if (deriv_order != 2 && deriv_order != 4 && deriv_order != 6 &&
      deriv_order != 8)
    CCTK_VERROR("calc_derivs2nd_diss: unsupported deriv_order %d",
                deriv_order);
  if (diss_deriv_order != 2 && diss_deriv_order != 4 &&
      diss_deriv_order != 6 && diss_deriv_order != 8)
    CCTK_VERROR("calc_derivs2nd_diss: unsupported diss_deriv_order %d",
                diss_deriv_order);

  // Half the width of the derivative stencils: what the first kernel's box
  // is grown by
  const int g = deriv_order / 2;

  // The second kernel also reads the grid function as far as the
  // dissipation stencil reaches
  const int reach = std::max(g, diss_deriv_order / 2 + 1);
  if (any(grid.nghostzones < reach))
    CCTK_VERROR("calc_derivs2nd_diss: deriv_order %d with diss_deriv_order "
                "%d needs at least %d ghost zones in each direction, and "
                "there are (%d, %d, %d)",
                deriv_order, diss_deriv_order, reach, grid.nghostzones[0],
                grid.nghostzones[1], grid.nghostzones[2]);

  // The tile interior: the box of the second kernel, and what the first
  // kernel tests its position against
  vect<int, dim> bnd_min, bnd_max;
  grid.boundary_box<CI, CJ, CK>(grid.nghostzones, bnd_min, bnd_max);
  vect<int, dim> imin, imax;
  grid.box_int<CI, CJ, CK>(grid.nghostzones, imin, imax);
  if (any(imax <= imin))
    return;
  // Plain copies for the kernel to capture, as the device loop makes of its
  // own bounds (loop_device.hxx)
  const int i0 = imin[0], i1 = imax[0];
  const int j0 = imin[1], j1 = imax[1];

  // The box of the first kernel
  vect<int, dim> gmin, gmax;
  box_int_grown_xy<CI, CJ, CK>(grid, g, g, gmin, gmax);

  // As in calc_derivs2nd: the first kernel writes outside the tile interior
  if (any(layout5.imin > gmin) || any(layout5.imax < gmax))
    CCTK_VERROR("calc_derivs2nd_diss: the layout of the temporaries does "
                "not contain the tile interior grown by %d points in x "
                "and y. Build it with get_GF3D5layout",
                g);

  switch (deriv_order) {
  case 2: {
    // d_y and d_z, on the points where the second kernel reads them
    grid.loop_box_device<CI, CJ, CK>(
      bnd_min, bnd_max, gmin, gmax,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const bool xin = p.i >= i0 && p.i < i1;
        const bool yin = p.j >= j0 && p.j < j1;
        // A corner: nothing reads it
        if (!xin && !yin)
          return;
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        dgf[2].ptr[ijk5] = fd_1_o2<3>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        // d_y is read along x only
        if (yin)
          dgf[1].ptr[ijk5] = fd_1_o2<2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
      });
    // The rest, as in calc_derivs2nd, and the dissipation term
    switch (diss_deriv_order) {
    case 2: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T s1 = diss_4_o4_line(xm2, xm1, c0, xp1, xp2, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o2_line(xm1, xp1, invDxyz[0]);
          ddgf[0].ptr[ijk5] = fd_2_o2_line(xm1, c0, xp1, invDxyz[0]);
          const T dyxm1 = dgf[1].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dyxp1 = dgf[1].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          ddgf[1].ptr[ijk5] = fd_1_o2_line(dyxm1, dyxp1, invDxyz[0]);
          const T dzxm1 = dgf[2].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dzxp1 = dgf[2].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          ddgf[2].ptr[ijk5] = fd_1_o2_line(dzxm1, dzxp1, invDxyz[0]);
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T s2 = diss_4_o4_line(ym2, ym1, c0, yp1, yp2, invDxyz[1]);
          ddgf[3].ptr[ijk5] = fd_2_o2_line(ym1, c0, yp1, invDxyz[1]);
          const T dzym1 = dgf[2].ptr[layout5.linear(p.i, p.j - 1, p.k)];
          const T dzyp1 = dgf[2].ptr[layout5.linear(p.i, p.j + 1, p.k)];
          ddgf[4].ptr[ijk5] = fd_1_o2_line(dzym1, dzyp1, invDxyz[1]);
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T s3 = diss_4_o4_line(zm2, zm1, c0, zp1, zp2, invDxyz[2]);
          ddgf[5].ptr[ijk5] = fd_2_o2_line(zm1, c0, zp1, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<2>(s1, s2, s3);
        });
      break;
    }
    case 4: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T s1 = diss_6_o6_line(xm3, xm2, xm1, c0, xp1, xp2, xp3, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o2_line(xm1, xp1, invDxyz[0]);
          ddgf[0].ptr[ijk5] = fd_2_o2_line(xm1, c0, xp1, invDxyz[0]);
          const T dyxm1 = dgf[1].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dyxp1 = dgf[1].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          ddgf[1].ptr[ijk5] = fd_1_o2_line(dyxm1, dyxp1, invDxyz[0]);
          const T dzxm1 = dgf[2].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dzxp1 = dgf[2].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          ddgf[2].ptr[ijk5] = fd_1_o2_line(dzxm1, dzxp1, invDxyz[0]);
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T s2 = diss_6_o6_line(ym3, ym2, ym1, c0, yp1, yp2, yp3, invDxyz[1]);
          ddgf[3].ptr[ijk5] = fd_2_o2_line(ym1, c0, yp1, invDxyz[1]);
          const T dzym1 = dgf[2].ptr[layout5.linear(p.i, p.j - 1, p.k)];
          const T dzyp1 = dgf[2].ptr[layout5.linear(p.i, p.j + 1, p.k)];
          ddgf[4].ptr[ijk5] = fd_1_o2_line(dzym1, dzyp1, invDxyz[1]);
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T s3 = diss_6_o6_line(zm3, zm2, zm1, c0, zp1, zp2, zp3, invDxyz[2]);
          ddgf[5].ptr[ijk5] = fd_2_o2_line(zm1, c0, zp1, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<4>(s1, s2, s3);
        });
      break;
    }
    case 6: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T s1 = diss_8_o8_line(xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o2_line(xm1, xp1, invDxyz[0]);
          ddgf[0].ptr[ijk5] = fd_2_o2_line(xm1, c0, xp1, invDxyz[0]);
          const T dyxm1 = dgf[1].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dyxp1 = dgf[1].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          ddgf[1].ptr[ijk5] = fd_1_o2_line(dyxm1, dyxp1, invDxyz[0]);
          const T dzxm1 = dgf[2].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dzxp1 = dgf[2].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          ddgf[2].ptr[ijk5] = fd_1_o2_line(dzxm1, dzxp1, invDxyz[0]);
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T s2 = diss_8_o8_line(ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, invDxyz[1]);
          ddgf[3].ptr[ijk5] = fd_2_o2_line(ym1, c0, yp1, invDxyz[1]);
          const T dzym1 = dgf[2].ptr[layout5.linear(p.i, p.j - 1, p.k)];
          const T dzyp1 = dgf[2].ptr[layout5.linear(p.i, p.j + 1, p.k)];
          ddgf[4].ptr[ijk5] = fd_1_o2_line(dzym1, dzyp1, invDxyz[1]);
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T s3 = diss_8_o8_line(zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, invDxyz[2]);
          ddgf[5].ptr[ijk5] = fd_2_o2_line(zm1, c0, zp1, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<6>(s1, s2, s3);
        });
      break;
    }
    case 8: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm5 = gf_[layout2.linear(p.i - 5, p.j, p.k)];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T xp5 = gf_[layout2.linear(p.i + 5, p.j, p.k)];
          const T s1 = diss_10_o10_line(xm5, xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, xp5, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o2_line(xm1, xp1, invDxyz[0]);
          ddgf[0].ptr[ijk5] = fd_2_o2_line(xm1, c0, xp1, invDxyz[0]);
          const T dyxm1 = dgf[1].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dyxp1 = dgf[1].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          ddgf[1].ptr[ijk5] = fd_1_o2_line(dyxm1, dyxp1, invDxyz[0]);
          const T dzxm1 = dgf[2].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dzxp1 = dgf[2].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          ddgf[2].ptr[ijk5] = fd_1_o2_line(dzxm1, dzxp1, invDxyz[0]);
          const T ym5 = gf_[layout2.linear(p.i, p.j - 5, p.k)];
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T yp5 = gf_[layout2.linear(p.i, p.j + 5, p.k)];
          const T s2 = diss_10_o10_line(ym5, ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, yp5, invDxyz[1]);
          ddgf[3].ptr[ijk5] = fd_2_o2_line(ym1, c0, yp1, invDxyz[1]);
          const T dzym1 = dgf[2].ptr[layout5.linear(p.i, p.j - 1, p.k)];
          const T dzyp1 = dgf[2].ptr[layout5.linear(p.i, p.j + 1, p.k)];
          ddgf[4].ptr[ijk5] = fd_1_o2_line(dzym1, dzyp1, invDxyz[1]);
          const T zm5 = gf_[layout2.linear(p.i, p.j, p.k - 5)];
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T zp5 = gf_[layout2.linear(p.i, p.j, p.k + 5)];
          const T s3 = diss_10_o10_line(zm5, zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, zp5, invDxyz[2]);
          ddgf[5].ptr[ijk5] = fd_2_o2_line(zm1, c0, zp1, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<8>(s1, s2, s3);
        });
      break;
    }
    default:
      CCTK_VERROR("calc_derivs2nd_diss: unsupported diss_deriv_order %d",
                  diss_deriv_order);
    }
    break;
  }
  case 4: {
    // d_y and d_z, on the points where the second kernel reads them
    grid.loop_box_device<CI, CJ, CK>(
      bnd_min, bnd_max, gmin, gmax,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const bool xin = p.i >= i0 && p.i < i1;
        const bool yin = p.j >= j0 && p.j < j1;
        // A corner: nothing reads it
        if (!xin && !yin)
          return;
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        dgf[2].ptr[ijk5] = fd_1_o4<3>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        // d_y is read along x only
        if (yin)
          dgf[1].ptr[ijk5] = fd_1_o4<2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
      });
    // The rest, as in calc_derivs2nd, and the dissipation term
    switch (diss_deriv_order) {
    case 2: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T s1 = diss_4_o4_line(xm2, xm1, c0, xp1, xp2, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o4_line(xm2, xm1, xp1, xp2, invDxyz[0]);
          ddgf[0].ptr[ijk5] = fd_2_o4_line(xm2, xm1, c0, xp1, xp2, invDxyz[0]);
          const T dyxm2 = dgf[1].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dyxm1 = dgf[1].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dyxp1 = dgf[1].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dyxp2 = dgf[1].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          ddgf[1].ptr[ijk5] = fd_1_o4_line(dyxm2, dyxm1, dyxp1, dyxp2, invDxyz[0]);
          const T dzxm2 = dgf[2].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dzxm1 = dgf[2].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dzxp1 = dgf[2].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dzxp2 = dgf[2].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          ddgf[2].ptr[ijk5] = fd_1_o4_line(dzxm2, dzxm1, dzxp1, dzxp2, invDxyz[0]);
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T s2 = diss_4_o4_line(ym2, ym1, c0, yp1, yp2, invDxyz[1]);
          ddgf[3].ptr[ijk5] = fd_2_o4_line(ym2, ym1, c0, yp1, yp2, invDxyz[1]);
          const T dzym2 = dgf[2].ptr[layout5.linear(p.i, p.j - 2, p.k)];
          const T dzym1 = dgf[2].ptr[layout5.linear(p.i, p.j - 1, p.k)];
          const T dzyp1 = dgf[2].ptr[layout5.linear(p.i, p.j + 1, p.k)];
          const T dzyp2 = dgf[2].ptr[layout5.linear(p.i, p.j + 2, p.k)];
          ddgf[4].ptr[ijk5] = fd_1_o4_line(dzym2, dzym1, dzyp1, dzyp2, invDxyz[1]);
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T s3 = diss_4_o4_line(zm2, zm1, c0, zp1, zp2, invDxyz[2]);
          ddgf[5].ptr[ijk5] = fd_2_o4_line(zm2, zm1, c0, zp1, zp2, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<2>(s1, s2, s3);
        });
      break;
    }
    case 4: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T s1 = diss_6_o6_line(xm3, xm2, xm1, c0, xp1, xp2, xp3, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o4_line(xm2, xm1, xp1, xp2, invDxyz[0]);
          ddgf[0].ptr[ijk5] = fd_2_o4_line(xm2, xm1, c0, xp1, xp2, invDxyz[0]);
          const T dyxm2 = dgf[1].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dyxm1 = dgf[1].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dyxp1 = dgf[1].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dyxp2 = dgf[1].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          ddgf[1].ptr[ijk5] = fd_1_o4_line(dyxm2, dyxm1, dyxp1, dyxp2, invDxyz[0]);
          const T dzxm2 = dgf[2].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dzxm1 = dgf[2].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dzxp1 = dgf[2].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dzxp2 = dgf[2].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          ddgf[2].ptr[ijk5] = fd_1_o4_line(dzxm2, dzxm1, dzxp1, dzxp2, invDxyz[0]);
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T s2 = diss_6_o6_line(ym3, ym2, ym1, c0, yp1, yp2, yp3, invDxyz[1]);
          ddgf[3].ptr[ijk5] = fd_2_o4_line(ym2, ym1, c0, yp1, yp2, invDxyz[1]);
          const T dzym2 = dgf[2].ptr[layout5.linear(p.i, p.j - 2, p.k)];
          const T dzym1 = dgf[2].ptr[layout5.linear(p.i, p.j - 1, p.k)];
          const T dzyp1 = dgf[2].ptr[layout5.linear(p.i, p.j + 1, p.k)];
          const T dzyp2 = dgf[2].ptr[layout5.linear(p.i, p.j + 2, p.k)];
          ddgf[4].ptr[ijk5] = fd_1_o4_line(dzym2, dzym1, dzyp1, dzyp2, invDxyz[1]);
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T s3 = diss_6_o6_line(zm3, zm2, zm1, c0, zp1, zp2, zp3, invDxyz[2]);
          ddgf[5].ptr[ijk5] = fd_2_o4_line(zm2, zm1, c0, zp1, zp2, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<4>(s1, s2, s3);
        });
      break;
    }
    case 6: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T s1 = diss_8_o8_line(xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o4_line(xm2, xm1, xp1, xp2, invDxyz[0]);
          ddgf[0].ptr[ijk5] = fd_2_o4_line(xm2, xm1, c0, xp1, xp2, invDxyz[0]);
          const T dyxm2 = dgf[1].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dyxm1 = dgf[1].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dyxp1 = dgf[1].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dyxp2 = dgf[1].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          ddgf[1].ptr[ijk5] = fd_1_o4_line(dyxm2, dyxm1, dyxp1, dyxp2, invDxyz[0]);
          const T dzxm2 = dgf[2].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dzxm1 = dgf[2].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dzxp1 = dgf[2].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dzxp2 = dgf[2].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          ddgf[2].ptr[ijk5] = fd_1_o4_line(dzxm2, dzxm1, dzxp1, dzxp2, invDxyz[0]);
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T s2 = diss_8_o8_line(ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, invDxyz[1]);
          ddgf[3].ptr[ijk5] = fd_2_o4_line(ym2, ym1, c0, yp1, yp2, invDxyz[1]);
          const T dzym2 = dgf[2].ptr[layout5.linear(p.i, p.j - 2, p.k)];
          const T dzym1 = dgf[2].ptr[layout5.linear(p.i, p.j - 1, p.k)];
          const T dzyp1 = dgf[2].ptr[layout5.linear(p.i, p.j + 1, p.k)];
          const T dzyp2 = dgf[2].ptr[layout5.linear(p.i, p.j + 2, p.k)];
          ddgf[4].ptr[ijk5] = fd_1_o4_line(dzym2, dzym1, dzyp1, dzyp2, invDxyz[1]);
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T s3 = diss_8_o8_line(zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, invDxyz[2]);
          ddgf[5].ptr[ijk5] = fd_2_o4_line(zm2, zm1, c0, zp1, zp2, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<6>(s1, s2, s3);
        });
      break;
    }
    case 8: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm5 = gf_[layout2.linear(p.i - 5, p.j, p.k)];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T xp5 = gf_[layout2.linear(p.i + 5, p.j, p.k)];
          const T s1 = diss_10_o10_line(xm5, xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, xp5, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o4_line(xm2, xm1, xp1, xp2, invDxyz[0]);
          ddgf[0].ptr[ijk5] = fd_2_o4_line(xm2, xm1, c0, xp1, xp2, invDxyz[0]);
          const T dyxm2 = dgf[1].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dyxm1 = dgf[1].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dyxp1 = dgf[1].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dyxp2 = dgf[1].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          ddgf[1].ptr[ijk5] = fd_1_o4_line(dyxm2, dyxm1, dyxp1, dyxp2, invDxyz[0]);
          const T dzxm2 = dgf[2].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dzxm1 = dgf[2].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dzxp1 = dgf[2].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dzxp2 = dgf[2].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          ddgf[2].ptr[ijk5] = fd_1_o4_line(dzxm2, dzxm1, dzxp1, dzxp2, invDxyz[0]);
          const T ym5 = gf_[layout2.linear(p.i, p.j - 5, p.k)];
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T yp5 = gf_[layout2.linear(p.i, p.j + 5, p.k)];
          const T s2 = diss_10_o10_line(ym5, ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, yp5, invDxyz[1]);
          ddgf[3].ptr[ijk5] = fd_2_o4_line(ym2, ym1, c0, yp1, yp2, invDxyz[1]);
          const T dzym2 = dgf[2].ptr[layout5.linear(p.i, p.j - 2, p.k)];
          const T dzym1 = dgf[2].ptr[layout5.linear(p.i, p.j - 1, p.k)];
          const T dzyp1 = dgf[2].ptr[layout5.linear(p.i, p.j + 1, p.k)];
          const T dzyp2 = dgf[2].ptr[layout5.linear(p.i, p.j + 2, p.k)];
          ddgf[4].ptr[ijk5] = fd_1_o4_line(dzym2, dzym1, dzyp1, dzyp2, invDxyz[1]);
          const T zm5 = gf_[layout2.linear(p.i, p.j, p.k - 5)];
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T zp5 = gf_[layout2.linear(p.i, p.j, p.k + 5)];
          const T s3 = diss_10_o10_line(zm5, zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, zp5, invDxyz[2]);
          ddgf[5].ptr[ijk5] = fd_2_o4_line(zm2, zm1, c0, zp1, zp2, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<8>(s1, s2, s3);
        });
      break;
    }
    default:
      CCTK_VERROR("calc_derivs2nd_diss: unsupported diss_deriv_order %d",
                  diss_deriv_order);
    }
    break;
  }
  case 6: {
    // d_y and d_z, on the points where the second kernel reads them
    grid.loop_box_device<CI, CJ, CK>(
      bnd_min, bnd_max, gmin, gmax,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const bool xin = p.i >= i0 && p.i < i1;
        const bool yin = p.j >= j0 && p.j < j1;
        // A corner: nothing reads it
        if (!xin && !yin)
          return;
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        dgf[2].ptr[ijk5] = fd_1_o6<3>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        // d_y is read along x only
        if (yin)
          dgf[1].ptr[ijk5] = fd_1_o6<2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
      });
    // The rest, as in calc_derivs2nd, and the dissipation term
    switch (diss_deriv_order) {
    case 2: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T s1 = diss_4_o4_line(xm2, xm1, c0, xp1, xp2, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o6_line(xm3, xm2, xm1, xp1, xp2, xp3, invDxyz[0]);
          ddgf[0].ptr[ijk5] = fd_2_o6_line(xm3, xm2, xm1, c0, xp1, xp2, xp3, invDxyz[0]);
          const T dyxm3 = dgf[1].ptr[layout5.linear(p.i - 3, p.j, p.k)];
          const T dyxm2 = dgf[1].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dyxm1 = dgf[1].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dyxp1 = dgf[1].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dyxp2 = dgf[1].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          const T dyxp3 = dgf[1].ptr[layout5.linear(p.i + 3, p.j, p.k)];
          ddgf[1].ptr[ijk5] = fd_1_o6_line(dyxm3, dyxm2, dyxm1, dyxp1, dyxp2, dyxp3, invDxyz[0]);
          const T dzxm3 = dgf[2].ptr[layout5.linear(p.i - 3, p.j, p.k)];
          const T dzxm2 = dgf[2].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dzxm1 = dgf[2].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dzxp1 = dgf[2].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dzxp2 = dgf[2].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          const T dzxp3 = dgf[2].ptr[layout5.linear(p.i + 3, p.j, p.k)];
          ddgf[2].ptr[ijk5] = fd_1_o6_line(dzxm3, dzxm2, dzxm1, dzxp1, dzxp2, dzxp3, invDxyz[0]);
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T s2 = diss_4_o4_line(ym2, ym1, c0, yp1, yp2, invDxyz[1]);
          ddgf[3].ptr[ijk5] = fd_2_o6_line(ym3, ym2, ym1, c0, yp1, yp2, yp3, invDxyz[1]);
          const T dzym3 = dgf[2].ptr[layout5.linear(p.i, p.j - 3, p.k)];
          const T dzym2 = dgf[2].ptr[layout5.linear(p.i, p.j - 2, p.k)];
          const T dzym1 = dgf[2].ptr[layout5.linear(p.i, p.j - 1, p.k)];
          const T dzyp1 = dgf[2].ptr[layout5.linear(p.i, p.j + 1, p.k)];
          const T dzyp2 = dgf[2].ptr[layout5.linear(p.i, p.j + 2, p.k)];
          const T dzyp3 = dgf[2].ptr[layout5.linear(p.i, p.j + 3, p.k)];
          ddgf[4].ptr[ijk5] = fd_1_o6_line(dzym3, dzym2, dzym1, dzyp1, dzyp2, dzyp3, invDxyz[1]);
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T s3 = diss_4_o4_line(zm2, zm1, c0, zp1, zp2, invDxyz[2]);
          ddgf[5].ptr[ijk5] = fd_2_o6_line(zm3, zm2, zm1, c0, zp1, zp2, zp3, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<2>(s1, s2, s3);
        });
      break;
    }
    case 4: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T s1 = diss_6_o6_line(xm3, xm2, xm1, c0, xp1, xp2, xp3, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o6_line(xm3, xm2, xm1, xp1, xp2, xp3, invDxyz[0]);
          ddgf[0].ptr[ijk5] = fd_2_o6_line(xm3, xm2, xm1, c0, xp1, xp2, xp3, invDxyz[0]);
          const T dyxm3 = dgf[1].ptr[layout5.linear(p.i - 3, p.j, p.k)];
          const T dyxm2 = dgf[1].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dyxm1 = dgf[1].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dyxp1 = dgf[1].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dyxp2 = dgf[1].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          const T dyxp3 = dgf[1].ptr[layout5.linear(p.i + 3, p.j, p.k)];
          ddgf[1].ptr[ijk5] = fd_1_o6_line(dyxm3, dyxm2, dyxm1, dyxp1, dyxp2, dyxp3, invDxyz[0]);
          const T dzxm3 = dgf[2].ptr[layout5.linear(p.i - 3, p.j, p.k)];
          const T dzxm2 = dgf[2].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dzxm1 = dgf[2].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dzxp1 = dgf[2].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dzxp2 = dgf[2].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          const T dzxp3 = dgf[2].ptr[layout5.linear(p.i + 3, p.j, p.k)];
          ddgf[2].ptr[ijk5] = fd_1_o6_line(dzxm3, dzxm2, dzxm1, dzxp1, dzxp2, dzxp3, invDxyz[0]);
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T s2 = diss_6_o6_line(ym3, ym2, ym1, c0, yp1, yp2, yp3, invDxyz[1]);
          ddgf[3].ptr[ijk5] = fd_2_o6_line(ym3, ym2, ym1, c0, yp1, yp2, yp3, invDxyz[1]);
          const T dzym3 = dgf[2].ptr[layout5.linear(p.i, p.j - 3, p.k)];
          const T dzym2 = dgf[2].ptr[layout5.linear(p.i, p.j - 2, p.k)];
          const T dzym1 = dgf[2].ptr[layout5.linear(p.i, p.j - 1, p.k)];
          const T dzyp1 = dgf[2].ptr[layout5.linear(p.i, p.j + 1, p.k)];
          const T dzyp2 = dgf[2].ptr[layout5.linear(p.i, p.j + 2, p.k)];
          const T dzyp3 = dgf[2].ptr[layout5.linear(p.i, p.j + 3, p.k)];
          ddgf[4].ptr[ijk5] = fd_1_o6_line(dzym3, dzym2, dzym1, dzyp1, dzyp2, dzyp3, invDxyz[1]);
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T s3 = diss_6_o6_line(zm3, zm2, zm1, c0, zp1, zp2, zp3, invDxyz[2]);
          ddgf[5].ptr[ijk5] = fd_2_o6_line(zm3, zm2, zm1, c0, zp1, zp2, zp3, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<4>(s1, s2, s3);
        });
      break;
    }
    case 6: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T s1 = diss_8_o8_line(xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o6_line(xm3, xm2, xm1, xp1, xp2, xp3, invDxyz[0]);
          ddgf[0].ptr[ijk5] = fd_2_o6_line(xm3, xm2, xm1, c0, xp1, xp2, xp3, invDxyz[0]);
          const T dyxm3 = dgf[1].ptr[layout5.linear(p.i - 3, p.j, p.k)];
          const T dyxm2 = dgf[1].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dyxm1 = dgf[1].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dyxp1 = dgf[1].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dyxp2 = dgf[1].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          const T dyxp3 = dgf[1].ptr[layout5.linear(p.i + 3, p.j, p.k)];
          ddgf[1].ptr[ijk5] = fd_1_o6_line(dyxm3, dyxm2, dyxm1, dyxp1, dyxp2, dyxp3, invDxyz[0]);
          const T dzxm3 = dgf[2].ptr[layout5.linear(p.i - 3, p.j, p.k)];
          const T dzxm2 = dgf[2].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dzxm1 = dgf[2].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dzxp1 = dgf[2].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dzxp2 = dgf[2].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          const T dzxp3 = dgf[2].ptr[layout5.linear(p.i + 3, p.j, p.k)];
          ddgf[2].ptr[ijk5] = fd_1_o6_line(dzxm3, dzxm2, dzxm1, dzxp1, dzxp2, dzxp3, invDxyz[0]);
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T s2 = diss_8_o8_line(ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, invDxyz[1]);
          ddgf[3].ptr[ijk5] = fd_2_o6_line(ym3, ym2, ym1, c0, yp1, yp2, yp3, invDxyz[1]);
          const T dzym3 = dgf[2].ptr[layout5.linear(p.i, p.j - 3, p.k)];
          const T dzym2 = dgf[2].ptr[layout5.linear(p.i, p.j - 2, p.k)];
          const T dzym1 = dgf[2].ptr[layout5.linear(p.i, p.j - 1, p.k)];
          const T dzyp1 = dgf[2].ptr[layout5.linear(p.i, p.j + 1, p.k)];
          const T dzyp2 = dgf[2].ptr[layout5.linear(p.i, p.j + 2, p.k)];
          const T dzyp3 = dgf[2].ptr[layout5.linear(p.i, p.j + 3, p.k)];
          ddgf[4].ptr[ijk5] = fd_1_o6_line(dzym3, dzym2, dzym1, dzyp1, dzyp2, dzyp3, invDxyz[1]);
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T s3 = diss_8_o8_line(zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, invDxyz[2]);
          ddgf[5].ptr[ijk5] = fd_2_o6_line(zm3, zm2, zm1, c0, zp1, zp2, zp3, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<6>(s1, s2, s3);
        });
      break;
    }
    case 8: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm5 = gf_[layout2.linear(p.i - 5, p.j, p.k)];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T xp5 = gf_[layout2.linear(p.i + 5, p.j, p.k)];
          const T s1 = diss_10_o10_line(xm5, xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, xp5, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o6_line(xm3, xm2, xm1, xp1, xp2, xp3, invDxyz[0]);
          ddgf[0].ptr[ijk5] = fd_2_o6_line(xm3, xm2, xm1, c0, xp1, xp2, xp3, invDxyz[0]);
          const T dyxm3 = dgf[1].ptr[layout5.linear(p.i - 3, p.j, p.k)];
          const T dyxm2 = dgf[1].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dyxm1 = dgf[1].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dyxp1 = dgf[1].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dyxp2 = dgf[1].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          const T dyxp3 = dgf[1].ptr[layout5.linear(p.i + 3, p.j, p.k)];
          ddgf[1].ptr[ijk5] = fd_1_o6_line(dyxm3, dyxm2, dyxm1, dyxp1, dyxp2, dyxp3, invDxyz[0]);
          const T dzxm3 = dgf[2].ptr[layout5.linear(p.i - 3, p.j, p.k)];
          const T dzxm2 = dgf[2].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dzxm1 = dgf[2].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dzxp1 = dgf[2].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dzxp2 = dgf[2].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          const T dzxp3 = dgf[2].ptr[layout5.linear(p.i + 3, p.j, p.k)];
          ddgf[2].ptr[ijk5] = fd_1_o6_line(dzxm3, dzxm2, dzxm1, dzxp1, dzxp2, dzxp3, invDxyz[0]);
          const T ym5 = gf_[layout2.linear(p.i, p.j - 5, p.k)];
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T yp5 = gf_[layout2.linear(p.i, p.j + 5, p.k)];
          const T s2 = diss_10_o10_line(ym5, ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, yp5, invDxyz[1]);
          ddgf[3].ptr[ijk5] = fd_2_o6_line(ym3, ym2, ym1, c0, yp1, yp2, yp3, invDxyz[1]);
          const T dzym3 = dgf[2].ptr[layout5.linear(p.i, p.j - 3, p.k)];
          const T dzym2 = dgf[2].ptr[layout5.linear(p.i, p.j - 2, p.k)];
          const T dzym1 = dgf[2].ptr[layout5.linear(p.i, p.j - 1, p.k)];
          const T dzyp1 = dgf[2].ptr[layout5.linear(p.i, p.j + 1, p.k)];
          const T dzyp2 = dgf[2].ptr[layout5.linear(p.i, p.j + 2, p.k)];
          const T dzyp3 = dgf[2].ptr[layout5.linear(p.i, p.j + 3, p.k)];
          ddgf[4].ptr[ijk5] = fd_1_o6_line(dzym3, dzym2, dzym1, dzyp1, dzyp2, dzyp3, invDxyz[1]);
          const T zm5 = gf_[layout2.linear(p.i, p.j, p.k - 5)];
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T zp5 = gf_[layout2.linear(p.i, p.j, p.k + 5)];
          const T s3 = diss_10_o10_line(zm5, zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, zp5, invDxyz[2]);
          ddgf[5].ptr[ijk5] = fd_2_o6_line(zm3, zm2, zm1, c0, zp1, zp2, zp3, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<8>(s1, s2, s3);
        });
      break;
    }
    default:
      CCTK_VERROR("calc_derivs2nd_diss: unsupported diss_deriv_order %d",
                  diss_deriv_order);
    }
    break;
  }
  case 8: {
    // d_y and d_z, on the points where the second kernel reads them
    grid.loop_box_device<CI, CJ, CK>(
      bnd_min, bnd_max, gmin, gmax,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const bool xin = p.i >= i0 && p.i < i1;
        const bool yin = p.j >= j0 && p.j < j1;
        // A corner: nothing reads it
        if (!xin && !yin)
          return;
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        dgf[2].ptr[ijk5] = fd_1_o8<3>(layout2, gf_, p.i, p.j, p.k, invDxyz);
        // d_y is read along x only
        if (yin)
          dgf[1].ptr[ijk5] = fd_1_o8<2>(layout2, gf_, p.i, p.j, p.k, invDxyz);
      });
    // The rest, as in calc_derivs2nd, and the dissipation term
    switch (diss_deriv_order) {
    case 2: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T s1 = diss_4_o4_line(xm2, xm1, c0, xp1, xp2, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o8_line(xm4, xm3, xm2, xm1, xp1, xp2, xp3, xp4, invDxyz[0]);
          ddgf[0].ptr[ijk5] = fd_2_o8_line(xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, invDxyz[0]);
          const T dyxm4 = dgf[1].ptr[layout5.linear(p.i - 4, p.j, p.k)];
          const T dyxm3 = dgf[1].ptr[layout5.linear(p.i - 3, p.j, p.k)];
          const T dyxm2 = dgf[1].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dyxm1 = dgf[1].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dyxp1 = dgf[1].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dyxp2 = dgf[1].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          const T dyxp3 = dgf[1].ptr[layout5.linear(p.i + 3, p.j, p.k)];
          const T dyxp4 = dgf[1].ptr[layout5.linear(p.i + 4, p.j, p.k)];
          ddgf[1].ptr[ijk5] = fd_1_o8_line(dyxm4, dyxm3, dyxm2, dyxm1, dyxp1, dyxp2, dyxp3, dyxp4, invDxyz[0]);
          const T dzxm4 = dgf[2].ptr[layout5.linear(p.i - 4, p.j, p.k)];
          const T dzxm3 = dgf[2].ptr[layout5.linear(p.i - 3, p.j, p.k)];
          const T dzxm2 = dgf[2].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dzxm1 = dgf[2].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dzxp1 = dgf[2].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dzxp2 = dgf[2].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          const T dzxp3 = dgf[2].ptr[layout5.linear(p.i + 3, p.j, p.k)];
          const T dzxp4 = dgf[2].ptr[layout5.linear(p.i + 4, p.j, p.k)];
          ddgf[2].ptr[ijk5] = fd_1_o8_line(dzxm4, dzxm3, dzxm2, dzxm1, dzxp1, dzxp2, dzxp3, dzxp4, invDxyz[0]);
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T s2 = diss_4_o4_line(ym2, ym1, c0, yp1, yp2, invDxyz[1]);
          ddgf[3].ptr[ijk5] = fd_2_o8_line(ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, invDxyz[1]);
          const T dzym4 = dgf[2].ptr[layout5.linear(p.i, p.j - 4, p.k)];
          const T dzym3 = dgf[2].ptr[layout5.linear(p.i, p.j - 3, p.k)];
          const T dzym2 = dgf[2].ptr[layout5.linear(p.i, p.j - 2, p.k)];
          const T dzym1 = dgf[2].ptr[layout5.linear(p.i, p.j - 1, p.k)];
          const T dzyp1 = dgf[2].ptr[layout5.linear(p.i, p.j + 1, p.k)];
          const T dzyp2 = dgf[2].ptr[layout5.linear(p.i, p.j + 2, p.k)];
          const T dzyp3 = dgf[2].ptr[layout5.linear(p.i, p.j + 3, p.k)];
          const T dzyp4 = dgf[2].ptr[layout5.linear(p.i, p.j + 4, p.k)];
          ddgf[4].ptr[ijk5] = fd_1_o8_line(dzym4, dzym3, dzym2, dzym1, dzyp1, dzyp2, dzyp3, dzyp4, invDxyz[1]);
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T s3 = diss_4_o4_line(zm2, zm1, c0, zp1, zp2, invDxyz[2]);
          ddgf[5].ptr[ijk5] = fd_2_o8_line(zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<2>(s1, s2, s3);
        });
      break;
    }
    case 4: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T s1 = diss_6_o6_line(xm3, xm2, xm1, c0, xp1, xp2, xp3, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o8_line(xm4, xm3, xm2, xm1, xp1, xp2, xp3, xp4, invDxyz[0]);
          ddgf[0].ptr[ijk5] = fd_2_o8_line(xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, invDxyz[0]);
          const T dyxm4 = dgf[1].ptr[layout5.linear(p.i - 4, p.j, p.k)];
          const T dyxm3 = dgf[1].ptr[layout5.linear(p.i - 3, p.j, p.k)];
          const T dyxm2 = dgf[1].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dyxm1 = dgf[1].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dyxp1 = dgf[1].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dyxp2 = dgf[1].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          const T dyxp3 = dgf[1].ptr[layout5.linear(p.i + 3, p.j, p.k)];
          const T dyxp4 = dgf[1].ptr[layout5.linear(p.i + 4, p.j, p.k)];
          ddgf[1].ptr[ijk5] = fd_1_o8_line(dyxm4, dyxm3, dyxm2, dyxm1, dyxp1, dyxp2, dyxp3, dyxp4, invDxyz[0]);
          const T dzxm4 = dgf[2].ptr[layout5.linear(p.i - 4, p.j, p.k)];
          const T dzxm3 = dgf[2].ptr[layout5.linear(p.i - 3, p.j, p.k)];
          const T dzxm2 = dgf[2].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dzxm1 = dgf[2].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dzxp1 = dgf[2].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dzxp2 = dgf[2].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          const T dzxp3 = dgf[2].ptr[layout5.linear(p.i + 3, p.j, p.k)];
          const T dzxp4 = dgf[2].ptr[layout5.linear(p.i + 4, p.j, p.k)];
          ddgf[2].ptr[ijk5] = fd_1_o8_line(dzxm4, dzxm3, dzxm2, dzxm1, dzxp1, dzxp2, dzxp3, dzxp4, invDxyz[0]);
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T s2 = diss_6_o6_line(ym3, ym2, ym1, c0, yp1, yp2, yp3, invDxyz[1]);
          ddgf[3].ptr[ijk5] = fd_2_o8_line(ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, invDxyz[1]);
          const T dzym4 = dgf[2].ptr[layout5.linear(p.i, p.j - 4, p.k)];
          const T dzym3 = dgf[2].ptr[layout5.linear(p.i, p.j - 3, p.k)];
          const T dzym2 = dgf[2].ptr[layout5.linear(p.i, p.j - 2, p.k)];
          const T dzym1 = dgf[2].ptr[layout5.linear(p.i, p.j - 1, p.k)];
          const T dzyp1 = dgf[2].ptr[layout5.linear(p.i, p.j + 1, p.k)];
          const T dzyp2 = dgf[2].ptr[layout5.linear(p.i, p.j + 2, p.k)];
          const T dzyp3 = dgf[2].ptr[layout5.linear(p.i, p.j + 3, p.k)];
          const T dzyp4 = dgf[2].ptr[layout5.linear(p.i, p.j + 4, p.k)];
          ddgf[4].ptr[ijk5] = fd_1_o8_line(dzym4, dzym3, dzym2, dzym1, dzyp1, dzyp2, dzyp3, dzyp4, invDxyz[1]);
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T s3 = diss_6_o6_line(zm3, zm2, zm1, c0, zp1, zp2, zp3, invDxyz[2]);
          ddgf[5].ptr[ijk5] = fd_2_o8_line(zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<4>(s1, s2, s3);
        });
      break;
    }
    case 6: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T s1 = diss_8_o8_line(xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o8_line(xm4, xm3, xm2, xm1, xp1, xp2, xp3, xp4, invDxyz[0]);
          ddgf[0].ptr[ijk5] = fd_2_o8_line(xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, invDxyz[0]);
          const T dyxm4 = dgf[1].ptr[layout5.linear(p.i - 4, p.j, p.k)];
          const T dyxm3 = dgf[1].ptr[layout5.linear(p.i - 3, p.j, p.k)];
          const T dyxm2 = dgf[1].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dyxm1 = dgf[1].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dyxp1 = dgf[1].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dyxp2 = dgf[1].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          const T dyxp3 = dgf[1].ptr[layout5.linear(p.i + 3, p.j, p.k)];
          const T dyxp4 = dgf[1].ptr[layout5.linear(p.i + 4, p.j, p.k)];
          ddgf[1].ptr[ijk5] = fd_1_o8_line(dyxm4, dyxm3, dyxm2, dyxm1, dyxp1, dyxp2, dyxp3, dyxp4, invDxyz[0]);
          const T dzxm4 = dgf[2].ptr[layout5.linear(p.i - 4, p.j, p.k)];
          const T dzxm3 = dgf[2].ptr[layout5.linear(p.i - 3, p.j, p.k)];
          const T dzxm2 = dgf[2].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dzxm1 = dgf[2].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dzxp1 = dgf[2].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dzxp2 = dgf[2].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          const T dzxp3 = dgf[2].ptr[layout5.linear(p.i + 3, p.j, p.k)];
          const T dzxp4 = dgf[2].ptr[layout5.linear(p.i + 4, p.j, p.k)];
          ddgf[2].ptr[ijk5] = fd_1_o8_line(dzxm4, dzxm3, dzxm2, dzxm1, dzxp1, dzxp2, dzxp3, dzxp4, invDxyz[0]);
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T s2 = diss_8_o8_line(ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, invDxyz[1]);
          ddgf[3].ptr[ijk5] = fd_2_o8_line(ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, invDxyz[1]);
          const T dzym4 = dgf[2].ptr[layout5.linear(p.i, p.j - 4, p.k)];
          const T dzym3 = dgf[2].ptr[layout5.linear(p.i, p.j - 3, p.k)];
          const T dzym2 = dgf[2].ptr[layout5.linear(p.i, p.j - 2, p.k)];
          const T dzym1 = dgf[2].ptr[layout5.linear(p.i, p.j - 1, p.k)];
          const T dzyp1 = dgf[2].ptr[layout5.linear(p.i, p.j + 1, p.k)];
          const T dzyp2 = dgf[2].ptr[layout5.linear(p.i, p.j + 2, p.k)];
          const T dzyp3 = dgf[2].ptr[layout5.linear(p.i, p.j + 3, p.k)];
          const T dzyp4 = dgf[2].ptr[layout5.linear(p.i, p.j + 4, p.k)];
          ddgf[4].ptr[ijk5] = fd_1_o8_line(dzym4, dzym3, dzym2, dzym1, dzyp1, dzyp2, dzyp3, dzyp4, invDxyz[1]);
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T s3 = diss_8_o8_line(zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, invDxyz[2]);
          ddgf[5].ptr[ijk5] = fd_2_o8_line(zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<6>(s1, s2, s3);
        });
      break;
    }
    case 8: {
      grid.loop_int_device<CI, CJ, CK>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const int ijk = layout2.linear(p.i, p.j, p.k);
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          const T c0 = gf_[ijk];
          const T xm5 = gf_[layout2.linear(p.i - 5, p.j, p.k)];
          const T xm4 = gf_[layout2.linear(p.i - 4, p.j, p.k)];
          const T xm3 = gf_[layout2.linear(p.i - 3, p.j, p.k)];
          const T xm2 = gf_[layout2.linear(p.i - 2, p.j, p.k)];
          const T xm1 = gf_[layout2.linear(p.i - 1, p.j, p.k)];
          const T xp1 = gf_[layout2.linear(p.i + 1, p.j, p.k)];
          const T xp2 = gf_[layout2.linear(p.i + 2, p.j, p.k)];
          const T xp3 = gf_[layout2.linear(p.i + 3, p.j, p.k)];
          const T xp4 = gf_[layout2.linear(p.i + 4, p.j, p.k)];
          const T xp5 = gf_[layout2.linear(p.i + 5, p.j, p.k)];
          const T s1 = diss_10_o10_line(xm5, xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, xp5, invDxyz[0]);
          dgf[0].ptr[ijk5] = fd_1_o8_line(xm4, xm3, xm2, xm1, xp1, xp2, xp3, xp4, invDxyz[0]);
          ddgf[0].ptr[ijk5] = fd_2_o8_line(xm4, xm3, xm2, xm1, c0, xp1, xp2, xp3, xp4, invDxyz[0]);
          const T dyxm4 = dgf[1].ptr[layout5.linear(p.i - 4, p.j, p.k)];
          const T dyxm3 = dgf[1].ptr[layout5.linear(p.i - 3, p.j, p.k)];
          const T dyxm2 = dgf[1].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dyxm1 = dgf[1].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dyxp1 = dgf[1].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dyxp2 = dgf[1].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          const T dyxp3 = dgf[1].ptr[layout5.linear(p.i + 3, p.j, p.k)];
          const T dyxp4 = dgf[1].ptr[layout5.linear(p.i + 4, p.j, p.k)];
          ddgf[1].ptr[ijk5] = fd_1_o8_line(dyxm4, dyxm3, dyxm2, dyxm1, dyxp1, dyxp2, dyxp3, dyxp4, invDxyz[0]);
          const T dzxm4 = dgf[2].ptr[layout5.linear(p.i - 4, p.j, p.k)];
          const T dzxm3 = dgf[2].ptr[layout5.linear(p.i - 3, p.j, p.k)];
          const T dzxm2 = dgf[2].ptr[layout5.linear(p.i - 2, p.j, p.k)];
          const T dzxm1 = dgf[2].ptr[layout5.linear(p.i - 1, p.j, p.k)];
          const T dzxp1 = dgf[2].ptr[layout5.linear(p.i + 1, p.j, p.k)];
          const T dzxp2 = dgf[2].ptr[layout5.linear(p.i + 2, p.j, p.k)];
          const T dzxp3 = dgf[2].ptr[layout5.linear(p.i + 3, p.j, p.k)];
          const T dzxp4 = dgf[2].ptr[layout5.linear(p.i + 4, p.j, p.k)];
          ddgf[2].ptr[ijk5] = fd_1_o8_line(dzxm4, dzxm3, dzxm2, dzxm1, dzxp1, dzxp2, dzxp3, dzxp4, invDxyz[0]);
          const T ym5 = gf_[layout2.linear(p.i, p.j - 5, p.k)];
          const T ym4 = gf_[layout2.linear(p.i, p.j - 4, p.k)];
          const T ym3 = gf_[layout2.linear(p.i, p.j - 3, p.k)];
          const T ym2 = gf_[layout2.linear(p.i, p.j - 2, p.k)];
          const T ym1 = gf_[layout2.linear(p.i, p.j - 1, p.k)];
          const T yp1 = gf_[layout2.linear(p.i, p.j + 1, p.k)];
          const T yp2 = gf_[layout2.linear(p.i, p.j + 2, p.k)];
          const T yp3 = gf_[layout2.linear(p.i, p.j + 3, p.k)];
          const T yp4 = gf_[layout2.linear(p.i, p.j + 4, p.k)];
          const T yp5 = gf_[layout2.linear(p.i, p.j + 5, p.k)];
          const T s2 = diss_10_o10_line(ym5, ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, yp5, invDxyz[1]);
          ddgf[3].ptr[ijk5] = fd_2_o8_line(ym4, ym3, ym2, ym1, c0, yp1, yp2, yp3, yp4, invDxyz[1]);
          const T dzym4 = dgf[2].ptr[layout5.linear(p.i, p.j - 4, p.k)];
          const T dzym3 = dgf[2].ptr[layout5.linear(p.i, p.j - 3, p.k)];
          const T dzym2 = dgf[2].ptr[layout5.linear(p.i, p.j - 2, p.k)];
          const T dzym1 = dgf[2].ptr[layout5.linear(p.i, p.j - 1, p.k)];
          const T dzyp1 = dgf[2].ptr[layout5.linear(p.i, p.j + 1, p.k)];
          const T dzyp2 = dgf[2].ptr[layout5.linear(p.i, p.j + 2, p.k)];
          const T dzyp3 = dgf[2].ptr[layout5.linear(p.i, p.j + 3, p.k)];
          const T dzyp4 = dgf[2].ptr[layout5.linear(p.i, p.j + 4, p.k)];
          ddgf[4].ptr[ijk5] = fd_1_o8_line(dzym4, dzym3, dzym2, dzym1, dzyp1, dzyp2, dzyp3, dzyp4, invDxyz[1]);
          const T zm5 = gf_[layout2.linear(p.i, p.j, p.k - 5)];
          const T zm4 = gf_[layout2.linear(p.i, p.j, p.k - 4)];
          const T zm3 = gf_[layout2.linear(p.i, p.j, p.k - 3)];
          const T zm2 = gf_[layout2.linear(p.i, p.j, p.k - 2)];
          const T zm1 = gf_[layout2.linear(p.i, p.j, p.k - 1)];
          const T zp1 = gf_[layout2.linear(p.i, p.j, p.k + 1)];
          const T zp2 = gf_[layout2.linear(p.i, p.j, p.k + 2)];
          const T zp3 = gf_[layout2.linear(p.i, p.j, p.k + 3)];
          const T zp4 = gf_[layout2.linear(p.i, p.j, p.k + 4)];
          const T zp5 = gf_[layout2.linear(p.i, p.j, p.k + 5)];
          const T s3 = diss_10_o10_line(zm5, zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, zp5, invDxyz[2]);
          ddgf[5].ptr[ijk5] = fd_2_o8_line(zm4, zm3, zm2, zm1, c0, zp1, zp2, zp3, zp4, invDxyz[2]);
          gf_diss_[ijk] = diss_coeff * calc_diss_lines<8>(s1, s2, s3);
        });
      break;
    }
    default:
      CCTK_VERROR("calc_derivs2nd_diss: unsupported diss_deriv_order %d",
                  diss_deriv_order);
    }
    break;
  }
  default:
    CCTK_VERROR("calc_derivs2nd_diss: unsupported deriv_order %d",
                deriv_order);
  }
}

template <int CI, int CJ, int CK, typename T>
CCTK_ATTRIBUTE_NOINLINE void
calc_derivs2nd_diss(const GridDescBaseDevice &grid,
                    const GF3D5layout &layout5,
                    const array<array<GF3D5<T>, 3>, 3> &dgf,
                    const array<array<GF3D5<T>, 6>, 3> &ddgf,
                    const GF3D2layout &layout2,
                    const array<const T *, 3> &gf_,
                    const array<T *, 3> &gf_diss_,
                    const T diss_coeff,
                    const array<T, 3> &invDxyz,
                    const int deriv_order,
                    const int diss_deriv_order) {
  for (int a = 0; a < 3; ++a)
    calc_derivs2nd_diss<CI, CJ, CK>(grid, layout5, dgf[a], ddgf[a], layout2,
                                    gf_[a], gf_diss_[a], diss_coeff, invDxyz,
                                    deriv_order, diss_deriv_order);
}

template <int CI, int CJ, int CK, typename T>
CCTK_ATTRIBUTE_NOINLINE void
calc_derivs2nd_diss(const GridDescBaseDevice &grid,
                    const GF3D5layout &layout5,
                    const array<array<GF3D5<T>, 3>, 6> &dgf,
                    const array<array<GF3D5<T>, 6>, 6> &ddgf,
                    const GF3D2layout &layout2,
                    const array<const T *, 6> &gf_,
                    const array<T *, 6> &gf_diss_,
                    const T diss_coeff,
                    const array<T, 3> &invDxyz,
                    const int deriv_order,
                    const int diss_deriv_order) {
  for (int a = 0; a < 6; ++a)
    calc_derivs2nd_diss<CI, CJ, CK>(grid, layout5, dgf[a], ddgf[a], layout2,
                                    gf_[a], gf_diss_[a], diss_coeff, invDxyz,
                                    deriv_order, diss_deriv_order);
}


template <int CI, int CJ, int CK, typename T>
CCTK_ATTRIBUTE_NOINLINE void
calc_copy(const GridDescBaseDevice &grid,
          const GF3D5layout &layout5,
          const GF3D5<T> &gf,
          const GF3D2layout &layout2,
          const T *gf_) {
  grid.loop_int_device<CI, CJ, CK>(
    grid.nghostzones,
    [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
      const int ijk2 = layout2.linear(p.i, p.j, p.k);
      const int ijk5 = layout5.linear(p.i, p.j, p.k);
      gf.ptr[ijk5] = gf_[ijk2];
    });
}

template <int CI, int CJ, int CK, typename T>
CCTK_ATTRIBUTE_NOINLINE void
calc_copy(const GridDescBaseDevice &grid,
          const GF3D5layout &layout5,
          const array<GF3D5<T>, 3> &gf,
          const GF3D2layout &layout2,
          const array<const T *, 3> &gf_) {
  for (int a = 0; a < 3; ++a)
    calc_copy<CI, CJ, CK>(grid, layout5, gf[a], layout2, gf_[a]);
}

template <int CI, int CJ, int CK, typename T>
CCTK_ATTRIBUTE_NOINLINE void
calc_copy(const GridDescBaseDevice &grid,
          const GF3D5layout &layout5,
          const array<GF3D5<T>, 6> &gf,
          const GF3D2layout &layout2,
          const array<const T *, 6> &gf_) {
  for (int a = 0; a < 6; ++a)
    calc_copy<CI, CJ, CK>(grid, layout5, gf[a], layout2, gf_[a]);
}


} // namespace FiniteDiffX

#endif // #ifndef FINITEDIFFX_DERIVSGF3D5_HXX

/* finitediffx_derivsGF3D5.hxx */
