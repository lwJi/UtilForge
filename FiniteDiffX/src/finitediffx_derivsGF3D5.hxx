/* finitediffx_derivsGF3D5.hxx */
/* Produced with Generato */

#ifndef FINITEDIFFX_DERIVSGF3D5_HXX
#define FINITEDIFFX_DERIVSGF3D5_HXX

#include <loop_device.hxx>

#include <array>
#include <cmath>

#include "finitediffx_derivsinline.hxx"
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

// The form that stores nothing. One kernel takes the three first derivatives
// of each of the N fields at a point and calls
//
//   sink(p, d),  d[n][0], d[n][1], d[n][2] = d_x, d_y, d_z of field n,
//
// with p the PointDesc of the point. sink is called inside the device
// lambda, so on a device it is a device lambda itself, and it is written
// in a named function: nvcc does not allow an extended lambda inside a
// generic lambda.
template <int CI, int CJ, int CK, typename T, std::size_t N, typename F>
CCTK_ATTRIBUTE_NOINLINE void
calc_derivs1st(const GridDescBaseDevice &grid,
               const GF3D2layout &layout2,
               const array<const T *, N> &gf_,
               const array<T, 3> &invDxyz,
               const int deriv_order,
               const F &sink) {
  switch (deriv_order) {
  case 2: {
    grid.loop_int_device<CI, CJ, CK>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        array<array<T, 3>, N> d;
        for (std::size_t n = 0; n < N; ++n) {
          d[n][0] = fd_1_o2<1>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          d[n][1] = fd_1_o2<2>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          d[n][2] = fd_1_o2<3>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
        }
        sink(p, d);
      });
    break;
  }
  case 4: {
    grid.loop_int_device<CI, CJ, CK>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        array<array<T, 3>, N> d;
        for (std::size_t n = 0; n < N; ++n) {
          d[n][0] = fd_1_o4<1>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          d[n][1] = fd_1_o4<2>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          d[n][2] = fd_1_o4<3>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
        }
        sink(p, d);
      });
    break;
  }
  case 6: {
    grid.loop_int_device<CI, CJ, CK>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        array<array<T, 3>, N> d;
        for (std::size_t n = 0; n < N; ++n) {
          d[n][0] = fd_1_o6<1>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          d[n][1] = fd_1_o6<2>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          d[n][2] = fd_1_o6<3>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
        }
        sink(p, d);
      });
    break;
  }
  case 8: {
    grid.loop_int_device<CI, CJ, CK>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        array<array<T, 3>, N> d;
        for (std::size_t n = 0; n < N; ++n) {
          d[n][0] = fd_1_o8<1>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          d[n][1] = fd_1_o8<2>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          d[n][2] = fd_1_o8<3>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
        }
        sink(p, d);
      });
    break;
  }
  default:
    CCTK_VERROR("calc_derivs1st: unsupported deriv_order %d", deriv_order);
  }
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

// The form that stores the first derivatives only. For each of the N fields
// a first kernel stores d_y and d_z on the grown box, as above. Then one
// second kernel stores d_x of each field on the tile interior and calls
//
//   sink(p, dd),  dd[n][0], ..., dd[n][5] = d_xx, d_xy, d_xz, d_yy, d_yz, d_zz
//                                           of field n,
//
// the six values the form above stores to ddgf, from the same stencils.
// dgf[n] is where the three first derivatives of field n are stored, and
// sink is as in calc_derivs1st.
template <int CI, int CJ, int CK, typename T, std::size_t N, typename F>
CCTK_ATTRIBUTE_NOINLINE void
calc_derivs2nd(const GridDescBaseDevice &grid,
               const GF3D5layout &layout5,
               const array<array<GF3D5<T>, 3>, N> &dgf,
               const GF3D2layout &layout2,
               const array<const T *, N> &gf_,
               const array<T, 3> &invDxyz,
               const int deriv_order,
               const F &sink) {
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
    // d_y and d_z of each field, on the points where the second kernel
    // reads them
    for (std::size_t n = 0; n < N; ++n) {
      // What the kernel of one field captures
      const array<GF3D5<T>, 3> dgfn = dgf[n];
      const T *const gfn_ = gf_[n];
      grid.loop_box_device<CI, CJ, CK>(
        bnd_min, bnd_max, gmin, gmax,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const bool xin = p.i >= i0 && p.i < i1;
          const bool yin = p.j >= j0 && p.j < j1;
          // A corner: nothing reads it
          if (!xin && !yin)
            return;
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          dgfn[2].ptr[ijk5] = fd_1_o2<3>(layout2, gfn_, p.i, p.j, p.k, invDxyz);
          // d_y is read along x only
          if (yin)
            dgfn[1].ptr[ijk5] = fd_1_o2<2>(layout2, gfn_, p.i, p.j, p.k, invDxyz);
        });
    }
    // The rest: d_xy = D_x(d_y), d_xz = D_x(d_z), d_yz = D_y(d_z)
    grid.loop_int_device<CI, CJ, CK>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        array<array<T, 6>, N> dd;
        for (std::size_t n = 0; n < N; ++n) {
          dgf[n][0].ptr[ijk5] = fd_1_o2<1>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          dd[n][0] = fd_2_o2<1, 1>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          dd[n][1] = fd_1_o2<1>(layout5, dgf[n][1].ptr, p.i, p.j, p.k, invDxyz);
          dd[n][2] = fd_1_o2<1>(layout5, dgf[n][2].ptr, p.i, p.j, p.k, invDxyz);
          dd[n][3] = fd_2_o2<2, 2>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          dd[n][4] = fd_1_o2<2>(layout5, dgf[n][2].ptr, p.i, p.j, p.k, invDxyz);
          dd[n][5] = fd_2_o2<3, 3>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
        }
        sink(p, dd);
      });
    break;
  }
  case 4: {
    // d_y and d_z of each field, on the points where the second kernel
    // reads them
    for (std::size_t n = 0; n < N; ++n) {
      // What the kernel of one field captures
      const array<GF3D5<T>, 3> dgfn = dgf[n];
      const T *const gfn_ = gf_[n];
      grid.loop_box_device<CI, CJ, CK>(
        bnd_min, bnd_max, gmin, gmax,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const bool xin = p.i >= i0 && p.i < i1;
          const bool yin = p.j >= j0 && p.j < j1;
          // A corner: nothing reads it
          if (!xin && !yin)
            return;
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          dgfn[2].ptr[ijk5] = fd_1_o4<3>(layout2, gfn_, p.i, p.j, p.k, invDxyz);
          // d_y is read along x only
          if (yin)
            dgfn[1].ptr[ijk5] = fd_1_o4<2>(layout2, gfn_, p.i, p.j, p.k, invDxyz);
        });
    }
    // The rest: d_xy = D_x(d_y), d_xz = D_x(d_z), d_yz = D_y(d_z)
    grid.loop_int_device<CI, CJ, CK>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        array<array<T, 6>, N> dd;
        for (std::size_t n = 0; n < N; ++n) {
          dgf[n][0].ptr[ijk5] = fd_1_o4<1>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          dd[n][0] = fd_2_o4<1, 1>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          dd[n][1] = fd_1_o4<1>(layout5, dgf[n][1].ptr, p.i, p.j, p.k, invDxyz);
          dd[n][2] = fd_1_o4<1>(layout5, dgf[n][2].ptr, p.i, p.j, p.k, invDxyz);
          dd[n][3] = fd_2_o4<2, 2>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          dd[n][4] = fd_1_o4<2>(layout5, dgf[n][2].ptr, p.i, p.j, p.k, invDxyz);
          dd[n][5] = fd_2_o4<3, 3>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
        }
        sink(p, dd);
      });
    break;
  }
  case 6: {
    // d_y and d_z of each field, on the points where the second kernel
    // reads them
    for (std::size_t n = 0; n < N; ++n) {
      // What the kernel of one field captures
      const array<GF3D5<T>, 3> dgfn = dgf[n];
      const T *const gfn_ = gf_[n];
      grid.loop_box_device<CI, CJ, CK>(
        bnd_min, bnd_max, gmin, gmax,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const bool xin = p.i >= i0 && p.i < i1;
          const bool yin = p.j >= j0 && p.j < j1;
          // A corner: nothing reads it
          if (!xin && !yin)
            return;
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          dgfn[2].ptr[ijk5] = fd_1_o6<3>(layout2, gfn_, p.i, p.j, p.k, invDxyz);
          // d_y is read along x only
          if (yin)
            dgfn[1].ptr[ijk5] = fd_1_o6<2>(layout2, gfn_, p.i, p.j, p.k, invDxyz);
        });
    }
    // The rest: d_xy = D_x(d_y), d_xz = D_x(d_z), d_yz = D_y(d_z)
    grid.loop_int_device<CI, CJ, CK>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        array<array<T, 6>, N> dd;
        for (std::size_t n = 0; n < N; ++n) {
          dgf[n][0].ptr[ijk5] = fd_1_o6<1>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          dd[n][0] = fd_2_o6<1, 1>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          dd[n][1] = fd_1_o6<1>(layout5, dgf[n][1].ptr, p.i, p.j, p.k, invDxyz);
          dd[n][2] = fd_1_o6<1>(layout5, dgf[n][2].ptr, p.i, p.j, p.k, invDxyz);
          dd[n][3] = fd_2_o6<2, 2>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          dd[n][4] = fd_1_o6<2>(layout5, dgf[n][2].ptr, p.i, p.j, p.k, invDxyz);
          dd[n][5] = fd_2_o6<3, 3>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
        }
        sink(p, dd);
      });
    break;
  }
  case 8: {
    // d_y and d_z of each field, on the points where the second kernel
    // reads them
    for (std::size_t n = 0; n < N; ++n) {
      // What the kernel of one field captures
      const array<GF3D5<T>, 3> dgfn = dgf[n];
      const T *const gfn_ = gf_[n];
      grid.loop_box_device<CI, CJ, CK>(
        bnd_min, bnd_max, gmin, gmax,
        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const bool xin = p.i >= i0 && p.i < i1;
          const bool yin = p.j >= j0 && p.j < j1;
          // A corner: nothing reads it
          if (!xin && !yin)
            return;
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          dgfn[2].ptr[ijk5] = fd_1_o8<3>(layout2, gfn_, p.i, p.j, p.k, invDxyz);
          // d_y is read along x only
          if (yin)
            dgfn[1].ptr[ijk5] = fd_1_o8<2>(layout2, gfn_, p.i, p.j, p.k, invDxyz);
        });
    }
    // The rest: d_xy = D_x(d_y), d_xz = D_x(d_z), d_yz = D_y(d_z)
    grid.loop_int_device<CI, CJ, CK>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const int ijk5 = layout5.linear(p.i, p.j, p.k);
        array<array<T, 6>, N> dd;
        for (std::size_t n = 0; n < N; ++n) {
          dgf[n][0].ptr[ijk5] = fd_1_o8<1>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          dd[n][0] = fd_2_o8<1, 1>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          dd[n][1] = fd_1_o8<1>(layout5, dgf[n][1].ptr, p.i, p.j, p.k, invDxyz);
          dd[n][2] = fd_1_o8<1>(layout5, dgf[n][2].ptr, p.i, p.j, p.k, invDxyz);
          dd[n][3] = fd_2_o8<2, 2>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
          dd[n][4] = fd_1_o8<2>(layout5, dgf[n][2].ptr, p.i, p.j, p.k, invDxyz);
          dd[n][5] = fd_2_o8<3, 3>(layout2, gf_[n], p.i, p.j, p.k, invDxyz);
        }
        sink(p, dd);
      });
    break;
  }
  default:
    CCTK_VERROR("calc_derivs2nd: unsupported deriv_order %d", deriv_order);
  }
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
