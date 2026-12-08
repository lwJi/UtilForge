#ifndef FINITEDIFFX_STOREDFIELDS_HXX
#define FINITEDIFFX_STOREDFIELDS_HXX

#include <loop_device.hxx>

#include <array>
#include <cstddef>
#include <tuple>
#include <type_traits>
#include <utility>

#include "finitediffx_derivsinline.hxx"
#include "finitediffx_gf3d5factory.hxx"

// The derivatives of a kernel, taken where the kernel uses them, in two ways
// that differ in the mixed second derivatives only.
//
// Of the nine first and second derivatives of a field, a thread can take six
// where it uses them: each is a stencil along one line through its point.
// The three mixed ones are taken either from the grid function, with the
// product of two such stencils, or from stored arrays, as first derivatives
// of a first derivative,
//
//   d_xy = D_x(d_y f),  d_xz = D_x(d_z f),  d_yz = D_y(d_z f),
//
// with D the first-derivative stencil of the order. These read d_y and d_z
// at the neighbours of the point, so those two are what is stored, for each
// field a kernel takes a mixed derivative of.
//
//   StoredFields    allocates the two arrays of each field of a list, fills
//                   them with one kernel, and hands the fields out
//   StoredField     a grid function with its two arrays
//   StoredStencils  what a derivative needs besides the field when the mixed
//                   derivatives are taken from stored arrays
//   LiveStencils    what it needs when nothing is stored
//   Deriv1, Deriv2  a derivative of a field, taken where it is used; how it
//                   is taken is chosen by the stencils and by the type of the
//                   field
//
// A caller states its list once, where it makes the storage. With a grid
// function gf_u and an array gf_v of three, both vertex centred:
//
//   const GF3D5layout layout5 = get_GF3D5layout<0, 0, 0>(cctkGH);
//   const StoredFields stored(layout5, gf_u, gf_v);        // 4 fields
//   stored.template store<ORD>(grid, layout2, invDxyz);    // 8 arrays
//   const auto &[u, v] = stored.fields();
//   const StoredStencils<CCTK_REAL> stencils{layout2, layout5, invDxyz};
//   const Deriv2<ORD, 1, 2, decltype(stencils)> dxy{stencils};
//   const auto v1 = v[0];             // a kernel captures a copy of a field
//   ... and in the kernel: v1[ijk] and dxy(v1, p.i, p.j, p.k)

namespace FiniteDiffX {

template <typename T, typename... Groups> class StoredFields;

// A grid function with its stored d_y and d_z. Only a StoredFields makes
// one, with its own two arrays, so a field cannot be paired with the arrays
// of another. It is a view: it must not outlive the StoredFields it came
// from.
template <typename T> struct StoredField {
  const T *gf, *dy, *dz;

  // The grid function at a point: a kernel reads a stored field as it reads
  // a pointer
  CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE T
  operator[](int ijk) const {
    return gf[ijk];
  }

private:
  template <typename, typename...> friend class StoredFields;
  StoredField(const T *gf, const T *dy, const T *dz) : gf(gf), dy(dy), dz(dz) {}
};

namespace detail {

// A group of fields is one grid function or an array of them. Anything else
// has no StoredGroup, and a StoredFields of it does not compile.
template <typename Group> struct StoredGroup;

template <typename T> struct StoredGroup<const T *> {
  typedef T value_type;
  typedef StoredField<T> stored_type;
  static constexpr int size = 1;
};

template <typename T, std::size_t K>
struct StoredGroup<std::array<const T *, K>> {
  typedef T value_type;
  typedef std::array<StoredField<T>, K> stored_type;
  static constexpr int size = int(K);
};

} // namespace detail

// The stored arrays of a list of vertex-centred fields: 2N arrays for the N
// fields of the groups, in one block from the asynchronous arena, released
// when this goes out of scope. N is computed from the groups, and the same
// list is what is allocated, what store() fills and what fields() hands out.
template <typename T, typename... Groups> class StoredFields {
  static_assert(sizeof...(Groups) > 0, "there is no field to store");
  static_assert(
      (std::is_same_v<T, typename detail::StoredGroup<Groups>::value_type> &&
       ...),
      "every group holds grid functions of the type T");

public:
  // The number of fields
  static constexpr int N = (detail::StoredGroup<Groups>::size + ...);

  // layout5 must contain the points store() fills, as the layout from
  // get_GF3D5layout does
  StoredFields(const Loop::GF3D5layout &layout5, const Groups &...groups)
      : tmps_(layout5, 2 * N) {
    int n = 0;
    (append(n, groups), ...);
  }

  // The fields point into the arrays of this object
  StoredFields(const StoredFields &) = delete;
  StoredFields &operator=(const StoredFields &) = delete;

  // Each group in the shape it was given in, as stored fields
  std::tuple<typename detail::StoredGroup<Groups>::stored_type...>
  fields() const {
    return fields_of(std::index_sequence_for<Groups...>{});
  }

  // Fill the arrays: d_y and d_z of every field, on the points where a
  // mixed derivative at a point of the tile interior reads them. With
  // g = ORD / 2 and the tile interior [i0, i1) x [j0, j1), on every z of
  // the interior:
  //
  //             x: [i0-g, i0)   [i0, i1)   [i1, i1+g)
  //   y: [j1, j1+g)   -          d_z        -
  //      [j0, j1)     d_y, d_z   d_y, d_z   d_y, d_z
  //      [j0-g, j0)   -          d_z        -
  //
  // This is one kernel for all N fields.
  //
  // In a function template the call is stored.template store<ORD>(...):
  // GCC takes a variable whose class template arguments are deduced there
  // as type-dependent.
  template <int ORD>
  CCTK_ATTRIBUTE_NOINLINE void store(const Loop::GridDescBaseDevice &grid,
                                     const Loop::GF3D2layout &layout2,
                                     const std::array<T, 3> &invDx) const {
    static_assert(ORD == 2 || ORD == 4 || ORD == 6 || ORD == 8,
                  "unsupported finite-difference order");

    // Half the width of the stencils
    constexpr int g = ORD / 2;

    // The kernel runs up to g points outside the tile interior in x and y,
    // and reads the grid functions g points away in y and z
    if (any(grid.nghostzones < g))
      CCTK_VERROR("StoredFields::store: order %d needs at least %d ghost "
                  "zones in each direction, and there are (%d, %d, %d)",
                  ORD, g, grid.nghostzones[0], grid.nghostzones[1],
                  grid.nghostzones[2]);

    // The tile interior: what the kernel tests its position against
    Arith::vect<int, Loop::dim> bnd_min, bnd_max;
    grid.boundary_box<0, 0, 0>(grid.nghostzones, bnd_min, bnd_max);
    Arith::vect<int, Loop::dim> imin, imax;
    grid.box_int<0, 0, 0>(grid.nghostzones, imin, imax);
    if (any(imax <= imin))
      return;
    // Plain copies for the kernel to capture, as the device loop makes of
    // its own bounds (loop_device.hxx)
    const int i0 = imin[0], i1 = imax[0];
    const int j0 = imin[1], j1 = imax[1];

    // The box of the kernel
    Arith::vect<int, Loop::dim> gmin, gmax;
    box_int_grown_xy<0, 0, 0>(grid, g, g, gmin, gmax);

    // The kernel writes outside the tile interior, and linear() checks its
    // indices under CCTK_DEBUG only. With enough ghost zones the layout
    // from get_GF3D5layout contains the box, so this is a layout built by
    // other means
    const Loop::GF3D5layout layout5 = tmps_.layout;
    if (any(layout5.imin > gmin) || any(layout5.imax < gmax))
      CCTK_VERROR("StoredFields::store: the layout of the stored arrays "
                  "does not contain the tile interior grown by %d points in "
                  "x and y. Build it with get_GF3D5layout",
                  g);

    // Copies, so that the kernel does not capture this object
    const std::array<const T *, N> gf = gf_;
    const std::array<T *, N> dy = dy_;
    const std::array<T *, N> dz = dz_;

    grid.loop_box_device<0, 0, 0>(
        bnd_min, bnd_max, gmin, gmax,
        [=] CCTK_DEVICE(const Loop::PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          const bool xin = p.i >= i0 && p.i < i1;
          const bool yin = p.j >= j0 && p.j < j1;
          // A corner: nothing reads it
          if (!xin && !yin)
            return;
          const int ijk5 = layout5.linear(p.i, p.j, p.k);
          for (int n = 0; n < N; ++n) {
            dz[n][ijk5] = fd_1st<ORD, 3>(layout2, gf[n], p.i, p.j, p.k, invDx);
            // d_y is read along x only
            if (yin)
              dy[n][ijk5] =
                  fd_1st<ORD, 2>(layout2, gf[n], p.i, p.j, p.k, invDx);
          }
        });
  }

private:
  Loop::GF3D5vector<T> tmps_;
  // Field n has the grid function gf_[n] and the arrays dy_[n] and dz_[n]
  std::array<const T *, N> gf_;
  std::array<T *, N> dy_, dz_;

  // The fields of the list, in its order
  void append(int &n, const T *gf) {
    gf_[n] = gf;
    dy_[n] = tmps_(2 * n).ptr;
    dz_[n] = tmps_(2 * n + 1).ptr;
    ++n;
  }
  template <std::size_t K>
  void append(int &n, const std::array<const T *, K> &gfs) {
    for (const T *gf : gfs)
      append(n, gf);
  }

  // The index of the first field of a group
  static constexpr int first(std::size_t group) {
    constexpr int sizes[] = {detail::StoredGroup<Groups>::size...};
    int n = 0;
    for (std::size_t h = 0; h < group; ++h)
      n += sizes[h];
    return n;
  }

  StoredField<T> field(int n) const {
    return StoredField<T>(gf_[n], dy_[n], dz_[n]);
  }

  template <std::size_t... Ks>
  std::array<StoredField<T>, sizeof...(Ks)>
  fields_from(int n, std::index_sequence<Ks...>) const {
    return {{field(n + int(Ks))...}};
  }

  // A group whose first field is field n
  template <typename Group>
  typename detail::StoredGroup<Group>::stored_type group_from(int n) const {
    if constexpr (std::is_pointer_v<Group>)
      return field(n);
    else
      return fields_from(
          n, std::make_index_sequence<detail::StoredGroup<Group>::size>{});
  }

  template <std::size_t... Gs>
  std::tuple<typename detail::StoredGroup<Groups>::stored_type...>
  fields_of(std::index_sequence<Gs...>) const {
    return std::make_tuple(group_from<Groups>(first(Gs))...);
  }
};

// T is the type the first group holds
template <typename Group, typename... Groups>
StoredFields(const Loop::GF3D5layout &, const Group &, const Groups &...)
    -> StoredFields<typename detail::StoredGroup<Group>::value_type, Group,
                    Groups...>;

// What a derivative needs besides the field when the mixed derivatives are
// taken from stored arrays: the layout of the grid functions, the layout of
// the stored arrays, and the inverse grid spacings
template <typename T> struct StoredStencils {
  typedef T value_type;
  Loop::GF3D2layout layout2;
  Loop::GF3D5layout layout5;
  std::array<T, 3> invDx;
};

// What a derivative needs besides the field when nothing is stored: the
// layout of the grid functions and the inverse grid spacings
template <typename T> struct LiveStencils {
  typedef T value_type;
  Loop::GF3D2layout layout2;
  std::array<T, 3> invDx;
};

namespace detail {

// Whether S, const or not, is the type Stencils
template <typename S, typename Stencils>
inline constexpr bool is_stencils =
    std::is_same_v<std::remove_cv_t<S>, Stencils>;

} // namespace detail

// A derivative of a field at the point (i, j, k), of the order ORD, with the
// stencils S. The directions DI and DJ count from 1. What a derivative reads
// is chosen by the stencils and by the type of the field.
//
//   With StoredStencils   StoredField                    const T *
//   Deriv1                a line on the grid function    the same
//   Deriv2, DI == DJ      a line on the grid function    does not compile
//   Deriv2, DI < DJ       a line on d_y or d_z           does not compile
//
//   With LiveStencils     StoredField                    const T *
//   Deriv1                a line on the grid function    the same
//   Deriv2, DI == DJ      does not compile               a line on the grid
//                                                        function
//   Deriv2, DI < DJ       does not compile               the product of two
//                                                        lines on the grid
//                                                        function
//
// So a kernel on stored arrays that takes a second derivative of a field
// that is not in the list of its StoredFields fails to build.

template <int ORD, int DI, typename S> struct Deriv1 {
  typedef typename S::value_type T;
  S s;

  CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE T operator()(const T *gf,
                                                                  int i, int j,
                                                                  int k) const {
    return fd_1st<ORD, DI>(s.layout2, gf, i, j, k, s.invDx);
  }

  CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE T
  operator()(const StoredField<T> &f, int i, int j, int k) const {
    return (*this)(f.gf, i, j, k);
  }
};

template <int ORD, int DI, int DJ, typename S> struct Deriv2 {
  static_assert(1 <= DI && DI <= DJ && DJ <= 3,
                "the directions of a second derivative are 1 <= DI <= DJ <= 3");
  typedef typename S::value_type T;
  S s;

  // Only with StoredStencils
  template <
      typename S1 = S,
      std::enable_if_t<detail::is_stencils<S1, StoredStencils<T>>, int> = 0>
  CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE T
  operator()(const StoredField<T> &f, int i, int j, int k) const {
    if constexpr (DI == DJ)
      return fd_2nd<ORD, DI, DI>(s.layout2, f.gf, i, j, k, s.invDx);
    else if constexpr (DJ == 2)
      // d_xy = D_x(d_y)
      return fd_1st<ORD, DI>(s.layout5, f.dy, i, j, k, s.invDx);
    else
      // d_xz = D_x(d_z), d_yz = D_y(d_z)
      return fd_1st<ORD, DI>(s.layout5, f.dz, i, j, k, s.invDx);
  }

  // Only with LiveStencils
  template <typename S1 = S,
            std::enable_if_t<detail::is_stencils<S1, LiveStencils<T>>, int> = 0>
  CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE T operator()(const T *gf,
                                                                  int i, int j,
                                                                  int k) const {
    return fd_2nd<ORD, DI, DJ>(s.layout2, gf, i, j, k, s.invDx);
  }
};

} // namespace FiniteDiffX

#endif // #ifndef FINITEDIFFX_STOREDFIELDS_HXX
