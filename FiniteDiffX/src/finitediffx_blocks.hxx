// Block stencils: the derivatives of order 8 and the dissipation of order 5
// of a field at a point, taken inside the kernel that reads them, so that a
// thorn stores no derivative between kernels. On an optimised CUDA build the
// threads of a block take the mixed second derivatives together, through the
// block's shared memory. This file is handwritten.
//
// A thorn names two things, each with the order as its argument:
//
//   const auto answer = Blocks::ask<8>(grid);
//   if (answer.box)
//     Blocks::loop<8>(*answer.box, layout, invh, epsdiss, statements);
//   else
//     ...; // the thorn's other path: `answer.needs` is what the box lacks
//
// `ask` says whether the interior of the grid's box can take the loop, and
// only `ask` can make the box that `loop` takes. Both are declared on every
// build, so a thorn writes no `#if`: a build that has no loop gives no box.
//
// `Blocks::deriv_order` and `Blocks::diss_deriv_order` are the two orders of
// the stencils, 8 and the 4 of `calc_diss<4>`, for a thorn that holds its own
// parameters to them.
//
// `statements` is the body of a kernel at one point, as a device lambda, and
// its four parameters are the contract between this file and that body.
// A body is written by hand or generated: Generato's backend
// `CarpetXGPUBlocks` writes one that reads these four names.
//
//   [=] ARITH_DEVICE(const Loop::PointDesc &p, const int ijk,
//                    const bool store,
//                    Blocks::stencils_t<8> &stencils) ARITH_INLINE { ... }
//
//   p         The point: its indices, its coordinates and the grid spacing.
//             On a tile the members about the outer boundary (`NI`, `I0`,
//             `BI`, `bnd_min`, `bnd_max`) are not set.
//   ijk       The index of the point in a grid function of `layout`,
//             `layout.linear(p.i, p.j, p.k)`.
//   store     Whether this call stores what it computes. On a tile two
//             threads may compute one point, and one of them stores it
//             (`tile_index`). The statements store to the grid under
//             `if (store)` and nowhere else.
//   stencils  The stencils of a field, by one of two calls:
//
//               stencils.first(pointer)    d1, d2, d3 and diss
//               stencils.second(pointer)   those, and dd11, dd12, dd13,
//                                          dd22, dd23, dd33
//
//             `pointer` is the field at the point, `gf + ijk`. `diss` is the
//             dissipation as an equation reads it, a term of the field's
//             time derivative: `epsdiss` times the Kreiss-Oliger operator of
//             order 5, which FiniteDiffX has as `calc_diss<4>`. `loop`
//             without `epsdiss` gives the operator itself.
//
// What the statements must hold to: on a tile `stencils.second` ends with a
// barrier, where the threads of a block wait for each other, so every thread
// of a block makes the same calls of `stencils.second`. The statements have
// no branch around one and do not return before the last, and `if (store)`
// guards a store and nothing else. Nothing checks this. A build without a
// device has no barrier, so no run on a host shows the rule broken.
//
// Two things hand out stencils, and `stencils_t` is the one a build has:
//
// - `point_stencils`, for a build without a device. Each point takes every
//   derivative from the grid, a mixed second derivative as a stencil of
//   stencils.
// - `tile_stencils`, for an optimised CUDA build. A block of 128 threads is a
//   tile of 16 by 8 points in one plane of z. For a mixed second derivative
//   the threads put the first derivatives in y and in z of their points in
//   the block's shared memory, some of them fill the four points around the
//   tile, and after a barrier each thread takes a line stencil there: 8 loads
//   where the grid would need 64. The arrangement, the tile and the launch
//   are those that were timed in the RHS kernel of Z4cowGPU (SpacetimeX),
//   which these stencils were written for.
//
// Both take a line stencil with the functions `d1_on_line` and `on_line`
// below, which are for order 8 and for the dissipation of order 5 only.
// `finitediffx_derivsinline.hxx` and `finitediffx_dissinline.hxx` have the
// same weights; these are a second statement of them, with no division and
// with the sums of opposite samples shared between the second derivative and
// the dissipation. The last digits of the two differ.
//
// The test `derivs-blocks-8th` of TestFiniteDiffX holds them to the analytic
// derivatives and dissipation of a trigonometric polynomial. The testsuite
// runs on a host, where the test takes `point_stencils`.

#ifndef FINITEDIFFX_BLOCKS_HXX
#define FINITEDIFFX_BLOCKS_HXX

// Arith's macros and `vect`, Loop's grid and layout, and on a device build
// the AMReX headers of a launch
#include <loop_device.hxx>

#include <cctk.h>

#include <algorithm>
#include <array>
#include <optional>

// The stencils on a tile are written with CUDA's shared memory and barrier,
// and an optimised build is the one they were timed on. The macro is this
// file's own and is not defined after it.
#if defined(AMREX_USE_GPU) && defined(__CUDACC__) && !defined(CCTK_DEBUG)
#define FINITEDIFFX_BLOCKS_IN_TILES
#endif

namespace FiniteDiffX {
namespace Blocks {

// How far a stencil reaches on each side of its point
constexpr int reach = 4;

// The first derivative, of order 8, along a line of samples `step` apart
inline ARITH_DEVICE ARITH_INLINE CCTK_REAL d1_on_line(const CCTK_REAL *const f,
                                                      const int step,
                                                      const CCTK_REAL invh) {
  return ((-1.0 / 280) * (f[4 * step] - f[-4 * step]) +
          (4.0 / 105) * (f[3 * step] - f[-3 * step]) -
          (1.0 / 5) * (f[2 * step] - f[-2 * step]) +
          (4.0 / 5) * (f[step] - f[-step])) *
         invh;
}

// What one line gives: the first derivative, the second derivative, and the
// sixth difference over the spacing, of which the dissipation is the sum over
// the three lines over 64
struct line_t {
  CCTK_REAL first, second, sixth;
};

// The second derivative and the sixth difference share the sums of opposite
// samples, each less twice the centre. `second` is zero without `SECOND`.
template <bool SECOND>
inline ARITH_DEVICE ARITH_INLINE line_t on_line(const CCTK_REAL *const f,
                                                const int step,
                                                const CCTK_REAL invh) {
  const CCTK_REAL centre = 2 * f[0];
  const CCTK_REAL pair1 = f[step] + f[-step] - centre;
  const CCTK_REAL pair2 = f[2 * step] + f[-2 * step] - centre;
  const CCTK_REAL pair3 = f[3 * step] + f[-3 * step] - centre;
  const CCTK_REAL sixth = (pair3 - 6 * pair2 + 15 * pair1) * invh;
  CCTK_REAL second = 0;
  if constexpr (SECOND) {
    const CCTK_REAL pair4 = f[4 * step] + f[-4 * step] - centre;
    second = ((-1.0 / 560) * pair4 + (8.0 / 315) * pair3 - (1.0 / 5) * pair2 +
              (8.0 / 5) * pair1) *
             (invh * invh);
  }
  return {d1_on_line(f, step, invh), second, sixth};
}

// The three lines through a point, and the dissipation
struct lines_t {
  line_t x, y, z;
  CCTK_REAL diss;
};

template <bool SECOND>
inline ARITH_DEVICE ARITH_INLINE lines_t
on_lines(const CCTK_REAL *const f, const int dj, const int dk,
         const std::array<CCTK_REAL, 3> &invh, const CCTK_REAL epsdiss) {
  const line_t y = on_line<SECOND>(f, dj, invh[1]);
  const line_t z = on_line<SECOND>(f, dk, invh[2]);
  const line_t x = on_line<SECOND>(f, 1, invh[0]);
  return {x, y, z, epsdiss * ((x.sixth + y.sixth + z.sixth) * (1.0 / 64))};
}

// What the statements read of a field whose second derivatives no equation
// reads, and of one whose second derivatives an equation reads. They are two
// types, so a statement that reads a second derivative of a field it asked
// `first` of does not compile.
struct first_t {
  CCTK_REAL d1, d2, d3, diss;
};
struct second_t {
  CCTK_REAL d1, d2, d3, dd11, dd12, dd13, dd22, dd23, dd33, diss;
};

inline ARITH_DEVICE ARITH_INLINE first_t first_of(const lines_t &lines) {
  return {lines.x.first, lines.y.first, lines.z.first, lines.diss};
}

// Every derivative from the grid
struct point_stencils {
  const int dj, dk;
  const std::array<CCTK_REAL, 3> invh;
  const CCTK_REAL epsdiss;

  ARITH_DEVICE ARITH_INLINE first_t first(const CCTK_REAL *const f) const {
    return first_of(on_lines<false>(f, dj, dk, invh, epsdiss));
  }

  // A mixed derivative is the line stencil of the first derivatives at the
  // eight points beside this one, the same two stencils in the same order as
  // on a tile: in x of the one in y, in x of the one in z, and in y of the
  // one in z.
  ARITH_DEVICE ARITH_INLINE second_t second(const CCTK_REAL *const f) const {
    const lines_t lines = on_lines<true>(f, dj, dk, invh, epsdiss);
    CCTK_REAL dy_along_x[2 * reach + 1], dz_along_x[2 * reach + 1],
        dz_along_y[2 * reach + 1];
    for (int n = -reach; n <= reach; ++n) {
      if (n == 0)
        continue;
      dy_along_x[reach + n] = d1_on_line(f + n, dj, invh[1]);
      dz_along_x[reach + n] = d1_on_line(f + n, dk, invh[2]);
      dz_along_y[reach + n] = d1_on_line(f + n * dj, dk, invh[2]);
    }
    // The line stencil of a first derivative does not read its centre
    dy_along_x[reach] = dz_along_x[reach] = dz_along_y[reach] = 0;
    return {lines.x.first,
            lines.y.first,
            lines.z.first,
            lines.x.second,
            d1_on_line(dy_along_x + reach, 1, invh[0]),
            d1_on_line(dz_along_x + reach, 1, invh[0]),
            lines.y.second,
            d1_on_line(dz_along_y + reach, 1, invh[1]),
            lines.z.second,
            lines.diss};
  }
};

#ifdef FINITEDIFFX_BLOCKS_IN_TILES

// A tile: the points of one block of threads, in one plane of z. Thread
// `lane` of a block has the point `lane % tile_x`, `lane / tile_x` of its
// tile.
constexpr int tile_x = 16, tile_y = 8;
constexpr int tile_threads = tile_x * tile_y;

// A row of a plane in shared memory: a row of the tile and the points that a
// stencil in x reaches beside it
constexpr int plane_x = tile_x + 2 * reach;

// The threads of the first `halo_threads` lanes fill the points beside the
// tile in x, eight a row, and every thread fills one point above or below
// its own in y: the lower half of the tile the rows below it, the upper half
// the rows above.
constexpr int halo_threads = 2 * reach * tile_y;
static_assert(halo_threads <= tile_threads);
static_assert(tile_y == 2 * reach);

// The first derivatives of one field that the mixed derivatives are taken
// from: the one in y on the rows of the tile, and the one in z on those rows
// and on the rows that a stencil in y reaches above and below the tile
struct tile_planes {
  CCTK_REAL dy[tile_y * plane_x];
  CCTK_REAL dz[(tile_y + 2 * reach) * plane_x];
};

// The derivatives of a thread's own point from the grid, and the mixed ones
// from the block's shared memory.
//
// A block has two sets of planes and a field takes the one the field before
// it did not. A thread that is past the barrier of a field reads that field's
// planes while a faster thread may already write those of the next field, so
// the next field writes the other set; and no thread writes a set again
// before every thread has passed the barrier of the field in between, when
// all of them have read it. So one barrier a field is enough.
struct tile_stencils {
  tile_planes *const planes;
  const int lane, dj, dk;
  const std::array<CCTK_REAL, 3> invh;
  const CCTK_REAL epsdiss;
  // The set of planes that the next call of `second` takes
  int set = 0;

  ARITH_DEVICE ARITH_INLINE first_t first(const CCTK_REAL *const f) const {
    return first_of(on_lines<false>(f, dj, dk, invh, epsdiss));
  }

  ARITH_DEVICE ARITH_INLINE second_t second(const CCTK_REAL *const f) {
    const lines_t lines = on_lines<true>(f, dj, dk, invh, epsdiss);
    tile_planes &plane = planes[set];
    set ^= 1;

    // This thread's point: column `x` and row `y` of the tile, and `q` in a
    // plane of `dy`. A plane of `dz` has `reach` rows more below it.
    const int x = lane % tile_x, y = lane / tile_x;
    const int q = y * plane_x + x + reach;
    CCTK_REAL *const dz = plane.dz + reach * plane_x;
    plane.dy[q] = lines.y.first;
    dz[q] = lines.z.first;
    if (lane < halo_threads) {
      // Row `j` of the tile, and in it the column `i` of the plane: the four
      // before the tile or the four after it
      const int n = lane % (2 * reach);
      const int i = n < reach ? n : n + tile_x;
      const int j = lane / (2 * reach);
      const CCTK_REAL *const beside = f + (i - reach - x) + (j - y) * dj;
      plane.dy[j * plane_x + i] = d1_on_line(beside, dj, invh[1]);
      dz[j * plane_x + i] = d1_on_line(beside, dk, invh[2]);
    }
    {
      const int rows = y < reach ? -reach : tile_y - reach;
      dz[q + rows * plane_x] = d1_on_line(f + rows * dj, dk, invh[2]);
    }
    __syncthreads();
    return {lines.x.first,
            lines.y.first,
            lines.z.first,
            lines.x.second,
            d1_on_line(plane.dy + q, 1, invh[0]),
            d1_on_line(dz + q, 1, invh[0]),
            lines.y.second,
            d1_on_line(dz + q, plane_x, invh[1]),
            lines.z.second,
            lines.diss};
  }
};

// The first tile of a row or of a column of tiles starts at the box, and the
// last one is moved back so that it ends at the box: every thread of a block
// then has a point of the box and its stencils stay in the ghost zones. This
// is the index of the thread at `offset` in a tile that would start at
// `start`, in a box that ends before `limit`.
inline ARITH_DEVICE ARITH_INLINE int
tile_index(const int start, const int limit, const int size, const int offset) {
  return (start + size <= limit ? start : limit - size) + offset;
}

// Whether a launch of NT threads a block gives the threads of a block NT
// consecutive points of the launch, in order, which is what lets a block be a
// tile. AMReX does so today (`AMReX_GpuLaunchFunctsG.H`) and does not promise
// to, so one launch at startup records what each thread sees.
template <int NT> bool blocks_in_order() {
  const amrex::Box box(amrex::IntVect(0, 0, 0),
                       amrex::IntVect(2 * NT - 1, 1, 1));
  amrex::FArrayBox seen(box, 1, amrex::The_Managed_Arena());
  CCTK_REAL *const in_order = seen.dataPtr();
  amrex::ParallelFor<NT>(box, [=] AMREX_GPU_DEVICE(const int i, const int j,
                                                   const int k) noexcept {
    const int q = i + 2 * NT * (j + 2 * k);
    in_order[q] = int(blockDim.x) == NT && blockDim.y == 1 && blockDim.z == 1 &&
                  int(threadIdx.x) == q % NT && int(blockIdx.x) == q / NT;
  });
  amrex::Gpu::streamSynchronize();
  for (int q = 0; q < int(box.numPts()); ++q)
    if (in_order[q] != 1)
      return false;
  return true;
}

// The launch takes the planes of z in stripes of this many: the tiles of the
// first stripe of planes come first, row of tiles by row of tiles, and within
// a row of tiles plane by plane. It is the depth the kernel was timed with.
// The depth changes the order of the blocks and nothing a point computes.
constexpr int stripe_depth = 16;

// The shortest side in x and in y of a box that takes the tile kernel. The
// kernel was timed on boxes of this size and more.
constexpr int min_side = 16;

#endif // #ifdef FINITEDIFFX_BLOCKS_IN_TILES

// The two orders of the stencils above, for a thorn to hold its parameters
// to: the derivatives are of order `deriv_order`, and the dissipation is
// `calc_diss<diss_deriv_order>` of `finitediffx_dissinline.hxx`, the
// Kreiss-Oliger operator of order `diss_deriv_order + 1`, whose analytic term
// is of order `diss_deriv_order + 2`. They name what `d1_on_line` and
// `on_line` are written for and change nothing in them.
constexpr int deriv_order = 8;
constexpr int diss_deriv_order = 4;

// The one place that says which order exists, and which stencils a build
// hands the statements at that order. `stencils_t`, `box_t`, `ask` and `loop`
// go through it, so another order does not compile.
template <int ORD> struct order {
  static_assert(deriv_order == 8 && diss_deriv_order == 4,
                "the text below names both orders");
  static_assert(ORD == deriv_order,
                "FiniteDiffX's block stencils are for order 8, "
                "with the dissipation that calc_diss<4> takes");
#ifdef FINITEDIFFX_BLOCKS_IN_TILES
  using stencils_t = tile_stencils;
#else
  using stencils_t = point_stencils;
#endif
};

// The type of `stencils` in the statements
template <int ORD> using stencils_t = typename order<ORD>::stencils_t;

// The loop a box takes: over the tiles of a device, or over the points of a
// host
enum class path_t { tiles, points };

template <int ORD> class box_t;
template <int ORD> struct answer_t;
template <int ORD> answer_t<ORD> ask(const Loop::GridDescBaseDevice &grid);
template <int ORD, typename F>
void loop(const box_t<ORD> &box, const Loop::GF3D2layout &layout,
          const std::array<CCTK_REAL, 3> &invh, CCTK_REAL epsdiss,
          const F &statements);

// A box that can take the loop: a grid and the interior `imin` to `imax` of
// its box. The loop is correct only on a box that was checked, so the
// constructor is private and `ask` is the one function that makes a box.
template <int ORD> class box_t : order<ORD> {
  const Loop::GridDescBaseDevice grid;
  const Arith::vect<int, 3> imin, imax;

  box_t(const Loop::GridDescBaseDevice &grid, const Arith::vect<int, 3> &imin,
        const Arith::vect<int, 3> &imax, const path_t path)
      : grid(grid), imin(imin), imax(imax), path(path) {}

  friend answer_t<ORD> ask<ORD>(const Loop::GridDescBaseDevice &grid);
  template <int ORD1, typename F>
  friend void loop(const box_t<ORD1> &box, const Loop::GF3D2layout &layout,
                   const std::array<CCTK_REAL, 3> &invh, CCTK_REAL epsdiss,
                   const F &statements);

public:
  // For a thorn to report
  const path_t path;
};

// What `ask` answers: the box, or `needs`, what the box lacks, in words that
// can follow "it needs" or "it does not have". `ask` sets one of the two.
template <int ORD> struct answer_t {
  std::optional<box_t<ORD>> box;
  const char *needs;
};

// Whether the interior of this grid's box can take the loop. It prints
// nothing: what a run says is the thorn's.
//
//   fewer than 4 ghost zones                    needs them
//   a device build that is not optimised CUDA   needs another build
//   optimised CUDA                              `tiles`, or needs the threads
//                                               of a block in order, or a
//                                               box of 16 points or more in x
//                                               and in y
//   no device                                   `points`
//
// On optimised CUDA the first call launches a kernel, once in a process.
template <int ORD> answer_t<ORD> ask(const Loop::GridDescBaseDevice &grid) {
  static_assert(reach == 4, "the text below says how far a stencil reaches");
  for (int d = 0; d < 3; ++d)
    if (grid.nghostzones[d] < reach)
      return {std::nullopt, "4 ghost zones"};
#if defined(FINITEDIFFX_BLOCKS_IN_TILES)
  static const bool in_order = blocks_in_order<tile_threads>();
  if (!in_order)
    return {std::nullopt, "a device that gives the threads of a block "
                          "consecutive points of a launch"};
  Arith::vect<int, 3> imin, imax;
  grid.box_int<0, 0, 0>(grid.nghostzones, imin, imax);
  if (imax[0] - imin[0] < min_side || imax[1] - imin[1] < min_side ||
      imax[2] - imin[2] < 1)
    return {std::nullopt, "a box of 16 points or more in x and in y"};
  return {box_t<ORD>(grid, imin, imax, path_t::tiles), nullptr};
#elif defined(AMREX_USE_GPU)
  return {std::nullopt, "an optimised CUDA build or a build without a device"};
#else
  Arith::vect<int, 3> imin, imax;
  grid.box_int<0, 0, 0>(grid.nghostzones, imin, imax);
  return {box_t<ORD>(grid, imin, imax, path_t::points), nullptr};
#endif
}

// The statements at every point of the box, where `diss` is `epsdiss` times
// the operator. `layout` is that of the grid functions the statements index,
// which have their points at the vertices, and `invh` is one over the grid
// spacing.
//
// It is a function template that wraps the thorn's device lambda in a device
// lambda of its own, as `loop_box_device` of Loop does, and the thorn's is
// inlined into it.
template <int ORD, typename F>
void loop(const box_t<ORD> &box, const Loop::GF3D2layout &layout,
          const std::array<CCTK_REAL, 3> &invh, const CCTK_REAL epsdiss,
          const F &statements) {
#if defined(FINITEDIFFX_BLOCKS_IN_TILES)

  // The tiles of the box, one launch
  const Loop::GridDescBaseDevice grid = box.grid;
  const Arith::vect<int, 3> imin = box.imin, imax = box.imax;
  const int tiles_x = (imax[0] - imin[0] + tile_x - 1) / tile_x;
  const int tiles_y = (imax[1] - imin[1] + tile_y - 1) / tile_y;
  const int planes = imax[2] - imin[2];
  const int stripe = std::min(stripe_depth, planes);
  const int stripes = (planes + stripe - 1) / stripe;

  // The launch is a box of its own, with a block for each tile of each plane.
  // Along its first side are the threads of a block and the tiles of a row of
  // tiles, along its second the planes of a stripe and the rows of tiles, and
  // along its third the stripes.
  const Arith::vect<int, 3> launch_min{0, 0, 0},
      launch_max{tile_threads * tiles_x, stripe * tiles_y, stripes};
  grid.loop_box_device<0, 0, 0, 1, 1, tile_threads>(
      launch_min, launch_max, launch_min, launch_max,
      [=] ARITH_DEVICE(const Loop::PointDesc &launched) ARITH_INLINE {
        __shared__ tile_planes planes_of_block[2];

        // The last stripe may have planes past the box. A block is in one
        // plane, so all of its threads leave here together.
        const int k = imin[2] + launched.k * stripe + launched.j % stripe;
        if (k >= imax[2])
          return;

        const int lane = launched.i % tile_threads;
        const int tile_imin = imin[0] + (launched.i / tile_threads) * tile_x;
        const int tile_jmin = imin[1] + (launched.j / stripe) * tile_y;
        const int i = tile_index(tile_imin, imax[0], tile_x, lane % tile_x);
        const int j = tile_index(tile_jmin, imax[1], tile_y, lane / tile_x);
        const Loop::PointDesc p =
            grid.point_desc({false, false, false}, {i, j, k}, 0, {0, 0, 0},
                            {0, 0, 0}, {0, 0, 0}, imin, imax, imin, imax);
        const int ijk = layout.linear(i, j, k);

        // A tile that was moved back computes points of the tile before it,
        // which that tile stores. Its threads still take every stencil, since
        // the threads of the block wait for each other at each barrier.
        const bool store = i >= tile_imin && j >= tile_jmin;

        tile_stencils stencils{planes_of_block, lane, layout.dj,
                               layout.dk,       invh, epsdiss};

        statements(p, ijk, store, stencils);

        // The kernel that was timed ends with a barrier, so this one does.
        // No thread reads shared memory after it.
        __syncthreads();
      });

#elif !defined(AMREX_USE_GPU)

  // Every interior point, with every derivative taken from the grid. The grid
  // is the box's own and not a copy of it: with a copy the compiler takes what
  // the statements compute from the coordinates of a row and of a plane out
  // of the loop over the row, which changes the products it contracts with a
  // sum, and the last digits of Z4cowGPU's test `qc0-SC-o8-blocks` moved.
  const Loop::GridDescBaseDevice &grid = box.grid;
  grid.loop_int_device<0, 0, 0>(
      grid.nghostzones,
      [=] ARITH_DEVICE(const Loop::PointDesc &p) ARITH_INLINE {
        const int ijk = layout.linear(p.i, p.j, p.k);
        constexpr bool store = true;
        point_stencils stencils{layout.dj, layout.dk, invh, epsdiss};

        statements(p, ijk, store, stencils);
      });

#else

  // A device build that is not optimised CUDA has no loop. `ask` gives no box
  // there, so nothing calls this, and the statements are parsed and make no
  // kernel.

#endif
}

// The same where `diss` is the operator itself, for a kernel whose equations
// have no dissipation term or take it at another coefficient
template <int ORD, typename F>
void loop(const box_t<ORD> &box, const Loop::GF3D2layout &layout,
          const std::array<CCTK_REAL, 3> &invh, const F &statements) {
  loop<ORD>(box, layout, invh, CCTK_REAL(1), statements);
}

} // namespace Blocks
} // namespace FiniteDiffX

#undef FINITEDIFFX_BLOCKS_IN_TILES

#endif // #ifndef FINITEDIFFX_BLOCKS_HXX
