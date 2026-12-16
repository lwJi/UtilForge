(* ::Package:: *)

(* finitediffx_derivsGF3D5.wl *)

(* (c) Liwei Ji, 02/2025 *)

(******************)
(* Configurations *)
(******************)

Needs["xAct`xCoba`", FileNameJoin[{Environment["GENERATO"], "src/Generato.wl"}]]

SetVerbose[False];

SetPrintDate[False];

<<wl/stencil_points.wl


(******************************************************************************)
(*                     The kernel of calc_derivs1st_diss                      *)
(******************************************************************************)
(**
 * Lines of the kernel which stores the three first derivatives of order aOrd
 * and the dissipation term calc_diss<bOrd> of one field.
 *
 * The derivative stencil and the dissipation stencil share points along
 * each line and the centre is on all three lines. The kernel loads each
 * point once, by name, and hands the values to the line forms of the
 * stencils (finitediffx_derivsinline.hxx) and to calc_diss_lines
 * (finitediffx_dissinline.hxx). It stores a derivative when its direction is
 * done, so that it does not hold the points of all three lines at once.
 *)

Derivs1stDissKernel[aOrd_?IntegerQ, bOrd_?IntegerQ] :=
  Module[{dOrd, fdPoints, dissPoints, points, strDir, strIdx, name, index,
          indent},
    (* calc_diss<bOrd> sums the line stencils diss_dOrd_odOrd *)
    dOrd = bOrd + 2;
    fdPoints = StencilPoints[aOrd, 1];
    dissPoints = StencilPoints[dOrd, dOrd];
    (* The points of a line off the centre, which either stencil reads *)
    points = DeleteCases[Union[fdPoints, dissPoints], 0];
    strDir = {"x", "y", "z"};
    strIdx = {"p.i", "p.j", "p.k"};
    indent = "          ";
    (* The value at a point: c0 at the centre, xm2, yp1, ... off it *)
    name[d_, n_] :=
      If[n == 0, "c0", strDir[[d]] <> ToString[GetGFIndexName[n]]];
    index[d_, n_] :=
      "layout2.linear(" <> StringRiffle[
        Table[
          strIdx[[e]] <>
            If[e == d, If[n > 0, " + ", " - "] <> ToString[Abs[n]], ""],
          {e, 1, 3}
        ], ", "] <> ")";
    {
      indent <> "const int ijk = layout2.linear(p.i, p.j, p.k);",
      indent <> "const int ijk5 = layout5.linear(p.i, p.j, p.k);",
      indent <> "const T c0 = gf_[ijk];",
      Table[
        {
          Table[
            indent <> "const T " <> name[d, n]
                   <> " = gf_[" <> index[d, n] <> "];",
            {n, points}
          ],
          indent <> "const T s" <> ToString[d] <> " = "
                 <> DissLineName[dOrd] <> "("
                 <> StringRiffle[
                      Append[name[d, #]& /@ dissPoints,
                             "invDxyz[" <> ToString[d - 1] <> "]"], ", "]
                 <> ");",
          indent <> "dgf[" <> ToString[d - 1] <> "].ptr[ijk5] = "
                 <> FDLineName[1, aOrd] <> "("
                 <> StringRiffle[
                      Append[name[d, #]& /@ fdPoints,
                             "invDxyz[" <> ToString[d - 1] <> "]"], ", "]
                 <> ");"
        },
        {d, 1, 3}
      ],
      indent <> "gf_diss_[ijk] = diss_coeff * calc_diss_lines<"
             <> ToString[bOrd] <> ">(s1, s2, s3);"
    }
  ];


(******************************************************************************)
(*                        The kernels of calc_derivs2nd                       *)
(******************************************************************************)
(**
 * calc_derivs2nd and calc_derivs2nd_diss have the same host set-up between
 * their checks and their kernels, and the same first kernel.
 *)

(* Lines of the host set-up: the boxes of the two kernels. They use g, the
   half width of the derivative stencils. *)

Derivs2ndBoxes[] := {
  "  // The tile interior: the box of the second kernel, and what the first",
  "  // kernel tests its position against",
  "  vect<int, dim> bnd_min, bnd_max;",
  "  grid.boundary_box<CI, CJ, CK>(grid.nghostzones, bnd_min, bnd_max);",
  "  vect<int, dim> imin, imax;",
  "  grid.box_int<CI, CJ, CK>(grid.nghostzones, imin, imax);",
  "  if (any(imax <= imin))",
  "    return;",
  "  // Plain copies for the kernel to capture, as the device loop makes of its",
  "  // own bounds (loop_device.hxx)",
  "  const int i0 = imin[0], i1 = imax[0];",
  "  const int j0 = imin[1], j1 = imax[1];",
  "",
  "  // The box of the first kernel",
  "  vect<int, dim> gmin, gmax;",
  "  box_int_grown_xy<CI, CJ, CK>(grid, g, g, gmin, gmax);",
  ""
};

(* Lines of the first kernel: the two inner derivatives, on the grown box *)

Derivs2ndFirstKernel[aOrd_?IntegerQ] := {
  "    // d_y and d_z, on the points where the second kernel reads them",
  "    grid.loop_box_device<CI, CJ, CK>(",
  "      bnd_min, bnd_max, gmin, gmax,",
  "      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {",
  "        const bool xin = p.i >= i0 && p.i < i1;",
  "        const bool yin = p.j >= j0 && p.j < j1;",
  "        // A corner: nothing reads it",
  "        if (!xin && !yin)",
  "          return;",
  "        const int ijk5 = layout5.linear(p.i, p.j, p.k);",
  "        dgf[2].ptr[ijk5] = fd_1_o" <> ToString[aOrd]
                                         <> "<3>(layout2, gf_, p.i, p.j, p.k, invDxyz);",
  "        // d_y is read along x only",
  "        if (yin)",
  "          dgf[1].ptr[ijk5] = fd_1_o" <> ToString[aOrd]
                                           <> "<2>(layout2, gf_, p.i, p.j, p.k, invDxyz);",
  "      });"
};

(**
 * Lines of the second kernel of calc_derivs2nd_diss: the seven derivatives
 * of calc_derivs2nd's second kernel, of order aOrd, and the dissipation term
 * calc_diss<bOrd> of the field.
 *
 * It is written as the kernel of calc_derivs1st_diss is: each point is
 * loaded once, by name, and the line forms of the stencils are called with
 * the values. A line is the field along x, y or z, or a stored first
 * derivative along the direction of the mixed derivative it gives:
 *
 *   field along x   -> s1, d_x, d_xx       d_y along x -> d_xy
 *   field along y   -> s2, d_yy            d_z along x -> d_xz
 *   field along z   -> s3, d_zz            d_z along y -> d_yz
 *
 * A value is stored when its line is done.
 *)

Derivs2ndDissKernel[aOrd_?IntegerQ, bOrd_?IntegerQ] :=
  Module[{dOrd, fd1Points, fd2Points, dissPoints, strDir, strIdx, indent,
          offset, load, call, fieldLine, storedLine},
    (* calc_diss<bOrd> sums the line stencils diss_dOrd_odOrd *)
    dOrd = bOrd + 2;
    fd1Points = StencilPoints[aOrd, 1];
    fd2Points = StencilPoints[aOrd, 2];
    dissPoints = StencilPoints[dOrd, dOrd];
    strDir = {"x", "y", "z"};
    strIdx = {"p.i", "p.j", "p.k"};
    indent = "          ";
    (* The indexes of the point n steps along direction d *)
    offset[d_, n_] :=
      StringRiffle[
        Table[
          strIdx[[e]] <>
            If[e == d, If[n > 0, " + ", " - "] <> ToString[Abs[n]], ""],
          {e, 1, 3}
        ], ", "];
    (* A stencil called with the values named prefix <> point; the centre of
       the field is c0 *)
    call[fname_, prefix_, d_, points_] :=
      fname <> "("
            <> StringRiffle[
                 Append[
                   If[# == 0, "c0", prefix <> ToString[GetGFIndexName[#]]]&
                     /@ points,
                   "invDxyz[" <> ToString[d - 1] <> "]"], ", "]
            <> ")";
    (* The field along direction d: its points off the centre, which any of
       its stencils reads, then the dissipation line and the derivatives *)
    fieldLine[d_, stores_] :=
      {
        Table[
          indent <> "const T " <> strDir[[d]] <> ToString[GetGFIndexName[n]]
                 <> " = gf_[layout2.linear(" <> offset[d, n] <> ")];",
          {n, DeleteCases[
                Union[If[d == 1, fd1Points, {}], fd2Points, dissPoints], 0]}
        ],
        indent <> "const T s" <> ToString[d] <> " = "
               <> call[DissLineName[dOrd], strDir[[d]], d, dissPoints] <> ";",
        stores
      };
    (* The stored derivative dgf[c] along direction d, and the mixed
       derivative it gives *)
    storedLine[c_, d_, lhs_] :=
      Module[{prefix = "d" <> strDir[[c + 1]] <> strDir[[d]]},
        {
          Table[
            indent <> "const T " <> prefix <> ToString[GetGFIndexName[n]]
                   <> " = dgf[" <> ToString[c] <> "].ptr[layout5.linear("
                   <> offset[d, n] <> ")];",
            {n, fd1Points}
          ],
          indent <> lhs <> " = "
                 <> call[FDLineName[1, aOrd], prefix, d, fd1Points] <> ";"
        }
      ];
    {
      indent <> "const int ijk = layout2.linear(p.i, p.j, p.k);",
      indent <> "const int ijk5 = layout5.linear(p.i, p.j, p.k);",
      indent <> "const T c0 = gf_[ijk];",
      fieldLine[1, {
        indent <> "dgf[0].ptr[ijk5] = "
               <> call[FDLineName[1, aOrd], "x", 1, fd1Points] <> ";",
        indent <> "ddgf[0].ptr[ijk5] = "
               <> call[FDLineName[2, aOrd], "x", 1, fd2Points] <> ";"
      }],
      storedLine[1, 1, "ddgf[1].ptr[ijk5]"],
      storedLine[2, 1, "ddgf[2].ptr[ijk5]"],
      fieldLine[2, {
        indent <> "ddgf[3].ptr[ijk5] = "
               <> call[FDLineName[2, aOrd], "y", 2, fd2Points] <> ";"
      }],
      storedLine[2, 2, "ddgf[4].ptr[ijk5]"],
      fieldLine[3, {
        indent <> "ddgf[5].ptr[ijk5] = "
               <> call[FDLineName[2, aOrd], "z", 3, fd2Points] <> ";"
      }],
      indent <> "gf_diss_[ijk] = diss_coeff * calc_diss_lines<"
             <> ToString[bOrd] <> ">(s1, s2, s3);"
    }
  ];


(******************)
(* Print to Files *)
(******************)

Generate["CarpetXGPU", "finitediffx_derivsGF3D5.hxx", {
  "#include <loop_device.hxx>",
  "",
  "#include <algorithm>",
  "#include <array>",
  "#include <cmath>",
  "",
  "#include \"finitediffx_derivsinline.hxx\"",
  "#include \"finitediffx_dissinline.hxx\"",
  "#include \"finitediffx_gf3d5factory.hxx\"",
  "",
  "namespace FiniteDiffX {",
  "using namespace Loop;",
  "using namespace std;",
  "",

  (****************************************)
  (* First-order Finite Difference Scheme *)
  (****************************************)

  "template <int CI, int CJ, int CK, typename T>",
  "CCTK_ATTRIBUTE_NOINLINE void",
  "calc_derivs1st(const GridDescBaseDevice &grid,",
  "               const GF3D5layout &layout5,",
  "               const array<GF3D5<T>, 3> &dgf,",
  "               const GF3D2layout &layout2,",
  "               const T *gf_,",
  "               const array<T, 3> &invDxyz,",
  "               const int deriv_order) {",
  "  switch (deriv_order) {",
  Table[
    {
      "  case " <> ToString[aOrd] <> ": {",
      "    grid.loop_int_device<CI, CJ, CK>(",
      "      grid.nghostzones,",
      "      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {",
      "        const int ijk5 = layout5.linear(p.i, p.j, p.k);",
      "        dgf[0].ptr[ijk5] = fd_1_o" <> ToString[aOrd]
                                             <> "<1>(layout2, gf_, p.i, p.j, p.k, invDxyz);",
      "        dgf[1].ptr[ijk5] = fd_1_o" <> ToString[aOrd]
                                             <> "<2>(layout2, gf_, p.i, p.j, p.k, invDxyz);",
      "        dgf[2].ptr[ijk5] = fd_1_o" <> ToString[aOrd]
                                             <> "<3>(layout2, gf_, p.i, p.j, p.k, invDxyz);",
      "      });",
      "    break;",
      "  }"
    },
    {aOrd, 2, 8, 2}
  ],
  "  default:",
  "    CCTK_VERROR(\"calc_derivs1st: unsupported deriv_order %d\", deriv_order);",
  "  }",
  "}",
  "",

  "template <int CI, int CJ, int CK, typename T>",
  "CCTK_ATTRIBUTE_NOINLINE void",
  "calc_derivs1st(const GridDescBaseDevice &grid,",
  "               const GF3D5layout &layout5,",
  "               const array<array<GF3D5<T>, 3>, 3> &dgf,",
  "               const GF3D2layout &layout2,",
  "               const array<const T *, 3> &gf_,",
  "               const array<T, 3> &invDxyz,",
  "               const int deriv_order) {",
  "  for (int a = 0; a < 3; ++a)",
  "    calc_derivs1st<CI, CJ, CK>(grid, layout5, dgf[a], layout2, gf_[a],",
  "                               invDxyz, deriv_order);",
  "}",
  "",

  "template <int CI, int CJ, int CK, typename T>",
  "CCTK_ATTRIBUTE_NOINLINE void",
  "calc_derivs1st(const GridDescBaseDevice &grid,",
  "               const GF3D5layout &layout5,",
  "               const array<array<GF3D5<T>, 3>, 6> &dgf,",
  "               const GF3D2layout &layout2,",
  "               const array<const T *, 6> &gf_,",
  "               const array<T, 3> &invDxyz,",
  "               const int deriv_order) {",
  "  for (int a = 0; a < 6; ++a)",
  "    calc_derivs1st<CI, CJ, CK>(grid, layout5, dgf[a], layout2, gf_[a],",
  "                               invDxyz, deriv_order);",
  "}",
  "",
  "",


  (**********************************************************************)
  (* First-order Finite Difference Scheme, with the dissipation term    *)
  (**********************************************************************)

  "// The three first derivatives on layout5 and, from the same kernel, the",
  "// dissipation term of the field,",
  "//",
  "//   gf_diss_ = diss_coeff * calc_diss<diss_deriv_order>(gf_),",
  "//",
  "// on layout2, on the tile interior. diss_deriv_order is the template",
  "// argument of calc_diss (finitediffx_dissinline.hxx), whose stencil reaches",
  "// diss_deriv_order / 2 + 1 points. A kernel holds one derivative order and",
  "// one dissipation order, and both are chosen here, on the host. It loads",
  "// each point of gf_ once and calls the line forms of the stencils with the",
  "// values: of two inlined stencils which load their own points, the device",
  "// compiler did not share every load. A derivative is stored when its",
  "// direction is done, which keeps the kernel from holding the points of",
  "// all three lines at once.",
  "template <int CI, int CJ, int CK, typename T>",
  "CCTK_ATTRIBUTE_NOINLINE void",
  "calc_derivs1st_diss(const GridDescBaseDevice &grid,",
  "                    const GF3D5layout &layout5,",
  "                    const array<GF3D5<T>, 3> &dgf,",
  "                    const GF3D2layout &layout2,",
  "                    const T *gf_,",
  "                    T *gf_diss_,",
  "                    const T diss_coeff,",
  "                    const array<T, 3> &invDxyz,",
  "                    const int deriv_order,",
  "                    const int diss_deriv_order) {",

  (* Host checks, shared by the sixteen kernels *)

  "  // The check of the ghost zones takes the stencil widths from the two",
  "  // orders, so they are checked first",
  "  if (deriv_order != 2 && deriv_order != 4 && deriv_order != 6 &&",
  "      deriv_order != 8)",
  "    CCTK_VERROR(\"calc_derivs1st_diss: unsupported deriv_order %d\",",
  "                deriv_order);",
  "  if (diss_deriv_order != 2 && diss_deriv_order != 4 &&",
  "      diss_deriv_order != 6 && diss_deriv_order != 8)",
  "    CCTK_VERROR(\"calc_derivs1st_diss: unsupported diss_deriv_order %d\",",
  "                diss_deriv_order);",
  "",
  "  // The kernel reads the grid function g points away in each direction:",
  "  // the wider of the derivative stencil and the dissipation stencil",
  "  const int g = std::max(deriv_order / 2, diss_deriv_order / 2 + 1);",
  "  if (any(grid.nghostzones < g))",
  "    CCTK_VERROR(\"calc_derivs1st_diss: deriv_order %d with diss_deriv_order \"",
  "                \"%d needs at least %d ghost zones in each direction, and \"",
  "                \"there are (%d, %d, %d)\",",
  "                deriv_order, diss_deriv_order, g, grid.nghostzones[0],",
  "                grid.nghostzones[1], grid.nghostzones[2]);",
  "",
  "  switch (deriv_order) {",
  Table[
    {
      "  case " <> ToString[aOrd] <> ": {",
      "    switch (diss_deriv_order) {",
      Table[
        {
          "    case " <> ToString[bOrd] <> ": {",
          "      grid.loop_int_device<CI, CJ, CK>(",
          "        grid.nghostzones,",
          "        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {",
          Derivs1stDissKernel[aOrd, bOrd],
          "        });",
          "      break;",
          "    }"
        },
        {bOrd, 2, 8, 2}
      ],
      "    default:",
      "      CCTK_VERROR(\"calc_derivs1st_diss: unsupported diss_deriv_order %d\",",
      "                  diss_deriv_order);",
      "    }",
      "    break;",
      "  }"
    },
    {aOrd, 2, 8, 2}
  ],
  "  default:",
  "    CCTK_VERROR(\"calc_derivs1st_diss: unsupported deriv_order %d\",",
  "                deriv_order);",
  "  }",
  "}",
  "",

  "template <int CI, int CJ, int CK, typename T>",
  "CCTK_ATTRIBUTE_NOINLINE void",
  "calc_derivs1st_diss(const GridDescBaseDevice &grid,",
  "                    const GF3D5layout &layout5,",
  "                    const array<array<GF3D5<T>, 3>, 3> &dgf,",
  "                    const GF3D2layout &layout2,",
  "                    const array<const T *, 3> &gf_,",
  "                    const array<T *, 3> &gf_diss_,",
  "                    const T diss_coeff,",
  "                    const array<T, 3> &invDxyz,",
  "                    const int deriv_order,",
  "                    const int diss_deriv_order) {",
  "  for (int a = 0; a < 3; ++a)",
  "    calc_derivs1st_diss<CI, CJ, CK>(grid, layout5, dgf[a], layout2, gf_[a],",
  "                                    gf_diss_[a], diss_coeff, invDxyz,",
  "                                    deriv_order, diss_deriv_order);",
  "}",
  "",

  "template <int CI, int CJ, int CK, typename T>",
  "CCTK_ATTRIBUTE_NOINLINE void",
  "calc_derivs1st_diss(const GridDescBaseDevice &grid,",
  "                    const GF3D5layout &layout5,",
  "                    const array<array<GF3D5<T>, 3>, 6> &dgf,",
  "                    const GF3D2layout &layout2,",
  "                    const array<const T *, 6> &gf_,",
  "                    const array<T *, 6> &gf_diss_,",
  "                    const T diss_coeff,",
  "                    const array<T, 3> &invDxyz,",
  "                    const int deriv_order,",
  "                    const int diss_deriv_order) {",
  "  for (int a = 0; a < 6; ++a)",
  "    calc_derivs1st_diss<CI, CJ, CK>(grid, layout5, dgf[a], layout2, gf_[a],",
  "                                    gf_diss_[a], diss_coeff, invDxyz,",
  "                                    deriv_order, diss_deriv_order);",
  "}",
  "",
  "",


  (*****************************************)
  (* Second-order Finite Difference Scheme *)
  (*****************************************)

  "// The mixed second derivatives are first derivatives of stored first",
  "// derivatives,",
  "//",
  "//   d_xy = D_x(d_y f),  d_xz = D_x(d_z f),  d_yz = D_y(d_z f),",
  "//",
  "// with D the first-derivative stencil of the order. The stencil of a mixed",
  "// derivative in finitediffx_derivsinline.hxx is the product of two such",
  "// stencils, so this reads the same field points and differs from it by",
  "// roundoff. A call launches two kernels: the first stores d_y and d_z on",
  "// the tile interior grown by deriv_order / 2 points in x and y, the second",
  "// stores the other seven derivatives on the tile interior. layout5 must",
  "// contain the grown box, as the one from get_GF3D5layout does.",
  "template <int CI, int CJ, int CK, typename T>",
  "CCTK_ATTRIBUTE_NOINLINE void",
  "calc_derivs2nd(const GridDescBaseDevice &grid,",
  "               const GF3D5layout &layout5,",
  "               const array<GF3D5<T>, 3> &dgf,",
  "               const array<GF3D5<T>, 6> &ddgf,",
  "               const GF3D2layout &layout2,",
  "               const T *gf_,",
  "               const array<T, 3> &invDxyz,",
  "               const int deriv_order) {",

  (* Host set-up, shared by the four orders *)

  "  // The checks below take the stencil width from deriv_order, so it is",
  "  // checked first",
  "  if (deriv_order != 2 && deriv_order != 4 && deriv_order != 6 &&",
  "      deriv_order != 8)",
  "    CCTK_VERROR(\"calc_derivs2nd: unsupported deriv_order %d\", deriv_order);",
  "",
  "  // Half the width of the stencils",
  "  const int g = deriv_order / 2;",
  "",
  "  // Both kernels read the grid function g points away in each direction",
  "  if (any(grid.nghostzones < g))",
  "    CCTK_VERROR(\"calc_derivs2nd: deriv_order %d needs at least %d ghost \"",
  "                \"zones in each direction, and there are (%d, %d, %d)\",",
  "                deriv_order, g, grid.nghostzones[0], grid.nghostzones[1],",
  "                grid.nghostzones[2]);",
  "",
  Derivs2ndBoxes[],
  "  // The first kernel writes outside the tile interior, and linear() checks",
  "  // its indices under CCTK_DEBUG only. With enough ghost zones the layout",
  "  // from get_GF3D5layout contains the box, so this is a layout built by",
  "  // other means",
  "  if (any(layout5.imin > gmin) || any(layout5.imax < gmax))",
  "    CCTK_VERROR(\"calc_derivs2nd: the layout of the temporaries does not \"",
  "                \"contain the tile interior grown by %d points in x and y. \"",
  "                \"Build it with get_GF3D5layout\",",
  "                g);",
  "",
  "  switch (deriv_order) {",
  Table[
    {
      "  case " <> ToString[aOrd] <> ": {",

      (* First kernel: the two inner derivatives, on the grown box *)

      Derivs2ndFirstKernel[aOrd],

      (* Second kernel: the rest, on the interior *)

      "    // The rest: d_xy = D_x(d_y), d_xz = D_x(d_z), d_yz = D_y(d_z)",
      "    grid.loop_int_device<CI, CJ, CK>(",
      "      grid.nghostzones,",
      "      [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {",
      "        const int ijk5 = layout5.linear(p.i, p.j, p.k);",
      "        dgf[0].ptr[ijk5] = fd_1_o" <> ToString[aOrd]
                                             <> "<1>(layout2, gf_, p.i, p.j, p.k, invDxyz);",
      "        ddgf[0].ptr[ijk5] = fd_2_o" <> ToString[aOrd]
                                              <> "<1, 1>(layout2, gf_, p.i, p.j, p.k, invDxyz);",
      "        ddgf[1].ptr[ijk5] = fd_1_o" <> ToString[aOrd]
                                              <> "<1>(layout5, dgf[1].ptr, p.i, p.j, p.k, invDxyz);",
      "        ddgf[2].ptr[ijk5] = fd_1_o" <> ToString[aOrd]
                                              <> "<1>(layout5, dgf[2].ptr, p.i, p.j, p.k, invDxyz);",
      "        ddgf[3].ptr[ijk5] = fd_2_o" <> ToString[aOrd]
                                              <> "<2, 2>(layout2, gf_, p.i, p.j, p.k, invDxyz);",
      "        ddgf[4].ptr[ijk5] = fd_1_o" <> ToString[aOrd]
                                              <> "<2>(layout5, dgf[2].ptr, p.i, p.j, p.k, invDxyz);",
      "        ddgf[5].ptr[ijk5] = fd_2_o" <> ToString[aOrd]
                                              <> "<3, 3>(layout2, gf_, p.i, p.j, p.k, invDxyz);",
      "      });",
      "    break;",
      "  }"
    },
    {aOrd, 2, 8, 2}
  ],
  "  default:",
  "    CCTK_VERROR(\"calc_derivs2nd: unsupported deriv_order %d\", deriv_order);",
  "  }",
  "}",
  "",

  "template <int CI, int CJ, int CK, typename T>",
  "CCTK_ATTRIBUTE_NOINLINE void",
  "calc_derivs2nd(const GridDescBaseDevice &grid,",
  "               const GF3D5layout &layout5,",
  "               const array<array<GF3D5<T>, 3>, 3> &dgf,",
  "               const array<array<GF3D5<T>, 6>, 3> &ddgf,",
  "               const GF3D2layout &layout2,",
  "               const array<const T *, 3> &gf_,",
  "               const array<T, 3> &invDxyz,",
  "               const int deriv_order) {",
  "  for (int a = 0; a < 3; ++a)",
  "    calc_derivs2nd<CI, CJ, CK>(grid, layout5, dgf[a], ddgf[a],",
  "                               layout2, gf_[a], invDxyz, deriv_order);",
  "}",
  "",

  "template <int CI, int CJ, int CK, typename T>",
  "CCTK_ATTRIBUTE_NOINLINE void",
  "calc_derivs2nd(const GridDescBaseDevice &grid,",
  "               const GF3D5layout &layout5,",
  "               const array<array<GF3D5<T>, 3>, 6> &dgf,",
  "               const array<array<GF3D5<T>, 6>, 6> &ddgf,",
  "               const GF3D2layout &layout2,",
  "               const array<const T *, 6> &gf_,",
  "               const array<T, 3> &invDxyz,",
  "               const int deriv_order) {",
  "  for (int a = 0; a < 6; ++a)",
  "    calc_derivs2nd<CI, CJ, CK>(grid, layout5, dgf[a], ddgf[a],",
  "                               layout2, gf_[a], invDxyz, deriv_order);",
  "}",
  "",
  "",


  (***********************************************************************)
  (* Second-order Finite Difference Scheme, with the dissipation term    *)
  (***********************************************************************)

  "// calc_derivs2nd and, from its second kernel, the dissipation term of the",
  "// field,",
  "//",
  "//   gf_diss_ = diss_coeff * calc_diss<diss_deriv_order>(gf_),",
  "//",
  "// on layout2, on the tile interior. The first kernel is that of",
  "// calc_derivs2nd. The second holds one derivative order and one",
  "// dissipation order, both chosen here, on the host. It loads each point of",
  "// gf_ and of the two stored derivatives once and calls the line forms of",
  "// the stencils with the values, as the kernel of calc_derivs1st_diss does,",
  "// and stores a value when its line is done.",
  "template <int CI, int CJ, int CK, typename T>",
  "CCTK_ATTRIBUTE_NOINLINE void",
  "calc_derivs2nd_diss(const GridDescBaseDevice &grid,",
  "                    const GF3D5layout &layout5,",
  "                    const array<GF3D5<T>, 3> &dgf,",
  "                    const array<GF3D5<T>, 6> &ddgf,",
  "                    const GF3D2layout &layout2,",
  "                    const T *gf_,",
  "                    T *gf_diss_,",
  "                    const T diss_coeff,",
  "                    const array<T, 3> &invDxyz,",
  "                    const int deriv_order,",
  "                    const int diss_deriv_order) {",

  (* Host set-up *)

  "  // The checks below take the stencil widths from the two orders, so they",
  "  // are checked first",
  "  if (deriv_order != 2 && deriv_order != 4 && deriv_order != 6 &&",
  "      deriv_order != 8)",
  "    CCTK_VERROR(\"calc_derivs2nd_diss: unsupported deriv_order %d\",",
  "                deriv_order);",
  "  if (diss_deriv_order != 2 && diss_deriv_order != 4 &&",
  "      diss_deriv_order != 6 && diss_deriv_order != 8)",
  "    CCTK_VERROR(\"calc_derivs2nd_diss: unsupported diss_deriv_order %d\",",
  "                diss_deriv_order);",
  "",
  "  // Half the width of the derivative stencils: what the first kernel's box",
  "  // is grown by",
  "  const int g = deriv_order / 2;",
  "",
  "  // The second kernel also reads the grid function as far as the",
  "  // dissipation stencil reaches",
  "  const int reach = std::max(g, diss_deriv_order / 2 + 1);",
  "  if (any(grid.nghostzones < reach))",
  "    CCTK_VERROR(\"calc_derivs2nd_diss: deriv_order %d with diss_deriv_order \"",
  "                \"%d needs at least %d ghost zones in each direction, and \"",
  "                \"there are (%d, %d, %d)\",",
  "                deriv_order, diss_deriv_order, reach, grid.nghostzones[0],",
  "                grid.nghostzones[1], grid.nghostzones[2]);",
  "",
  Derivs2ndBoxes[],
  "  // As in calc_derivs2nd: the first kernel writes outside the tile interior",
  "  if (any(layout5.imin > gmin) || any(layout5.imax < gmax))",
  "    CCTK_VERROR(\"calc_derivs2nd_diss: the layout of the temporaries does \"",
  "                \"not contain the tile interior grown by %d points in x \"",
  "                \"and y. Build it with get_GF3D5layout\",",
  "                g);",
  "",
  "  switch (deriv_order) {",
  Table[
    {
      "  case " <> ToString[aOrd] <> ": {",

      (* First kernel: that of calc_derivs2nd *)

      Derivs2ndFirstKernel[aOrd],

      (* Second kernel: the rest and the term, on the interior *)

      "    // The rest, as in calc_derivs2nd, and the dissipation term",
      "    switch (diss_deriv_order) {",
      Table[
        {
          "    case " <> ToString[bOrd] <> ": {",
          "      grid.loop_int_device<CI, CJ, CK>(",
          "        grid.nghostzones,",
          "        [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {",
          Derivs2ndDissKernel[aOrd, bOrd],
          "        });",
          "      break;",
          "    }"
        },
        {bOrd, 2, 8, 2}
      ],
      "    default:",
      "      CCTK_VERROR(\"calc_derivs2nd_diss: unsupported diss_deriv_order %d\",",
      "                  diss_deriv_order);",
      "    }",
      "    break;",
      "  }"
    },
    {aOrd, 2, 8, 2}
  ],
  "  default:",
  "    CCTK_VERROR(\"calc_derivs2nd_diss: unsupported deriv_order %d\",",
  "                deriv_order);",
  "  }",
  "}",
  "",

  "template <int CI, int CJ, int CK, typename T>",
  "CCTK_ATTRIBUTE_NOINLINE void",
  "calc_derivs2nd_diss(const GridDescBaseDevice &grid,",
  "                    const GF3D5layout &layout5,",
  "                    const array<array<GF3D5<T>, 3>, 3> &dgf,",
  "                    const array<array<GF3D5<T>, 6>, 3> &ddgf,",
  "                    const GF3D2layout &layout2,",
  "                    const array<const T *, 3> &gf_,",
  "                    const array<T *, 3> &gf_diss_,",
  "                    const T diss_coeff,",
  "                    const array<T, 3> &invDxyz,",
  "                    const int deriv_order,",
  "                    const int diss_deriv_order) {",
  "  for (int a = 0; a < 3; ++a)",
  "    calc_derivs2nd_diss<CI, CJ, CK>(grid, layout5, dgf[a], ddgf[a], layout2,",
  "                                    gf_[a], gf_diss_[a], diss_coeff, invDxyz,",
  "                                    deriv_order, diss_deriv_order);",
  "}",
  "",

  "template <int CI, int CJ, int CK, typename T>",
  "CCTK_ATTRIBUTE_NOINLINE void",
  "calc_derivs2nd_diss(const GridDescBaseDevice &grid,",
  "                    const GF3D5layout &layout5,",
  "                    const array<array<GF3D5<T>, 3>, 6> &dgf,",
  "                    const array<array<GF3D5<T>, 6>, 6> &ddgf,",
  "                    const GF3D2layout &layout2,",
  "                    const array<const T *, 6> &gf_,",
  "                    const array<T *, 6> &gf_diss_,",
  "                    const T diss_coeff,",
  "                    const array<T, 3> &invDxyz,",
  "                    const int deriv_order,",
  "                    const int diss_deriv_order) {",
  "  for (int a = 0; a < 6; ++a)",
  "    calc_derivs2nd_diss<CI, CJ, CK>(grid, layout5, dgf[a], ddgf[a], layout2,",
  "                                    gf_[a], gf_diss_[a], diss_coeff, invDxyz,",
  "                                    deriv_order, diss_deriv_order);",
  "}",
  "",
  "",


  (*****************)
  (* Copy to GF3D5 *)
  (*****************)

  "template <int CI, int CJ, int CK, typename T>",
  "CCTK_ATTRIBUTE_NOINLINE void",
  "calc_copy(const GridDescBaseDevice &grid,",
  "          const GF3D5layout &layout5,",
  "          const GF3D5<T> &gf,",
  "          const GF3D2layout &layout2,",
  "          const T *gf_) {",
  "  grid.loop_int_device<CI, CJ, CK>(",
  "    grid.nghostzones,",
  "    [=] CCTK_DEVICE(const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {",
  "      const int ijk2 = layout2.linear(p.i, p.j, p.k);",
  "      const int ijk5 = layout5.linear(p.i, p.j, p.k);",
  "      gf.ptr[ijk5] = gf_[ijk2];",
  "    });",
  "}",
  "",

  "template <int CI, int CJ, int CK, typename T>",
  "CCTK_ATTRIBUTE_NOINLINE void",
  "calc_copy(const GridDescBaseDevice &grid,",
  "          const GF3D5layout &layout5,",
  "          const array<GF3D5<T>, 3> &gf,",
  "          const GF3D2layout &layout2,",
  "          const array<const T *, 3> &gf_) {",
  "  for (int a = 0; a < 3; ++a)",
  "    calc_copy<CI, CJ, CK>(grid, layout5, gf[a], layout2, gf_[a]);",
  "}",
  "",

  "template <int CI, int CJ, int CK, typename T>",
  "CCTK_ATTRIBUTE_NOINLINE void",
  "calc_copy(const GridDescBaseDevice &grid,",
  "          const GF3D5layout &layout5,",
  "          const array<GF3D5<T>, 6> &gf,",
  "          const GF3D2layout &layout2,",
  "          const array<const T *, 6> &gf_) {",
  "  for (int a = 0; a < 6; ++a)",
  "    calc_copy<CI, CJ, CK>(grid, layout5, gf[a], layout2, gf_[a]);",
  "}",
  "",
  "",


  "} // namespace FiniteDiffX"
}];
