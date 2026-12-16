(* ::Package:: *)

(* finitediffx_dissinline.wl *)

(* (c) Liwei Ji, 02/2025 *)

(******************)
(* Configurations *)
(******************)

Needs["xAct`xCoba`", FileNameJoin[{Environment["GENERATO"], "src/Generato.wl"}]]

SetVerbose[False];

SetPrintDate[False];


(******************)
(* Print to Files *)
(******************)

Generate["CarpetXGPU", "finitediffx_dissinline.hxx", {
  "#include <loop_device.hxx>",
  "",
  "#include <array>",
  "#include <cmath>",
  "",
  "#include \"finitediffx_derivsinline.hxx\"",
  "",
  "namespace FiniteDiffX {",
  "using namespace Arith;",
  "using namespace Loop;",
  "",
  "// The dissipation term of a point from its three line stencils: s1, s2",
  "// and s3 are diss_N_oN<D>, or diss_N_oN_line, of the three directions,",
  "// with N = deriv_order + 2. calc_diss computes the three and calls this;",
  "// a kernel which has loaded the points itself calls it with its own",
  "// (calc_derivs1st_diss in finitediffx_derivsGF3D5.hxx).",
  "template <int deriv_order, typename T>",
  "CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T",
  "calc_diss_lines(const T s1, const T s2, const T s3) {",
  "  constexpr int diss_order = deriv_order + 2;",
  "  constexpr int sign = diss_order % 4 == 0 ? -1 : +1;",
  "  return sign / T(pown(2, deriv_order + 2)) * (s1 + s2 + s3);",
  "}",
  "",
  "template <int deriv_order, typename T>",
  "CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T",
  "calc_diss(const GF3D2layout &layout, const T *gf, int i, int j, int k,",
  "          const std::array<T, 3> &invDx) {",
  Table[
    {
      If[aOrd == 2, "  ", "  } else "]
        <> "if constexpr (deriv_order == " <> ToString[aOrd] <>") {",
      "    return calc_diss_lines<deriv_order>(",
      "        diss_" <>  ToString[aOrd + 2] <> "_o" <> ToString[aOrd + 2]
                         <> "<1>(layout, gf, i, j, k, invDx),",
      "        diss_" <>  ToString[aOrd + 2] <> "_o" <> ToString[aOrd + 2]
                         <> "<2>(layout, gf, i, j, k, invDx),",
      "        diss_" <>  ToString[aOrd + 2] <> "_o" <> ToString[aOrd + 2]
                         <> "<3>(layout, gf, i, j, k, invDx));"
    },
    {aOrd, 2, 8, 2}
  ],
  "  } else {",
  "    assert(0);",
  "  }",
  "}",
  "",

  "} // namespace FiniteDiffX"
}];
