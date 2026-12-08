(* ::Package:: *)

(* finitediffx_derivsinline.wl *)

(* (c) Liwei Ji, 02/2025 *)

(******************)
(* Configurations *)
(******************)

Needs["xAct`xCoba`", FileNameJoin[{Environment["GENERATO"], "src/Generato.wl"}]]

SetVerbose[False];

SetPrintDate[False];


(******************************************************************************)
(*                    Finite difference stencil function                      *)
(******************************************************************************)
(**
 * Each function returns lines of the output file, to be put in the program
 * handed to Generate. The stencil points and their coefficients are those of
 * Generato`Stencil`.
 *)

(* Lines which define the 3D indexes of the stencil points *)

Indexes3D[accuracyOrd_?IntegerQ, fdOrd_?IntegerQ, strDir_?StringQ] :=
  Module[{stencils, solution},
    (* Get stencils and finite difference coefficients *)
    stencils = GetCenteringStencils[accuracyOrd];
    solution = GetFiniteDifferenceCoefficients[stencils, fdOrd];
    (* Construct the finite difference index expression *)
    Join[
      {"  constexpr int D = " <> strDir <> " - 1;"},
      Table[
        If[(Subscript[StencilCoefficient, index] /. solution) == 0,
          Nothing
          ,
          "  const int " <> ToString[GetGFIndexName[index]] <>
            If[index == 0,
              " = layout.linear(i, j, k);"
              ,
              " = layout.linear("
                <> "i + (D == 0 ? " <> ToString[index] <> " : 0), "
                <> "j + (D == 1 ? " <> ToString[index] <> " : 0), "
                <> "k + (D == 2 ? " <> ToString[index] <> " : 0));"
            ]
        ]
        ,
        {index, stencils}
      ]
    ]
  ];

Indexes3DMix2nd[accuracyOrd_?IntegerQ, strDir1_?StringQ, strDir2_?StringQ] :=
  Module[{stencils, solution},
    (* Get stencils and finite difference coefficients *)
    stencils = GetCenteringStencils[accuracyOrd];
    solution = GetFiniteDifferenceCoefficients[stencils, 1];
    (* Construct the finite difference index expression *)
    Join[
      {
        "  constexpr int D1 = " <> strDir1 <> " - 1;",
        "  constexpr int D2 = " <> strDir2 <> " - 1;"
      },
      Flatten[Table[
        If[(Subscript[StencilCoefficient, index1] /. solution) == 0 ||
           (Subscript[StencilCoefficient, index2] /. solution) == 0,
          Nothing
          ,
          "  const int " <> ToString[GetGFIndexNameMix2nd[index1, index2]] <>
            If[index1 != 0 && index2 != 0,
              If[index1 == index2,
                " = layout.linear("
                  <> "i + (D1 != 0 && D2 != 0 ? 0 : " <> ToString[index1] <> "), "
                  <> "j + (D1 != 1 && D2 != 1 ? 0 : " <> ToString[index1] <> "), "
                  <> "k + (D1 != 2 && D2 != 2 ? 0 : " <> ToString[index1] <> "));"
                ,
                " = layout.linear("
                  <> "i + (D1 != 0 && D2 != 0 ? 0 : (D1 == 0 ? "
                  <> ToString[index1] <> " : " <> ToString[index2] <> ")), "
                  <> "j + (D1 != 1 && D2 != 1 ? 0 : (D1 == 1 ? "
                  <> ToString[index1] <> " : " <> ToString[index2] <> ")), "
                  <> "k + (D1 != 2 && D2 != 2 ? 0 : (D1 == 2 ? "
                  <> ToString[index1] <> " : " <> ToString[index2] <> ")));"
              ]
              ,
              If[index1 == 0 && index2 == 0,
                " = layout.linear(i, j, k);"
                ,
                If[index1 == 0,
                  " = layout.linear("
                    <> "i + (D2 == 0 ? " <> ToString[index2] <> " : 0), "
                    <> "j + (D2 == 1 ? " <> ToString[index2] <> " : 0), "
                    <> "k + (D2 == 2 ? " <> ToString[index2] <> " : 0));"
                  ,
                  " = layout.linear("
                    <> "i + (D1 == 0 ? " <> ToString[index1] <> " : 0), "
                    <> "j + (D1 == 1 ? " <> ToString[index1] <> " : 0), "
                    <> "k + (D1 == 2 ? " <> ToString[index1] <> " : 0));"
                ]
              ]
            ]
        ]
        ,
        {index1, stencils}, {index2, stencils}
      ]]
    ]
  ];

(* Lines of the FD expression *)

Options[FDExpression] := {ForDissipation -> False};

FDExpression[OptionsPattern[],
             accuracyOrd_?IntegerQ, fdOrd_?IntegerQ, strIdx_?StringQ] :=
  Module[{stencils, solution, buf, rule, fordiss},
    {fordiss} = OptionValue[{ForDissipation}];
    (* Rules for string replacements *)
    rule = {
      "invdx" -> strIdx <> "[D]",
      "Power(" -> "CFormX::Power("
    };
    (* Get stencils and finite difference coefficients *)
    stencils = GetCenteringStencils[accuracyOrd];
    solution = GetFiniteDifferenceCoefficients[stencils, fdOrd];
    (* Construct the finite difference expression *)
    buf = "    " <> ToString[CForm[
      (Sum[
        (Subscript[StencilCoefficient, index] /. solution) *
        gf[[GetGFIndexName[index]]],
        {index, stencils}] // Simplify) *
      If[fordiss, invdx, Product[invdx, {i, 1, fdOrd}]]
    ]] <> ";";
    {StringReplace[buf, rule]}
  ];

FDExpressionMix2nd[accuracyOrd_?IntegerQ, strIdx_?StringQ] :=
  Module[{stencils, solution, buf, rule},
    (* Rules for string replacements *)
    rule = {
      "invdx1" -> strIdx <> "[D1]",
      "invdx2" -> strIdx <> "[D2]"
    };
    (* Get stencils and finite difference coefficients *)
    stencils = GetCenteringStencils[accuracyOrd];
    solution = GetFiniteDifferenceCoefficients[stencils, 1];
    (* Construct the finite difference expression *)
    buf = "    " <> ToString[CForm[
      (Sum[
        (Subscript[StencilCoefficient, index1] /. solution) *
        (Subscript[StencilCoefficient, index2] /. solution) *
        gf[[GetGFIndexNameMix2nd[index1, index2]]],
        {index1, stencils}, {index2, stencils}] // Simplify) *
      invdx1 invdx2
    ]] <> ";";
    {StringReplace[buf, rule]}
  ];


(******************)
(* Print to Files *)
(******************)

Generate["CarpetXGPU", "finitediffx_derivsinline.hxx", {
  "#include <loop_device.hxx>",
  "",
  "#include <array>",
  "#include <cmath>",
  "",
  "#include <cformx.hxx>",
  "",

  "namespace FiniteDiffX {",
  "using namespace Loop;",
  "",

  (****************************************)
  (* First-order Finite Difference Scheme *)
  (****************************************)

  (**
   * The layout is a template argument, so that the stencil applies to a grid
   * function through its GF3D2layout and to a stored derivative through the
   * GF3D5layout of the temporaries (finitediffx_derivsGF3D5.hxx).
   *)

  Table[
    {
      "template <int DI, typename T, typename Layout>",
      "CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T",
      "fd_1_o" <> ToString[aOrd]
               <> "(const Layout &layout, const T *gf, "
               <> "int i, int j, int k, const std::array<T, 3> &invDx) {",
      Indexes3D[aOrd, 1, "DI"],
      "  return",
      FDExpression[aOrd, 1, "invDx"],
      "}",
      ""
    },
    {aOrd, 2, 8, 2}
  ],

  (*****************************************)
  (* Second-order Finite Difference Scheme *)
  (*****************************************)

  Table[
    {
      "template <int DI, int DJ, typename T>",
      "CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T",
      "fd_2_o" <> ToString[aOrd]
               <> "(const GF3D2layout &layout, const T *gf, "
               <> "int i, int j, int k, const std::array<T, 3> &invDx) {",
      "  if constexpr (DI == DJ) {",
      Indexes3D[aOrd, 2, "DI"],
      "    return",
      FDExpression[aOrd, 2, "invDx"],
      "  } else {",
      Indexes3DMix2nd[aOrd, "DI", "DJ"],
      "    return",
      FDExpressionMix2nd[aOrd, "invDx"],
      "  }",
      "}",
      ""
    },
    {aOrd, 2, 8, 2}
  ],

  (*********************************************)
  (* The accuracy order as a template argument *)
  (*********************************************)
  (**
   * fd_1st<ORD, DI> and fd_2nd<ORD, DI, DJ> forward to fd_1_oN and fd_2_oN
   * above, so a caller which holds the order as a template argument names
   * one function for all four orders. An order with no stencil does not
   * compile. fd_1st takes any layout, as fd_1_oN does; fd_2nd takes the
   * GF3D2layout that fd_2_oN takes.
   *)

  "template <int ORD, int DI, typename T, typename Layout>",
  "CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T",
  "fd_1st(const Layout &layout, const T *gf, "
    <> "int i, int j, int k, const std::array<T, 3> &invDx) {",
  "  static_assert(ORD == 2 || ORD == 4 || ORD == 6 || ORD == 8,",
  "                \"unsupported finite-difference order\");",
  "  if constexpr (ORD == 2) {",
  "    return fd_1_o2<DI>(layout, gf, i, j, k, invDx);",
  "  } else if constexpr (ORD == 4) {",
  "    return fd_1_o4<DI>(layout, gf, i, j, k, invDx);",
  "  } else if constexpr (ORD == 6) {",
  "    return fd_1_o6<DI>(layout, gf, i, j, k, invDx);",
  "  } else {",
  "    return fd_1_o8<DI>(layout, gf, i, j, k, invDx);",
  "  }",
  "}",
  "",

  "template <int ORD, int DI, int DJ, typename T>",
  "CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T",
  "fd_2nd(const GF3D2layout &layout, const T *gf, "
    <> "int i, int j, int k, const std::array<T, 3> &invDx) {",
  "  static_assert(ORD == 2 || ORD == 4 || ORD == 6 || ORD == 8,",
  "                \"unsupported finite-difference order\");",
  "  if constexpr (ORD == 2) {",
  "    return fd_2_o2<DI, DJ>(layout, gf, i, j, k, invDx);",
  "  } else if constexpr (ORD == 4) {",
  "    return fd_2_o4<DI, DJ>(layout, gf, i, j, k, invDx);",
  "  } else if constexpr (ORD == 6) {",
  "    return fd_2_o6<DI, DJ>(layout, gf, i, j, k, invDx);",
  "  } else {",
  "    return fd_2_o8<DI, DJ>(layout, gf, i, j, k, invDx);",
  "  }",
  "}",
  "",

  (********************************************)
  (* Finite Difference Scheme for Dissipation *)
  (********************************************)

  Table[
    {
      "template <int DI, typename T>",
      "CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T",
      "diss_" <> ToString[aOrd] <>"_o" <> ToString[aOrd]
              <> "(const GF3D2layout &layout, const T *gf, "
              <> "int i, int j, int k, const std::array<T, 3> &invDx) {",
      Indexes3D[aOrd, aOrd, "DI"],
      "  return",
      FDExpression[{ForDissipation -> True}, aOrd, aOrd, "invDx"],
      "}",
      ""
    },
    {aOrd, 4, 10, 2}
  ],

  "} // namespace FiniteDiffX"
}];
