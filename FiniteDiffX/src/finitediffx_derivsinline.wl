(* ::Package:: *)

(* finitediffx_derivsinline.wl *)

(* (c) Liwei Ji, 02/2025 *)

(******************)
(* Configurations *)
(******************)

Needs["xAct`xCoba`", FileNameJoin[{Environment["GENERATO"], "src/Generato.wl"}]]

SetVerbose[False];

SetPrintDate[False];

<<wl/stencil_points.wl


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
  Join[
    {"  constexpr int D = " <> strDir <> " - 1;"},
    Table[
      "  const int " <> ToString[GetGFIndexName[index]] <>
        If[index == 0,
          " = layout.linear(i, j, k);"
          ,
          " = layout.linear("
            <> "i + (D == 0 ? " <> ToString[index] <> " : 0), "
            <> "j + (D == 1 ? " <> ToString[index] <> " : 0), "
            <> "k + (D == 2 ? " <> ToString[index] <> " : 0));"
        ]
      ,
      {index, StencilPoints[accuracyOrd, fdOrd]}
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

(* Lines of the FD expression. With OfValues the expression is of the values
   at the stencil points, named as the indexes are, and of the inverse grid
   spacing strIdx: the body of the line form of the stencil. *)

Options[FDExpression] := {ForDissipation -> False, OfValues -> False};

FDExpression[OptionsPattern[],
             accuracyOrd_?IntegerQ, fdOrd_?IntegerQ, strIdx_?StringQ] :=
  Module[{stencils, solution, buf, rule, fordiss, ofvalues},
    {fordiss, ofvalues} = OptionValue[{ForDissipation, OfValues}];
    (* Rules for string replacements *)
    rule = {
      "invdx" -> If[ofvalues, strIdx, strIdx <> "[D]"],
      "Power(" -> "CFormX::Power(",
      If[ofvalues, "gf[" ~~ name : (WordCharacter..) ~~ "]" :> name, Nothing]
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

(* The arguments of the line form of a stencil *)

LineParameters[accuracyOrd_?IntegerQ, fdOrd_?IntegerQ] :=
  StringRiffle[
    Append[
      "const T " <> ToString[GetGFIndexName[#]]& /@
        StencilPoints[accuracyOrd, fdOrd],
      "const T invdx"
    ], ", "];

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

  (**
   * fd_1_oN_line is the stencil of fd_1_oN as a function of the values at
   * its points along a line, in ascending order, and of the inverse grid
   * spacing. A kernel which shares points between stencils loads each point
   * once and calls the line forms (calc_derivs1st_diss in
   * finitediffx_derivsGF3D5.hxx).
   *
   * The two forms are written from one FDExpression, so they have the same
   * weights. fd_1_oN does not call its line form: when it did, the device
   * compiler gave every kernel which calls fd_1_oN other code.
   *)

  Table[
    {
      "template <typename T>",
      "CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T",
      FDLineName[1, aOrd] <> "(" <> LineParameters[aOrd, 1] <> ") {",
      "  return",
      FDExpression[{OfValues -> True}, aOrd, 1, "invdx"],
      "}",
      "",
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

  (* fd_2_oN_line is the line form of fd_2_oN<D, D>, the second derivative
     along one line, as fd_1_oN_line is of fd_1_oN; fd_2_oN does not call it
     either. The mixed derivatives have no line form. *)

  Table[
    {
      "template <typename T>",
      "CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T",
      FDLineName[2, aOrd] <> "(" <> LineParameters[aOrd, 2] <> ") {",
      "  return",
      FDExpression[{OfValues -> True}, aOrd, 2, "invdx"],
      "}",
      ""
    },
    {aOrd, 2, 8, 2}
  ],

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
   * compile.
   *)

  "template <int ORD, int DI, typename T>",
  "CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T",
  "fd_1st(const GF3D2layout &layout, const T *gf, "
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

  (* diss_N_oN_line is the line form of diss_N_oN, as fd_1_oN_line is of
     fd_1_oN, and for the same reason diss_N_oN does not call it *)

  Table[
    {
      "template <typename T>",
      "CCTK_DEVICE CCTK_HOST CCTK_ATTRIBUTE_ALWAYS_INLINE inline T",
      DissLineName[aOrd] <> "(" <> LineParameters[aOrd, aOrd] <> ") {",
      "  return",
      FDExpression[{ForDissipation -> True, OfValues -> True},
                   aOrd, aOrd, "invdx"],
      "}",
      "",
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
