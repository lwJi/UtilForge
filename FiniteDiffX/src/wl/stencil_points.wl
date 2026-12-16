(* ::Package:: *)

(* stencil_points.wl *)

(**
 * The points of a centred line stencil, for the script which writes a
 * stencil as a function of the values at its points
 * (finitediffx_derivsinline.wl) and the script which calls one with values
 * it has loaded (finitediffx_derivsGF3D5.wl). Both take the points, and so
 * the order of the arguments, from here.
 *)

(* The offsets along the line whose coefficient is not zero, in ascending
   order. The stencil points and their coefficients are those of
   Generato`Stencil`. *)

StencilPoints[accuracyOrd_?IntegerQ, fdOrd_?IntegerQ] :=
  Module[{stencils, solution},
    stencils = GetCenteringStencils[accuracyOrd];
    solution = GetFiniteDifferenceCoefficients[stencils, fdOrd];
    Select[stencils, (Subscript[StencilCoefficient, #] /. solution) != 0&]
  ];

(* The name of the line form of a stencil: the function of the values at
   StencilPoints, in that order, followed by the inverse grid spacing *)

FDLineName[fdOrd_?IntegerQ, accuracyOrd_?IntegerQ] :=
  "fd_" <> ToString[fdOrd] <> "_o" <> ToString[accuracyOrd] <> "_line";

DissLineName[accuracyOrd_?IntegerQ] :=
  "diss_" <> ToString[accuracyOrd] <> "_o" <> ToString[accuracyOrd] <> "_line";
