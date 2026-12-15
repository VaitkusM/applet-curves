// The text format of curves: that of the reference applet ("Save curve"),
// extended for the kinds it does not have.
//
// One item per line, a keyword and its values separated by spaces:
//
//   TYPE <kind>      Bézier | B-spline | P-Bezier | P-Bspline (the reference's
//                    names), Rational-Bezier | NURBS | Interpolating-spline |
//                    Catmull-Rom | Chamfer.  "Bezier" is read as "Bézier".
//   P <p>            the degree of a B-spline kind
//   D <d>            the proximity
//   PD <m>           P kinds: the degree of the basis they start from (baseCount - 1)
//   KNOT <u>         one knot per line; for P-Bezier, one footpoint per line
//   PKNOT <u>        P-Bspline: one footpoint per line
//   CLAMPED 0|1      B-spline, NURBS: whether the knots are clamped (default 1)
//   K <k>            Interpolating-spline, Catmull-Rom: the order k
//   PARAM <how>      uniform | chordal | centripetal
//   KNOTS <policy>   natural | averaging | not-a-knot | uniform
//   ENDS <rule>      shifted | reflected
//   OFFSET <f>       Chamfer: the offset
//   OFFSETS <rule>   Chamfer: proportional | equal
//   CP <x> <y> <z> [<w>]   one point per line, with its weight if it has one
//
// Lines with other keywords, and empty ones, are ignored.
#pragma once

#include <curve/model.hh>

#include <string>
#include <string_view>

namespace curve {

/// The name of a kind in files (also what scripts use).
const char* typeName(Type type);

std::string write(const Model& model);

/// Throws af::Error if the text is not a curve: no or an unknown TYPE, fewer
/// than two points, numbers that cannot be read or are not finite, a degree
/// or knots that do not fit the points.
Model read(std::string_view text);

}  // namespace curve
