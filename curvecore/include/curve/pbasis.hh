// The blending functions of the curve kinds, as plain functions of numbers.
//
// The proximity ("P") functions are those of the reference applet (I. Kovacs,
// https://math.bme.hu/~kovacsi/cagd-applets/, file js/JSCAGD/MeanBase.js),
// ported line by line: evalPBezierNonUniformMultidegree and
// evalPBsplineNonUniformHigherDegree, which are what its "P-Bezier" and
// "P-Bspline" curves are evaluated with.  The idea (Kovacs & Varady,
// "P-curves and surfaces", CAD 2017; "P-Bezier and P-Bspline curves",
// CAGD 2018): with footpoints u_i and "distances"
//
//     r_i(t) = sqrt((t - u_i)^2 + d * f_i(t)),
//
// the second divided differences of the r_i are blending functions.  With
// f_i = 0 they are the hat functions — the curve is its control polygon —
// and the f_i ("weighting functions") are chosen so that with d = 1 they are
// the Bernstein polynomials, or the B-splines.  The proximity d moves the
// curve between the two.
#pragma once

#include <vector>

namespace curve {

/// The n + 1 Bernstein polynomials of degree n at u.
std::vector<double> bernstein(int n, double u);

/// All B-splines N_0 .. N_{count-1} of degree p over `knots` (count + p + 1
/// of them, non-decreasing) at u, for any u from the first knot to the last
/// (outside: all zero).  The last knot belongs to the last non-empty span.
std::vector<double> bsplines(const std::vector<double>& knots, int p, double u);

struct ProximityBasis {
  std::vector<double> basis;      ///< one function per footpoint; they sum to 1
  std::vector<double> weighting;  ///< f_i(t), one per footpoint
};

/// P-Bezier: `footpoints` (two or more, increasing from 0 to 1), proximity d,
/// over the Bernstein polynomials of degree baseCount - 1 >= 1.
ProximityBasis proximityBezier(double t, const std::vector<double>& footpoints, double d, int baseCount);

/// P-B-spline: over the `baseCount` B-splines of degree p on the clamped
/// knots `knots` (baseCount + p + 1 of them, with distinct Greville abscissae).
ProximityBasis proximityBSpline(double t, const std::vector<double>& footpoints, double d, int p,
                                const std::vector<double>& knots, int baseCount);

}  // namespace curve
