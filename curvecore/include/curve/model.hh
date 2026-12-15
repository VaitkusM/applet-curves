// The curve the applet shows, and what can be done to it.
//
// One Model describes a curve of any of the nine kinds.  It is plain data:
// the points the user drags, and the numbers each kind needs.  The functions
// below change it the way the interface does — they keep it consistent, so
// that every Model they produce can be evaluated (curve/evaluator.hh).
//
// Conventions.  A curve has n + 1 points P_0 .. P_n (n >= 1) and is drawn
// over the parameter t in [0, 1].  Knot vectors and footpoints are kept in
// [0, 1] as well.  Points are in 3D; a curve in the plane has z = 0.
//
// The kinds Bezier, BSpline, PBezier and PBSpline follow the "Curves" applet
// of I. Kovacs (https://math.bme.hu/~kovacsi/cagd-applets/), including the
// formulas of its proximity curves (P-Bezier and P-B-spline: curves between
// the Bezier or B-spline curve and the control polygon, by a "proximity"
// d in [0, 1]); see curve/pbasis.hh.
#pragma once

#include <af/geom/types.hh>

#include <string>
#include <vector>

namespace curve {

enum class Type {
  Bezier,          ///< degree n
  BSpline,         ///< degree `degree`, knots `knots`
  PBezier,         ///< proximity curve over the Bernstein basis
  PBSpline,        ///< proximity curve over a B-spline basis
  RationalBezier,  ///< Bezier with `weights`
  Nurbs,           ///< B-spline with `weights`
  Interpolating,   ///< spline of degree 2k - 1 through the points, C^(2k-2)
  CatmullRom,      ///< Catmull-Rom spline of degree 2k + 1 through the points, C^k
  Chamfer,         ///< C^1 cubic pieces, one per edge of the polygon, between its cut corners
};
inline constexpr int kTypes = 9;

/// How the points of an interpolating curve get their parameters.
enum class Parameterization {
  Uniform,      ///< equally spaced
  Chordal,      ///< by the distances of the points
  Centripetal,  ///< by the square roots of the distances
};

/// Where an interpolating spline has its knots (Type::Interpolating).
enum class KnotPolicy {
  Natural,    ///< at the parameters of the points; derivatives k .. 2k-2 vanish at both ends
  Averaging,  ///< each the mean of 2k-1 consecutive parameters (de Boor; The NURBS Book, eq. 9.8)
  NotAKnot,   ///< at the parameters of the points, but for the k-1 next to each end
  Uniform,    ///< equally spaced, whatever the parameters
};

/// What a Catmull-Rom spline does where its points run out (Type::CatmullRom).
enum class EndRule {
  Shifted,    ///< the polynomials near an end all use the first (last) k+2 points
  Reflected,  ///< the points are continued past the end by reflection in the end point
};

/// How much of its two edges a corner of a chamfered polygon cuts off
/// (Type::Chamfer).  The points are V_0 .. V_n, edge e runs from V_e to
/// V_e+1, and f is Model::chamferOffset.
enum class OffsetRule {
  Proportional,  ///< the part f of each edge
  Equal,         ///< the same length of both: f times the shorter of the two edges
};

inline constexpr int kMaxDegree = 10;        ///< of B-spline kinds
inline constexpr int kMaxBezierDegree = 20;  ///< of Bezier kinds: at most this + 1 points
inline constexpr int kMaxPoints = 200;       ///< of any curve
inline constexpr int kMaxSplineOrder = 4;    ///< k of Type::Interpolating: up to degree 7
inline constexpr int kMaxCatmullRomOrder = 3;  ///< k of Type::CatmullRom: up to degree 7
/// The offset f of Type::Chamfer stays within these: the two cuts of an edge
/// (at most 2f of it together) leave a part of it between them.
inline constexpr double kMinChamferOffset = 0.01, kMaxChamferOffset = 0.49;
/// Knots and footpoints that can be moved stay this far from their
/// neighbours, so that none of the formulas divides by zero.
inline constexpr double kMinSpacing = 1e-6;

struct Model {
  Type type = Type::BSpline;
  std::vector<af::Vec3> points;  ///< the control points, or the points interpolated

  /// One positive weight per point (the rational kinds use them; the others
  /// keep them along, so that they survive a change of kind).
  std::vector<double> weights;

  /// BSpline, Nurbs, PBSpline: the degree p, 1 <= p <= n.
  int degree = 3;
  /// BSpline, Nurbs: n + p + 2 non-decreasing knots from 0 to 1.  `clamped`:
  /// the first and last have multiplicity p + 1, so the curve starts and
  /// ends at its first and last control point; otherwise the curve is
  /// defined over [knots[p], knots[n+1]] only, to which t in [0, 1] is mapped.
  /// PBSpline: the clamped knots of the B-spline basis it starts from, which
  /// has `baseCount` functions (knots.size() == baseCount + p + 1).
  std::vector<double> knots;
  bool clamped = true;

  /// PBezier, PBSpline: the proximity d in [0, 1] and the footpoints — one
  /// parameter per point, increasing from 0 to 1, where the point "acts".
  double proximity = 0.5;
  std::vector<double> footpoints;
  /// PBezier, PBSpline: the number of functions of the basis the curve starts
  /// from (Bernstein polynomials of degree baseCount - 1, or B-splines).  It
  /// is n + 1 until a point is inserted, which adds a footpoint only.
  int baseCount = 0;
  /// PBSpline: the knots are what is edited, and the footpoints follow them
  /// (as their Greville abscissae); otherwise the footpoints are edited.
  bool editKnots = false;

  /// Interpolating: k, for degree 2k - 1.
  int splineOrder = 2;
  KnotPolicy knotPolicy = KnotPolicy::Natural;
  /// CatmullRom: k, for degree 2k + 1 (0: the polygon).
  int catmullRomOrder = 1;
  EndRule endRule = EndRule::Shifted;
  /// Interpolating, CatmullRom.
  Parameterization parameterization = Parameterization::Centripetal;

  /// Chamfer: the offset f and what it is a part of.  On every edge two
  /// points are marked, one near each end; a corner is cut by the line
  /// between the marked points next to it (its chamfer), and the curve
  /// passes through the middle of that line, along it.  The piece of an edge
  /// is the cubic Bezier curve with the points: middle of the chamfer,
  /// marked point, marked point, middle of the chamfer.  (At the two ends of
  /// the polygon there is nothing to cut: the curve starts and ends there,
  /// and the marked point is at the part f of the edge.)  The pieces join
  /// with a common first derivative, whatever the offsets.  With
  /// Proportional offsets the curvature is continuous as well — see
  /// Evaluator::joints() — and f = 1/3 gives the pieces of the uniform cubic
  /// B-spline curve of the polygon.
  double chamferOffset = 1.0 / 3;  // proportional offsets: the uniform cubic B-spline curve
  OffsetRule offsetRule = OffsetRule::Proportional;

  int n() const { return int(points.size()) - 1; }
};

/// The curve the applet starts with: seven points in the plane, a cubic B-spline.
Model defaultModel();

/// What is wrong with a model, or nothing ("") if it can be evaluated.
std::string check(const Model& model);

/// Whether the kind has a degree p and knots (BSpline, Nurbs, PBSpline).
bool hasKnots(Type type);
/// Whether the kind is a proximity curve (PBezier, PBSpline).
bool isProximity(Type type);
/// Whether the kind uses the weights (RationalBezier, Nurbs).
bool isRational(Type type);
/// Whether the curve passes through its points (Interpolating, CatmullRom).
bool isInterpolating(Type type);
/// Whether the degree is the number of points less one (Bezier, RationalBezier).
bool isBezier(Type type);

/// n + p + 2 knots from 0 to 1 for n + 1 control points of degree p (reduced
/// to n if it is larger): equally spaced interior knots between ends of
/// multiplicity p + 1 (`clamped`), or all knots equally spaced.
std::vector<double> uniformKnots(int n, int p, bool clamped = true);

/// The Greville abscissae of the `count` B-splines of degree p over `knots`:
/// the means of p consecutive knots.
std::vector<double> greville(const std::vector<double>& knots, int p, int count);

/// Shows the same points as another kind of curve.  What the new kind needs
/// is set up as the reference applet does: a degree within range; knots that
/// fit the points (those there are, if they fit; else uniform ones);
/// footpoints at equal distances (PBezier) or at the Greville abscissae
/// (PBSpline).
void setType(Model& model, Type type);

/// BSpline, Nurbs, PBSpline: another degree p (kept within 1 .. min(n,
/// kMaxDegree)), with uniform knots — and footpoints at their Greville
/// abscissae.  Returns whether anything changed.
bool setDegree(Model& model, int p);

/// BSpline, Nurbs: uniform knots of the other sort.  Returns whether anything changed.
bool setClamped(Model& model, bool clamped);

/// Bezier, RationalBezier: the same curve with a degree higher by one
/// (a point more).  False, changing nothing, at kMaxBezierDegree.
bool elevateDegree(Model& model);
/// Bezier, RationalBezier: a curve of a degree lower by one that starts and
/// ends as this one does (the reduction of the reference applet: the points
/// are computed from both ends; the curve changes unless it was elevated).
/// False, changing nothing, for degree 1.
bool reduceDegree(Model& model);

/// A point more, at parameter t in [0, 1].  Returns its index, or -1 if
/// there is none to add there (then nothing has changed):
///  - BSpline, Nurbs: the knot is inserted (the curve stays as it is) unless
///    it already has multiplicity p or lies outside the open domain;
///  - PBezier, PBSpline: a footpoint at t, with a control point between its
///    neighbours in the same ratio (the curve changes), unless t is a
///    footpoint already;
///  - Chamfer: a point of the polygon, on the edge whose piece t is in and
///    as far along it as t is along the piece (the curve changes);
///  - Interpolating, CatmullRom: the point `at` — the point of the curve at
///    t — after the last point whose parameter is below t; `parameters` are
///    the parameters of the points (Evaluator::parameters());
///  - Bezier, RationalBezier: none (use elevateDegree).
int insertPoint(Model& model, double t, const af::Vec3& at = af::Vec3::Zero(),
                const std::vector<double>& parameters = {});

/// Moves knot `index` to `value`, as far as its neighbours let it
/// (kMinSpacing apart; a clamped end knot does not move, neither do the
/// first and the last).  PBSpline: the footpoints follow.  Returns the value
/// the knot has got.  Throws af::Error for an index out of range or a kind
/// without knots.
double moveKnot(Model& model, int index, double value);
/// Moves footpoint `index` likewise (the first and last stay at 0 and 1).
double moveFootpoint(Model& model, int index, double value);

/// Sets the weight of point `index` (kept within [1e-3, 1e3]).
void setWeight(Model& model, int index, double weight);

/// Replaces the points, keeping the kind: weights are reset to 1, and knots
/// and footpoints are set up anew if the number of points changed.  Throws
/// af::Error for fewer than 2 or more than kMaxPoints points (kMaxBezierDegree
/// + 1 for the Bezier kinds), or coordinates that are not finite.
void setPoints(Model& model, std::vector<af::Vec3> points);

}  // namespace curve
