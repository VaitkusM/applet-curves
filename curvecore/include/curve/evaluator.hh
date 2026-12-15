// Evaluation of a Model: points, blending functions, frames, Bezier segments.
#pragma once

#include <curve/model.hh>

#include <af/geom/spline.hh>

#include <Eigen/Dense>

#include <optional>
#include <string>
#include <vector>

namespace curve {

/// The Frenet frame and the curvature at a point of the curve.
struct Frame {
  af::Vec3 point = af::Vec3::Zero();
  af::Vec3 derivative = af::Vec3::Zero();  ///< with respect to t
  af::Vec3 tangent = af::Vec3::Zero();     ///< unit; zero where the derivative vanishes
  /// Unit, towards the centre of curvature; zero where the curve is straight.
  af::Vec3 normal = af::Vec3::Zero();
  af::Vec3 binormal = af::Vec3::Zero();    ///< tangent x normal
  double curvature = 0;                    ///< >= 0
  /// The curvature with the sign of the turn seen from +z (positive: to the
  /// left).  What a curve in the xy plane is drawn with: `side`, the unit
  /// normal to the right of the tangent in that plane, carries the curvature
  /// comb, and the centre of the osculating circle is at
  /// point - side / signedCurvature.
  double signedCurvature = 0;
  af::Vec3 side = af::Vec3::Zero();
};

/// One polynomial (or rational) piece of a curve in Bezier form.
struct BezierSegment {
  double from = 0, to = 1;        ///< the piece of t in [0, 1] it covers
  std::vector<af::Vec3> points;   ///< degree + 1 control points
  std::vector<double> weights;    ///< of a rational piece; else empty
};

/// A place where two pieces of a chamfered polygon meet (Type::Chamfer), and
/// the curvature of the curve on either side of it.
struct Joint {
  double t = 0;       ///< where, in [0, 1]
  double before = 0;  ///< the curvature at the end of the piece that arrives (>= 0)
  double after = 0;   ///< ... and at the start of the piece that leaves
};

/// A Model made ready to be evaluated.  It keeps a copy of what it needs:
/// the model may change or go away afterwards.
class Evaluator {
public:
  /// Throws af::Error if the model cannot be evaluated: check() says why, or
  /// the points cannot be interpolated with the knots chosen (the message
  /// says which rule failed).
  explicit Evaluator(const Model& model);

  const Model& model() const { return model_; }

  /// The blending functions at t in [0, 1], one per point: the curve is
  /// sum_i basis(t)[i] * P_i.  (Of an interpolating curve these are its
  /// cardinal functions; of a rational one the rational functions.)
  std::vector<double> basis(double t) const;
  af::Vec3 point(double t) const;
  /// The curve as a polygon: `count` >= 2 points at equal steps of t.
  std::vector<af::Vec3> sample(int count) const;

  /// The frame at t.  Exact for the kinds that are B-spline curves inside;
  /// by central differences (step 1e-4, as the reference applet) for the
  /// proximity curves and Catmull-Rom splines.
  Frame frame(double t) const;

  /// PBezier, PBSpline: the weighting functions f_i(t) of the footpoints
  /// (see curve/pbasis.hh); empty for the other kinds.
  std::vector<double> weighting(double t) const;

  /// What the blending functions are plotted over.  For a B-spline kind
  /// that is the whole knot vector, [0, 1], of which the curve uses
  /// [domainLow(), domainHigh()] — all of it unless the knots are not
  /// clamped; for the other kinds it is t itself.
  double domainLow() const { return low_; }
  double domainHigh() const { return high_; }
  /// The blending functions over that axis: at x in [0, 1].  Inside the
  /// domain these are basis() at the t that x belongs to; outside it (not
  /// clamped knots) the B-splines as they are, which do not sum to 1 there.
  std::vector<double> plotBasis(double x) const;
  /// t in [0, 1] -> the position on that axis, and back (clamped to [0, 1]).
  double plotPosition(double t) const { return low_ + t * (high_ - low_); }
  double parameterAt(double x) const;

  /// Interpolating, CatmullRom: the parameters of the points, increasing
  /// from 0 to 1.  Empty for the other kinds.
  const std::vector<double>& parameters() const { return parameters_; }

  /// The parameters marked on the curve ("knots / footpoints on the curve"),
  /// in t: the knots within the domain (B-spline kinds, and the knots of an
  /// interpolating spline), the footpoints (proximity kinds), i / n (Bezier
  /// kinds), the parameters of the points (CatmullRom).
  std::vector<double> marks() const;
  /// Whether marks() are footpoints rather than knots (they are drawn in
  /// another colour).
  bool marksAreFootpoints() const { return isProximity(model_.type) && !(model_.type == Type::PBSpline && model_.editKnots); }

  /// The B-spline curve this curve is, if it is one: Bezier, BSpline,
  /// RationalBezier, Nurbs, and Interpolating (whose control points are
  /// computed from the points), and Chamfer (a cubic with double knots).  Its parameter runs over its own domain;
  /// t in [0, 1] maps onto that linearly.
  const std::optional<af::NurbsCurve>& spline() const { return spline_; }

  /// Chamfer: the joints of the pieces, one per inner point of the polygon,
  /// in order; empty for the other kinds.  The curvatures are computed from
  /// the Bezier points of the two pieces, not by evaluating the curve.
  ///
  /// Why they can be equal.  Let the two edges at a corner be A and B, d_A
  /// and d_B what the corner cuts off them, m_A and m_B what is left of
  /// them between their marked points, c the length of the chamfer, and
  /// alpha_A, alpha_B its angles with the edges.  The end curvature of a
  /// cubic Bezier curve follows from its first three points:
  ///     kappa_A = (2/3) m_A sin(alpha_A) / (c/2)^2.
  /// In the triangle of the corner and its chamfer, d_A sin(alpha_A) =
  /// d_B sin(alpha_B): both are its height over the chamfer.  So
  ///     kappa_A / kappa_B = (m_A / d_A) / (m_B / d_B),
  /// which is 1 for every polygon if all the cuts are the same part of
  /// their edges (m / d = (1 - 2f) / f; OffsetRule::Proportional), and
  /// m_A / m_B if the two cuts of a corner are equally long
  /// (OffsetRule::Equal).
  std::vector<Joint> joints() const;

  /// The pieces of the curve in Bezier form, in order.  Empty for the
  /// proximity kinds, which are not piecewise polynomial.
  std::vector<BezierSegment> bezierSegments() const;

  /// Interpolating: the degree actually used (2k - 1 unless there are too
  /// few points for it) — and CatmullRom likewise (2k + 1).  The degree of
  /// the pieces of any other piecewise polynomial kind; 0 for proximity kinds.
  int pieceDegree() const { return pieceDegree_; }

private:
  void prepareInterpolating();
  void prepareCatmullRom();
  void prepareChamfer();
  std::vector<double> catmullRomBasis(double t) const;
  std::vector<double> splineBasis(double u) const;  // of spline_, at its own parameter

  Model model_;
  double low_ = 0, high_ = 1;
  int pieceDegree_ = 0;
  std::vector<double> parameters_;
  std::optional<af::NurbsCurve> spline_;
  // Interpolating, Chamfer: the control points of spline_ are cardinal_ * points.
  Eigen::MatrixXd cardinal_;
  // CatmullRom: k as used, and the parameters continued past both ends.
  int order_ = 0;
  std::vector<double> extended_;  // extended_[i + order_] = parameter of point i
};

/// The parameters of `points` for an interpolating curve: increasing from 0
/// to 1, at least kMinSpacing apart (so that coincident points do not share
/// a parameter).  Two or more points.
std::vector<double> parameterize(const std::vector<af::Vec3>& points, Parameterization how);

}  // namespace curve
