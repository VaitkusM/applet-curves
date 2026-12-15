#include <curve/evaluator.hh>

#include <curve/pbasis.hh>

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace curve {
namespace {

constexpr double kPi = 3.14159265358979323846;

// Clamped knots for `count` functions of degree p with the given interior knots.
std::vector<double> clampedKnots(int p, const std::vector<double>& interior) {
  std::vector<double> knots(std::size_t(p) + 1, 0.0);
  knots.insert(knots.end(), interior.begin(), interior.end());
  knots.insert(knots.end(), std::size_t(p) + 1, 1.0);
  return knots;
}

// B-splines of degree p over the knots `t` (p + 2 of them), at u: one
// function, by the recursion of Cox and de Boor.  The knots increase strictly.
double bspline(const double* t, int p, double u) {
  if (p == 0) return u >= t[0] && u < t[1] ? 1.0 : 0.0;
  return (u - t[0]) / (t[p] - t[0]) * bspline(t, p - 1, u) +
         (t[p + 1] - u) / (t[p + 1] - t[1]) * bspline(t + 1, p - 1, u);
}

// The Bernstein polynomials of degree q at q + 1 nodes of [0, 1], inverted:
// what turns the values of a polynomial at those nodes into its Bezier points.
struct BezierFit {
  std::vector<double> nodes;
  Eigen::MatrixXd inverse;
};
BezierFit bezierFit(int q) {
  BezierFit fit;
  Eigen::MatrixXd A(q + 1, q + 1);
  for (int i = 0; i <= q; ++i) {
    // Chebyshev points of the second kind, ends included: they keep the
    // system well conditioned.
    const double s = q == 0 ? 0.5 : 0.5 - 0.5 * std::cos(kPi * i / q);
    fit.nodes.push_back(i == 0 && q > 0 ? 0.0 : i == q && q > 0 ? 1.0 : s);
    const std::vector<double> B = bernstein(q, fit.nodes.back());
    for (int j = 0; j <= q; ++j) A(i, j) = B[std::size_t(j)];
  }
  fit.inverse = A.inverse();
  return fit;
}

}  // namespace

std::vector<double> parameterize(const std::vector<af::Vec3>& points, Parameterization how) {
  const std::size_t count = points.size();
  std::vector<double> t(count, 0.0);
  for (std::size_t i = 1; i < count; ++i) {
    const double distance = (points[i] - points[i - 1]).norm();
    const double step = how == Parameterization::Uniform ? 1.0
                        : how == Parameterization::Chordal ? distance
                        : std::sqrt(distance);
    t[i] = t[i - 1] + (std::isfinite(step) ? step : 0.0);
  }
  // Coincident points all round (or a single span): equal steps.
  if (!(t.back() > 0)) {
    for (std::size_t i = 0; i < count; ++i) t[i] = double(i);
  }
  const double total = t.back();
  for (double& value : t) value /= total;
  // Points that coincide must not share a parameter: every step is at least
  // kMinSpacing, and what that adds is taken evenly from the whole.
  bool pushed = false;
  for (std::size_t i = 1; i < count; ++i) {
    if (t[i] - t[i - 1] < kMinSpacing) {
      t[i] = t[i - 1] + kMinSpacing;
      pushed = true;
    }
  }
  if (pushed) {
    const double end = t.back();
    for (double& value : t) value /= end;
  }
  t.front() = 0;
  t.back() = 1;
  return t;
}

Evaluator::Evaluator(const Model& model) : model_(model) {
  if (const std::string problem = check(model_); !problem.empty()) throw af::Error(problem);
  const int n = model_.n();
  switch (model_.type) {
    case Type::Bezier:
    case Type::RationalBezier: {
      af::NurbsCurve curve;
      curve.basis = af::BSplineBasis::bezier(n);
      curve.points = model_.points;
      if (model_.type == Type::RationalBezier) curve.weights = model_.weights;
      spline_ = std::move(curve);
      pieceDegree_ = n;
      break;
    }
    case Type::BSpline:
    case Type::Nurbs: {
      af::NurbsCurve curve;
      curve.basis.degree = model_.degree;
      curve.basis.knots = model_.knots;
      curve.points = model_.points;
      if (model_.type == Type::Nurbs) curve.weights = model_.weights;
      low_ = curve.basis.lo();
      high_ = curve.basis.hi();
      spline_ = std::move(curve);
      pieceDegree_ = model_.degree;
      break;
    }
    case Type::PBezier:
    case Type::PBSpline:
      break;
    case Type::Interpolating:
      prepareInterpolating();
      break;
    case Type::CatmullRom:
      prepareCatmullRom();
      break;
    case Type::Chamfer:
      prepareChamfer();
      break;
  }
}

void Evaluator::prepareInterpolating() {
  const int n = model_.n();
  parameters_ = parameterize(model_.points, model_.parameterization);
  const std::vector<double>& t = parameters_;
  const KnotPolicy policy = model_.knotPolicy;

  // The degree and the knots.
  int k = model_.splineOrder, p = 0;
  std::vector<double> interior;
  if (policy == KnotPolicy::Natural) {
    // A natural spline of degree 2k - 1 needs k points to be determined.
    k = std::min(k, n + 1);
    p = 2 * k - 1;
    interior.assign(t.begin() + 1, t.end() - 1);
  } else {
    // With fewer than p + 1 points there is no room for a knot: the curve
    // is the polynomial of degree n through the points.
    p = std::min(2 * k - 1, n);
    for (int j = 1; j <= n - p; ++j) {
      switch (policy) {
        case KnotPolicy::Averaging: {
          double sum = 0;
          for (int i = j; i < j + p; ++i) sum += t[std::size_t(i)];
          interior.push_back(sum / p);
          break;
        }
        case KnotPolicy::NotAKnot:
          // (p is odd here, since n > p = 2k - 1: the knots are the
          // parameters but for the k - 1 next to each end.)
          interior.push_back(t[std::size_t(j + (p - 1) / 2)]);
          break;
        default:
          interior.push_back(double(j) / (n - p + 1));
          break;
      }
    }
  }
  af::NurbsCurve curve;
  curve.basis.degree = p;
  curve.basis.knots = clampedKnots(p, interior);
  const int count = curve.basis.count();

  // The conditions: the curve passes through the points, and — natural
  // ends — its derivatives of order k .. 2k - 2 vanish at both ends.
  Eigen::MatrixXd A = Eigen::MatrixXd::Zero(count, count), N;
  for (int i = 0; i <= n; ++i) {
    const int span = curve.basis.eval(t[std::size_t(i)], 0, N);
    for (int j = 0; j <= p; ++j) A(i, span - p + j) = N(0, j);
  }
  int row = n + 1;
  if (policy == KnotPolicy::Natural) {
    for (const double end : {0.0, 1.0}) {
      const int span = curve.basis.eval(end, 2 * k - 2, N);
      for (int order = k; order <= 2 * k - 2; ++order, ++row) {
        // (Scaled to the size of the other rows: a derivative of order m is
        // of the order of count^m.)
        const double scale = std::pow(double(std::max(count, 2)), -order);
        for (int j = 0; j <= p; ++j) A(row, span - p + j) = N(order, j) * scale;
      }
    }
  }
  const Eigen::FullPivLU<Eigen::MatrixXd> lu(A);
  if (row != count || !lu.isInvertible() || !(lu.rcond() > 1e-13)) {
    static constexpr const char* kNames[] = {"natural", "averaged", "not-a-knot", "uniform"};
    throw af::Error(std::string("the points cannot be interpolated with ") + kNames[int(policy)] +
                    " knots and this parameterization: choose another rule for the knots");
  }
  // The control points depend on the points linearly: by the first n + 1
  // columns of the inverse (the other conditions have zero on the right).
  cardinal_ = lu.inverse().leftCols(n + 1);
  curve.points.assign(std::size_t(count), af::Vec3::Zero());
  for (int j = 0; j < count; ++j)
    for (int i = 0; i <= n; ++i) curve.points[std::size_t(j)] += cardinal_(j, i) * model_.points[std::size_t(i)];
  spline_ = std::move(curve);
  pieceDegree_ = p;
}

void Evaluator::prepareCatmullRom() {
  const int n = model_.n();
  parameters_ = parameterize(model_.points, model_.parameterization);
  // A polynomial of degree k + 1 needs k + 2 points.
  order_ = std::min(model_.catmullRomOrder, n - 1);
  pieceDegree_ = 2 * order_ + 1;
  // The parameters continued past both ends, by reflection of the steps.
  const int k = order_;
  extended_.resize(std::size_t(n + 1 + 2 * k));
  for (int i = -k; i <= n + k; ++i) {
    const double value = i < 0 ? -parameters_[std::size_t(-i)]
                         : i > n ? 2.0 - parameters_[std::size_t(2 * n - i)]
                         : parameters_[std::size_t(i)];
    extended_[std::size_t(i + k)] = value;
  }
}

void Evaluator::prepareChamfer() {
  const int n = model_.n();  // the number of edges, and of pieces
  const double f = model_.chamferOffset;
  const std::vector<af::Vec3>& V = model_.points;
  std::vector<double> length(static_cast<std::size_t>(n));
  for (int e = 0; e < n; ++e) length[std::size_t(e)] = (V[std::size_t(e) + 1] - V[std::size_t(e)]).norm();
  // The part of edge `edge` that the corner at point `corner` (one of its
  // two ends) cuts off.  Never more than f: an edge keeps 1 - 2f at least.
  const auto cut = [&](int corner, int edge) {
    if (model_.offsetRule == OffsetRule::Proportional || corner == 0 || corner == n) return f;
    const double own = length[std::size_t(edge)];
    const double shorter = std::min(length[std::size_t(corner) - 1], length[std::size_t(corner)]);
    return own > 0 ? f * shorter / own : f;
  };
  // A cubic B-spline curve with double knots at e / n is C^1 there and no
  // more; its control points are the first point, the two marked points of
  // every edge in turn, and the last point.  The knots being equally spaced,
  // the pieces meet in the middle between the two marked points at a corner:
  // in the middle of the chamfer.
  af::NurbsCurve curve;
  curve.basis.degree = 3;
  std::vector<double> interior;
  for (int e = 1; e < n; ++e) interior.insert(interior.end(), 2, double(e) / n);
  curve.basis.knots = clampedKnots(3, interior);
  const int count = 2 * n + 2;
  cardinal_ = Eigen::MatrixXd::Zero(count, n + 1);
  cardinal_(0, 0) = 1;
  cardinal_(count - 1, n) = 1;
  for (int e = 0; e < n; ++e) {
    const double atStart = cut(e, e), atEnd = cut(e + 1, e);
    cardinal_(2 * e + 1, e) = 1 - atStart;
    cardinal_(2 * e + 1, e + 1) = atStart;
    cardinal_(2 * e + 2, e) = atEnd;
    cardinal_(2 * e + 2, e + 1) = 1 - atEnd;
  }
  curve.points.assign(std::size_t(count), af::Vec3::Zero());
  for (int j = 0; j < count; ++j)
    for (int i = 0; i <= n; ++i)
      if (cardinal_(j, i) != 0) curve.points[std::size_t(j)] += cardinal_(j, i) * V[std::size_t(i)];
  spline_ = std::move(curve);
  pieceDegree_ = 3;
}

std::vector<Joint> Evaluator::joints() const {
  std::vector<Joint> joints;
  if (model_.type != Type::Chamfer) return joints;
  const std::vector<af::Vec3>& P = spline_->points;  // V_0, a_0, b_0, a_1, b_1, ..., V_n
  // The curvature of a cubic Bezier curve at its first point b0:
  // (2/3) |(b1 - b0) x (b2 - b1)| / |b1 - b0|^3.
  const auto curvature = [](const af::Vec3& b0, const af::Vec3& b1, const af::Vec3& b2) {
    const af::Vec3 first = b1 - b0;
    const double size = first.norm();
    const double value = 2.0 / 3.0 * first.cross(b2 - b1).norm() / (size * size * size);
    return std::isfinite(value) ? value : 0.0;
  };
  const int n = model_.n();
  for (int e = 1; e < n; ++e) {
    const std::size_t b = 2 * std::size_t(e);  // the marked point before the corner; the one after it is next
    const af::Vec3 middle = 0.5 * (P[b] + P[b + 1]);
    joints.push_back({double(e) / n, curvature(middle, P[b], P[b - 1]), curvature(middle, P[b + 1], P[b + 2])});
  }
  return joints;
}

std::vector<double> Evaluator::catmullRomBasis(double t) const {
  const int n = model_.n(), k = order_;
  std::vector<double> basis(std::size_t(n) + 1, 0.0);
  t = std::clamp(t, 0.0, 1.0);
  // The segment: parameters_[i] <= t < parameters_[i + 1].
  int i = int(std::upper_bound(parameters_.begin(), parameters_.end(), t) - parameters_.begin()) - 1;
  i = std::clamp(i, 0, n - 1);
  const double* knot = extended_.data() + k;  // knot[j] = parameter of point j, also for j < 0 and j > n
  const bool reflect = model_.endRule == EndRule::Reflected;
  // C(t) = sum_j B_j(t) L_j(t): B_j the B-spline of degree k over the knots
  // j .. j + k + 1, L_j the polynomial of degree k + 1 through the points
  // j .. j + k + 1.  On this segment j = i - k .. i.
  for (int j = i - k; j <= i; ++j) {
    // (At t = 1 the half-open spans of degree 0 miss the last segment.)
    const double u = t >= 1.0 ? std::nextafter(1.0, 0.0) : t;
    const double blend = bspline(knot + j, k, u);
    if (blend == 0) continue;
    // The points of L_j: j .. j + k + 1, or — where they run out — the first
    // or last k + 2 instead (Shifted), or continued by reflection.
    const int first = reflect ? j : std::clamp(j, 0, n - k - 1);
    for (int a = first; a <= first + k + 1; ++a) {
      double lagrange = 1;
      for (int b = first; b <= first + k + 1; ++b)
        if (b != a) lagrange *= (t - knot[b]) / (knot[a] - knot[b]);
      const double value = blend * lagrange;
      if (a < 0) {
        // P_a = 2 P_0 - P_{-a}
        basis[0] += 2 * value;
        basis[std::size_t(-a)] -= value;
      } else if (a > n) {
        basis[std::size_t(n)] += 2 * value;
        basis[std::size_t(2 * n - a)] -= value;
      } else {
        basis[std::size_t(a)] += value;
      }
    }
  }
  return basis;
}

std::vector<double> Evaluator::splineBasis(double u) const {
  const af::NurbsCurve& curve = *spline_;
  const int p = curve.basis.degree, count = curve.basis.count();
  Eigen::MatrixXd N;
  const int span = curve.basis.eval(u, 0, N);
  std::vector<double> basis(std::size_t(count), 0.0);
  double sum = 0;
  for (int j = 0; j <= p; ++j) {
    const std::size_t index = std::size_t(span - p + j);
    basis[index] = N(0, j) * (curve.weights.empty() ? 1.0 : curve.weights[index]);
    sum += basis[index];
  }
  if (!curve.weights.empty())
    for (double& value : basis) value /= sum;
  return basis;
}

std::vector<double> Evaluator::basis(double t) const {
  t = std::clamp(t, 0.0, 1.0);
  switch (model_.type) {
    case Type::PBezier:
      return proximityBezier(t, model_.footpoints, model_.proximity, model_.baseCount).basis;
    case Type::PBSpline:
      return proximityBSpline(t, model_.footpoints, model_.proximity, model_.degree, model_.knots, model_.baseCount).basis;
    case Type::CatmullRom:
      return catmullRomBasis(t);
    case Type::Interpolating:
    case Type::Chamfer: {
      const std::vector<double> N = splineBasis(t);
      std::vector<double> basis(model_.points.size(), 0.0);
      for (std::size_t j = 0; j < N.size(); ++j)
        if (N[j] != 0)
          for (std::size_t i = 0; i < basis.size(); ++i) basis[i] += N[j] * cardinal_(Eigen::Index(j), Eigen::Index(i));
      return basis;
    }
    default:
      return splineBasis(plotPosition(t));
  }
}

af::Vec3 Evaluator::point(double t) const {
  t = std::clamp(t, 0.0, 1.0);
  if (spline_) return spline_->eval(spline_->basis.lo() + t * (spline_->basis.hi() - spline_->basis.lo()));
  const std::vector<double> weights = basis(t);
  af::Vec3 point = af::Vec3::Zero();
  for (std::size_t i = 0; i < weights.size(); ++i) point += weights[i] * model_.points[i];
  return point;
}

std::vector<af::Vec3> Evaluator::sample(int count) const {
  count = std::max(count, 2);
  std::vector<af::Vec3> points(static_cast<std::size_t>(count));
  for (int i = 0; i < count; ++i) points[std::size_t(i)] = point(double(i) / (count - 1));
  return points;
}

std::vector<double> Evaluator::weighting(double t) const {
  t = std::clamp(t, 0.0, 1.0);
  if (model_.type == Type::PBezier)
    return proximityBezier(t, model_.footpoints, model_.proximity, model_.baseCount).weighting;
  if (model_.type == Type::PBSpline)
    return proximityBSpline(t, model_.footpoints, model_.proximity, model_.degree, model_.knots, model_.baseCount).weighting;
  return {};
}

double Evaluator::parameterAt(double x) const {
  return high_ > low_ ? std::clamp((x - low_) / (high_ - low_), 0.0, 1.0) : 0.0;
}

std::vector<double> Evaluator::plotBasis(double x) const {
  x = std::clamp(x, 0.0, 1.0);
  if ((model_.type == Type::BSpline || model_.type == Type::Nurbs) && (x < low_ || x > high_)) {
    // Outside the domain: the B-splines themselves (with their weights, for
    // a rational curve — not divided by their sum, which is not what the
    // curve is made of there).
    std::vector<double> N = bsplines(model_.knots, model_.degree, x);
    if (model_.type == Type::Nurbs) {
      double sum = 0;
      for (std::size_t i = 0; i < N.size(); ++i) sum += N[i] *= model_.weights[i];
      if (sum > 0)
        for (double& value : N) value /= sum;
    }
    return N;
  }
  return basis(parameterAt(x));
}

Frame Evaluator::frame(double t) const {
  t = std::clamp(t, 0.0, 1.0);
  Frame frame;
  af::Vec3 d1, d2;
  if (spline_) {
    const double lo = spline_->basis.lo(), span = spline_->basis.hi() - lo;
    std::vector<af::Vec3> der;
    spline_->eval(lo + t * span, 2, der);
    frame.point = der[0];
    d1 = der[1] * span;
    d2 = der[2] * span * span;
  } else {
    // JS: JSCAGD.NumDer — central differences, kept inside [0, 1].
    const double h = 1e-4;
    const double at = std::clamp(t, h, 1 - h);
    const af::Vec3 before = point(at - h), here = point(at), after = point(at + h);
    frame.point = point(t);
    d1 = (after - before) / (2 * h);
    d2 = (after - 2 * here + before) / (h * h);
  }
  frame.derivative = d1;
  const double speed = d1.norm();
  if (!(speed > 0) || !std::isfinite(speed)) return frame;
  frame.tangent = d1 / speed;
  const af::Vec3 cross = d1.cross(d2);
  frame.curvature = cross.norm() / (speed * speed * speed);
  frame.signedCurvature = cross.z() / (speed * speed * speed);
  frame.side = af::Vec3(frame.tangent.y(), -frame.tangent.x(), 0.0);
  const af::Vec3 across = d2 - d2.dot(frame.tangent) * frame.tangent;
  // (Straight, to the precision of the numbers: no normal.)
  if (across.norm() > 1e-12 * (1 + d2.norm())) {
    frame.normal = across.normalized();
    frame.binormal = frame.tangent.cross(frame.normal);
  }
  if (!std::isfinite(frame.curvature)) frame.curvature = frame.signedCurvature = 0;
  return frame;
}

std::vector<double> Evaluator::marks() const {
  std::vector<double> marks;
  const int n = model_.n();
  switch (model_.type) {
    case Type::Bezier:
    case Type::RationalBezier:
      for (int i = 0; i <= n; ++i) marks.push_back(double(i) / n);
      break;
    case Type::PBezier:
      marks = model_.footpoints;
      break;
    case Type::PBSpline:
      marks = model_.editKnots ? model_.knots : model_.footpoints;
      break;
    case Type::CatmullRom:
      marks = parameters_;
      break;
    case Type::BSpline:
    case Type::Nurbs:
    case Type::Interpolating:
    case Type::Chamfer: {
      // The knots within the domain, as parameters t.
      const af::BSplineBasis& basis = spline_->basis;
      const double lo = basis.lo(), span = basis.hi() - lo;
      for (double knot : basis.knots)
        if (knot >= lo && knot <= basis.hi()) marks.push_back((knot - lo) / span);
      break;
    }
  }
  return marks;
}

std::vector<BezierSegment> Evaluator::bezierSegments() const {
  std::vector<BezierSegment> segments;
  if (isProximity(model_.type)) return segments;

  // Where the pieces meet, in t.
  std::vector<double> breaks;
  if (spline_) {
    const af::BSplineBasis& basis = spline_->basis;
    const double lo = basis.lo(), span = basis.hi() - lo;
    for (double knot : basis.knots)
      if (knot >= lo && knot <= basis.hi()) breaks.push_back((knot - lo) / span);
  } else {
    breaks = parameters_;
  }
  breaks.erase(std::unique(breaks.begin(), breaks.end()), breaks.end());

  // Every piece is a polynomial of degree q in t (a rational one: in
  // homogeneous coordinates): its Bezier points follow from its values at
  // q + 1 parameters.
  const int q = pieceDegree_;
  const BezierFit fit = bezierFit(q);
  const bool rational = spline_ && !spline_->weights.empty();
  for (std::size_t s = 0; s + 1 < breaks.size(); ++s) {
    BezierSegment segment;
    segment.from = breaks[s];
    segment.to = breaks[s + 1];
    // The values, taken strictly inside the piece but for its ends, where
    // the curve is continuous.
    Eigen::MatrixXd values(q + 1, 4);
    for (int i = 0; i <= q; ++i) {
      const double t = segment.from + fit.nodes[std::size_t(i)] * (segment.to - segment.from);
      double weight = 1;
      if (rational) {
        // The denominator of the rational curve at t.
        Eigen::MatrixXd N;
        const af::BSplineBasis& basis = spline_->basis;
        double u = basis.lo() + t * (basis.hi() - basis.lo());
        // (Evaluated from within the piece: a knot of full multiplicity
        // belongs to the next one.)
        if (i == q) u = std::nextafter(u, basis.lo());
        const int span = basis.eval(u, 0, N);
        weight = 0;
        for (int j = 0; j <= basis.degree; ++j) weight += N(0, j) * spline_->weights[std::size_t(span - basis.degree + j)];
      }
      const af::Vec3 p = point(i == q ? std::nextafter(t, segment.from) : t);
      values.row(i) << weight * p.transpose(), weight;
    }
    const Eigen::MatrixXd control = fit.inverse * values;
    for (int i = 0; i <= q; ++i) {
      const double w = control(i, 3);
      segment.points.emplace_back(control(i, 0) / w, control(i, 1) / w, control(i, 2) / w);
      if (rational) segment.weights.push_back(w);
    }
    // The ends are points of the curve: exactly.
    segment.points.front() = point(segment.from);
    segments.push_back(std::move(segment));
  }
  if (!segments.empty()) segments.back().points.back() = point(1.0);
  for (std::size_t s = 0; s + 1 < segments.size(); ++s) segments[s].points.back() = segments[s + 1].points.front();
  return segments;
}

}  // namespace curve
