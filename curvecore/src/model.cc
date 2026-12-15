#include <curve/model.hh>

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace curve {
namespace {

// Homogeneous coordinates of the points of a rational curve, and back.
using Vec4 = Eigen::Vector4d;
std::vector<Vec4> homogeneous(const Model& model) {
  std::vector<Vec4> out(model.points.size());
  for (std::size_t i = 0; i < out.size(); ++i) {
    const double w = model.weights[i];
    out[i] << w * model.points[i], w;
  }
  return out;
}
void setHomogeneous(Model& model, const std::vector<Vec4>& points) {
  model.points.resize(points.size());
  model.weights.resize(points.size());
  for (std::size_t i = 0; i < points.size(); ++i) {
    model.weights[i] = points[i].w();
    model.points[i] = points[i].head<3>() / points[i].w();
  }
}

// The points a degree change or a knot insertion works on: the homogeneous
// ones for a rational kind, else the points with weight 1.
std::vector<Vec4> working(const Model& model) {
  if (isRational(model.type)) return homogeneous(model);
  std::vector<Vec4> out(model.points.size());
  for (std::size_t i = 0; i < out.size(); ++i) out[i] << model.points[i], 1.0;
  return out;
}
void setWorking(Model& model, const std::vector<Vec4>& points) {
  if (isRational(model.type)) {
    setHomogeneous(model, points);
    return;
  }
  model.points.resize(points.size());
  for (std::size_t i = 0; i < points.size(); ++i) model.points[i] = points[i].head<3>();
  model.weights.assign(points.size(), 1.0);
}

int clampDegree(const Model& model, int p) { return std::clamp(p, 1, std::min(model.n(), kMaxDegree)); }

// Footpoints at equal distances; of a P-B-spline at the Greville abscissae.
void resetFootpoints(Model& model) {
  const int n = model.n();
  if (model.type == Type::PBSpline) {
    model.footpoints = greville(model.knots, model.degree, n + 1);
  } else {
    model.footpoints.resize(std::size_t(n) + 1);
    for (int i = 0; i <= n; ++i) model.footpoints[std::size_t(i)] = double(i) / n;
  }
  model.baseCount = n + 1;
}

bool knotsFit(const Model& model, bool clamped) {
  const int n = model.n(), p = model.degree;
  if (p < 1 || p > n || int(model.knots.size()) != n + p + 2) return false;
  if (!std::is_sorted(model.knots.begin(), model.knots.end())) return false;
  if (model.knots.front() != 0 || model.knots.back() != 1) return false;
  const auto size = model.knots.size();
  const bool isClamped = model.knots[std::size_t(p)] == 0 && model.knots[size - 1 - std::size_t(p)] == 1;
  if (clamped != isClamped) return false;
  // A knot of multiplicity above p splits the curve (above p + 1 it is none).
  for (std::size_t i = 0; i + std::size_t(p) + 1 < size; ++i)
    if (model.knots[i] == model.knots[i + std::size_t(p) + 1]) return false;
  // The curve needs a domain, and the interior knots of a clamped vector
  // lie strictly inside (0, 1).
  if (!(model.knots[std::size_t(p)] < model.knots[std::size_t(n) + 1])) return false;
  if (clamped && n > p && (model.knots[std::size_t(p) + 1] <= 0 || model.knots[std::size_t(n)] >= 1)) return false;
  return true;
}

}  // namespace

bool hasKnots(Type type) { return type == Type::BSpline || type == Type::Nurbs || type == Type::PBSpline; }
bool isProximity(Type type) { return type == Type::PBezier || type == Type::PBSpline; }
bool isRational(Type type) { return type == Type::RationalBezier || type == Type::Nurbs; }
bool isInterpolating(Type type) { return type == Type::Interpolating || type == Type::CatmullRom; }
bool isBezier(Type type) { return type == Type::Bezier || type == Type::RationalBezier; }

Model defaultModel() {
  // The curve of the reference applet.
  Model model;
  model.points = {{-400, 0, 0}, {-200, 300, 0}, {0, 0, 0}, {200, 0, 0}, {300, 200, 0}, {200, 350, 0}, {0, 350, 0}};
  model.weights.assign(model.points.size(), 1.0);
  model.type = Type::BSpline;
  model.degree = 3;
  model.knots = uniformKnots(model.n(), model.degree);
  model.footpoints = greville(model.knots, model.degree, model.n() + 1);
  model.baseCount = model.n() + 1;
  return model;
}

std::vector<double> uniformKnots(int n, int p, bool clamped) {
  p = std::min(p, n);
  const int count = n + p + 2;
  std::vector<double> knots(static_cast<std::size_t>(count));
  if (clamped) {
    // JS: JSCAGD.KnotVector.createUniform — but for the way the interior
    // knots are computed: as multiples of the step, not as a running sum,
    // so that they are the same numbers on every path that leads here.
    const int spans = n - p + 1;
    for (int i = 0; i < count; ++i) {
      const int step = std::clamp(i - p, 0, spans);
      knots[std::size_t(i)] = step == spans ? 1.0 : double(step) / spans;
    }
  } else {
    for (int i = 0; i < count; ++i) knots[std::size_t(i)] = i == count - 1 ? 1.0 : double(i) / (count - 1);
  }
  return knots;
}

std::vector<double> greville(const std::vector<double>& knots, int p, int count) {
  std::vector<double> nodes(static_cast<std::size_t>(count), 0.0);
  for (int i = 0; i < count; ++i) {
    for (int j = 1; j <= p; ++j) nodes[std::size_t(i)] += knots[std::size_t(i + j)];
    nodes[std::size_t(i)] /= p;
  }
  return nodes;
}

std::string check(const Model& model) {
  const int n = model.n();
  if (n < 1) return "a curve needs at least two points";
  if (n + 1 > kMaxPoints) return "too many points";
  for (const af::Vec3& p : model.points)
    if (!p.allFinite()) return "a point is not at a finite position";
  if (model.weights.size() != model.points.size()) return "there must be one weight per point";
  for (double w : model.weights)
    if (!(w > 0) || !std::isfinite(w)) return "the weights must be positive";
  if (isBezier(model.type) && n > kMaxBezierDegree) return "the degree of a Bezier curve is at most 20";
  if (hasKnots(model.type)) {
    if (model.degree < 1 || model.degree > std::min(n, kMaxDegree)) return "the degree must be between 1 and the number of points less one (10 at most)";
  }
  if (model.type == Type::BSpline || model.type == Type::Nurbs) {
    if (!knotsFit(model, model.clamped)) return "the knots do not fit the points and the degree";
  }
  if (isProximity(model.type)) {
    if (!(model.proximity >= 0 && model.proximity <= 1)) return "the proximity must be in [0, 1]";
    if (int(model.footpoints.size()) != n + 1) return "there must be one footpoint per point";
    if (model.footpoints.front() != 0 || model.footpoints.back() != 1) return "the footpoints must run from 0 to 1";
    for (std::size_t i = 0; i + 1 < model.footpoints.size(); ++i)
      if (!(model.footpoints[i + 1] > model.footpoints[i])) return "the footpoints must increase";
    if (model.baseCount < 2 || model.baseCount > n + 1) return "the basis of a proximity curve has between 2 functions and one per point";
  }
  if (model.type == Type::PBSpline) {
    const int count = model.baseCount, p = model.degree;
    if (p > count - 1) return "the degree is too high for the basis of the proximity curve";
    if (int(model.knots.size()) != count + p + 1) return "the knots do not fit the basis of the proximity curve";
    if (!std::is_sorted(model.knots.begin(), model.knots.end())) return "the knots must not decrease";
    for (int i = 0; i <= p; ++i)
      if (model.knots[std::size_t(i)] != 0 || model.knots[model.knots.size() - 1 - std::size_t(i)] != 1)
        return "the knots of a proximity curve must be clamped";
    const std::vector<double> nodes = greville(model.knots, p, count);
    for (std::size_t i = 0; i + 1 < nodes.size(); ++i)
      if (!(nodes[i + 1] > nodes[i])) return "the knots of a proximity curve must have distinct Greville abscissae";
  }
  if (model.type == Type::Interpolating && (model.splineOrder < 1 || model.splineOrder > kMaxSplineOrder))
    return "the order k of an interpolating spline must be between 1 and 4";
  if (model.type == Type::CatmullRom && (model.catmullRomOrder < 0 || model.catmullRomOrder > kMaxCatmullRomOrder))
    return "the order k of a Catmull-Rom spline must be between 0 and 3";
  if (model.type == Type::Chamfer && !(model.chamferOffset >= kMinChamferOffset && model.chamferOffset <= kMaxChamferOffset))
    return "the offset of a chamfered polygon must be between 0.01 and 0.49";
  return "";
}

void setType(Model& model, Type type) {
  const Type from = model.type;
  model.type = type;
  if (model.weights.size() != model.points.size()) model.weights.assign(model.points.size(), 1.0);
  const int n = model.n();
  if (hasKnots(type)) {
    model.degree = clampDegree(model, model.degree);
    // The knots there are stay if they are knots of this curve: those of a
    // B-spline or NURBS curve for the other of the two, and the clamped ones
    // of either for a P-B-spline over all its points (and back).
    const bool wantClamped = type == Type::PBSpline ? true : model.clamped;
    Model probe = model;
    probe.clamped = wantClamped;
    const bool keep = hasKnots(from) && (from != Type::PBSpline || model.baseCount == n + 1) && knotsFit(probe, wantClamped);
    if (!keep) {
      if (type == Type::PBSpline) model.knots = uniformKnots(n, model.degree, true);
      else model.knots = uniformKnots(n, model.degree, model.clamped);
    }
  }
  if (isProximity(type)) resetFootpoints(model);
}

bool setDegree(Model& model, int p) {
  if (!hasKnots(model.type)) return false;
  p = clampDegree(model, p);
  const bool clamped = model.type == Type::PBSpline ? true : model.clamped;
  std::vector<double> knots = uniformKnots(model.n(), p, clamped);
  if (p == model.degree && knots == model.knots && (model.type != Type::PBSpline || model.baseCount == model.n() + 1))
    return false;
  model.degree = p;
  model.knots = std::move(knots);
  if (model.type == Type::PBSpline) resetFootpoints(model);
  return true;
}

bool setClamped(Model& model, bool clamped) {
  if (model.type != Type::BSpline && model.type != Type::Nurbs) return false;
  if (model.clamped == clamped) return false;
  model.clamped = clamped;
  model.knots = uniformKnots(model.n(), model.degree, clamped);
  return true;
}

bool elevateDegree(Model& model) {
  if (!isBezier(model.type) || model.n() >= kMaxBezierDegree) return false;
  // JS: JSCAGD.MeanCurve.prototype.elevateDegree.
  const std::vector<Vec4> P = working(model);
  const int n = model.n();
  std::vector<Vec4> Q(P.size() + 1);
  Q[0] = P[0];
  for (int i = 1; i <= n; ++i) {
    const double a = double(i) / (n + 1);
    Q[std::size_t(i)] = a * P[std::size_t(i) - 1] + (1 - a) * P[std::size_t(i)];
  }
  Q[std::size_t(n) + 1] = P[std::size_t(n)];
  setWorking(model, Q);
  return true;
}

bool reduceDegree(Model& model) {
  if (!isBezier(model.type) || model.n() <= 1) return false;
  // JS: JSCAGD.MeanCurve.prototype.reduceDegree — the points of the lower
  // degree are computed forwards from the first for the first half and
  // backwards from the last for the second.
  const std::vector<Vec4> P = working(model);
  const int n = model.n();
  std::vector<Vec4> Q(std::size_t(n), Vec4::Zero());
  Q[0] = P[0];
  Q[std::size_t(n) - 1] = P[std::size_t(n)];
  for (int i = 1; i <= (n - 1) / 2.0; ++i) {
    const double nui = double(i) / n;
    Q[std::size_t(i)] = (P[std::size_t(i)] - nui * Q[std::size_t(i) - 1]) / (1 - nui);
  }
  for (int i = n - 1; i > n / 2.0; --i) {
    const double nui = double(i) / n;
    Q[std::size_t(i) - 1] = (P[std::size_t(i)] - (1 - nui) * Q[std::size_t(i)]) / nui;
  }
  // A rational curve whose weights would not stay positive is not reduced.
  if (isRational(model.type))
    for (const Vec4& q : Q)
      if (!(q.w() > 1e-9)) return false;
  setWorking(model, Q);
  return true;
}

int insertPoint(Model& model, double t, const af::Vec3& at, const std::vector<double>& parameters) {
  if (!(t >= 0 && t <= 1) || model.n() + 1 >= kMaxPoints) return -1;
  const int n = model.n();
  switch (model.type) {
    case Type::Bezier:
    case Type::RationalBezier:
      return -1;
    case Type::BSpline:
    case Type::Nurbs: {
      // Boehm's knot insertion (The NURBS Book, A5.1, once).
      const int p = model.degree;
      const std::vector<double>& U = model.knots;
      const double low = U[std::size_t(p)], high = U[std::size_t(n) + 1];
      const double u = low + t * (high - low);
      if (!(u > low && u < high)) return -1;
      const int multiplicity = int(std::count(U.begin(), U.end(), u));
      if (multiplicity >= p) return -1;
      // The span: U[k] <= u < U[k + 1].
      const int k = int(std::upper_bound(U.begin(), U.end(), u) - U.begin()) - 1;
      const std::vector<Vec4> P = working(model);
      std::vector<Vec4> Q(P.size() + 1);
      for (int i = 0; i <= n + 1; ++i) {
        if (i <= k - p) {
          Q[std::size_t(i)] = P[std::size_t(i)];
        } else if (i > k - multiplicity) {
          Q[std::size_t(i)] = P[std::size_t(i) - 1];
        } else {
          const double a = (u - U[std::size_t(i)]) / (U[std::size_t(i + p)] - U[std::size_t(i)]);
          Q[std::size_t(i)] = a * P[std::size_t(i)] + (1 - a) * P[std::size_t(i) - 1];
        }
      }
      std::vector<double> knots = U;
      knots.insert(knots.begin() + k + 1, u);
      model.knots = std::move(knots);
      setWorking(model, Q);
      return k - multiplicity;  // the last of the points that changed
    }
    case Type::PBezier:
    case Type::PBSpline: {
      // JS: JSCAGD.MeanCurve.prototype.insertKnot.
      std::vector<double>& knot = model.footpoints;
      if (std::find(knot.begin(), knot.end(), t) != knot.end()) return -1;
      const std::size_t i = std::size_t(std::upper_bound(knot.begin(), knot.end(), t) - knot.begin()) - 1;
      // (Not closer to a footpoint than footpoints may be to each other.)
      if (t - knot[i] < kMinSpacing || knot[i + 1] - t < kMinSpacing) return -1;
      const double lm = (knot[i + 1] - t) / (knot[i + 1] - knot[i]);
      const af::Vec3 point = lm * model.points[i] + (1 - lm) * model.points[i + 1];
      const double weight = lm * model.weights[i] + (1 - lm) * model.weights[i + 1];
      knot.insert(knot.begin() + std::ptrdiff_t(i) + 1, t);
      model.points.insert(model.points.begin() + std::ptrdiff_t(i) + 1, point);
      model.weights.insert(model.weights.begin() + std::ptrdiff_t(i) + 1, weight);
      return int(i) + 1;
    }
    case Type::Chamfer: {
      // Piece e covers t in [e / n, (e + 1) / n].
      const int e = std::min(int(t * n), n - 1);
      const double along = t * n - e;
      if (!(along > 0 && along < 1)) return -1;  // a point of the polygon already
      const std::size_t i = std::size_t(e) + 1;
      const af::Vec3 point = (1 - along) * model.points[i - 1] + along * model.points[i];
      model.points.insert(model.points.begin() + std::ptrdiff_t(i), point);
      model.weights.insert(model.weights.begin() + std::ptrdiff_t(i), 1.0);
      return int(i);
    }
    case Type::Interpolating:
    case Type::CatmullRom: {
      if (int(parameters.size()) != n + 1 || !at.allFinite()) return -1;
      if (std::find(parameters.begin(), parameters.end(), t) != parameters.end()) return -1;
      const std::size_t i = std::size_t(std::upper_bound(parameters.begin(), parameters.end(), t) - parameters.begin());
      if (i == 0 || i > std::size_t(n)) return -1;
      model.points.insert(model.points.begin() + std::ptrdiff_t(i), at);
      model.weights.insert(model.weights.begin() + std::ptrdiff_t(i), 1.0);
      return int(i);
    }
  }
  return -1;
}

double moveKnot(Model& model, int index, double value) {
  if (!hasKnots(model.type)) throw af::Error("this kind of curve has no knots");
  std::vector<double>& U = model.knots;
  const int last = int(U.size()) - 1, p = model.degree;
  if (index < 0 || index > last) throw af::Error("there is no such knot");
  const bool clamped = model.type == Type::PBSpline || model.clamped;
  const bool fixed = index == 0 || index == last || (clamped && (index <= p || index >= last - p));
  if (fixed || !std::isfinite(value)) return U[std::size_t(index)];
  const double low = U[std::size_t(index) - 1] + kMinSpacing, high = U[std::size_t(index) + 1] - kMinSpacing;
  if (low > high) return U[std::size_t(index)];  // no room between its neighbours
  U[std::size_t(index)] = std::clamp(value, low, high);
  if (model.type == Type::PBSpline && model.baseCount == model.n() + 1) {
    model.footpoints = greville(U, p, model.baseCount);
  }
  return U[std::size_t(index)];
}

double moveFootpoint(Model& model, int index, double value) {
  if (!isProximity(model.type)) throw af::Error("this kind of curve has no footpoints");
  std::vector<double>& u = model.footpoints;
  const int last = int(u.size()) - 1;
  if (index < 0 || index > last) throw af::Error("there is no such footpoint");
  if (index == 0 || index == last || !std::isfinite(value)) return u[std::size_t(index)];
  const double low = u[std::size_t(index) - 1] + kMinSpacing, high = u[std::size_t(index) + 1] - kMinSpacing;
  if (low > high) return u[std::size_t(index)];
  u[std::size_t(index)] = std::clamp(value, low, high);
  return u[std::size_t(index)];
}

void setWeight(Model& model, int index, double weight) {
  if (index < 0 || index > model.n()) throw af::Error("there is no such point");
  if (!std::isfinite(weight)) throw af::Error("a weight must be a number");
  model.weights[std::size_t(index)] = std::clamp(weight, 1e-3, 1e3);
}

void setPoints(Model& model, std::vector<af::Vec3> points) {
  if (points.size() < 2) throw af::Error("a curve needs at least two points");
  const std::size_t most = isBezier(model.type) ? std::size_t(kMaxBezierDegree) + 1 : std::size_t(kMaxPoints);
  if (points.size() > most) throw af::Error("too many points for this kind of curve");
  for (const af::Vec3& p : points)
    if (!p.allFinite()) throw af::Error("a point must be at a finite position");
  const bool sameCount = points.size() == model.points.size();
  model.points = std::move(points);
  model.weights.assign(model.points.size(), 1.0);
  if (sameCount) return;
  if (hasKnots(model.type)) {
    model.degree = clampDegree(model, model.degree);
    model.knots = uniformKnots(model.n(), model.degree, model.type == Type::PBSpline || model.clamped);
  }
  if (isProximity(model.type)) resetFootpoints(model);
}

}  // namespace curve
