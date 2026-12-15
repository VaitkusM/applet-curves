// Evaluation of the eight kinds of curve (curve/evaluator.hh).
#include "helpers.hh"

#include <af/geom/spline.hh>

using namespace helpers;
using curve::EndRule;
using curve::KnotPolicy;
using curve::Parameterization;

namespace {

const std::vector<Parameterization> kParameterizations{Parameterization::Uniform, Parameterization::Chordal,
                                                       Parameterization::Centripetal};
const std::vector<KnotPolicy> kPolicies{KnotPolicy::Natural, KnotPolicy::Averaging, KnotPolicy::NotAKnot,
                                        KnotPolicy::Uniform};

Model interpolating(int count, int k, KnotPolicy policy, Parameterization how, unsigned seed = 1) {
  Model model = curve::defaultModel();
  model.points = scattered(count, seed, false);
  model.weights.assign(model.points.size(), 1.0);
  curve::setType(model, Type::Interpolating);
  model.splineOrder = k;
  model.knotPolicy = policy;
  model.parameterization = how;
  return model;
}

Model catmullRom(int count, int k, EndRule ends, Parameterization how, unsigned seed = 1) {
  Model model = curve::defaultModel();
  model.points = scattered(count, seed, false);
  model.weights.assign(model.points.size(), 1.0);
  curve::setType(model, Type::CatmullRom);
  model.catmullRomOrder = k;
  model.endRule = ends;
  model.parameterization = how;
  return model;
}

// The derivatives of a Bezier piece with respect to t at its start (end
// false) or end, up to `orders`: from the differences of its points.
std::vector<af::Vec3> endDerivatives(const curve::BezierSegment& segment, bool end, int orders) {
  REQUIRE(segment.weights.empty());
  const int q = int(segment.points.size()) - 1;
  std::vector<af::Vec3> differences = segment.points;
  if (end) std::reverse(differences.begin(), differences.end());
  std::vector<af::Vec3> out;
  double factor = 1;
  const double length = (segment.to - segment.from) * (end ? -1 : 1);
  for (int order = 0; order <= orders && order <= q; ++order) {
    out.push_back(factor * differences[0]);
    for (std::size_t i = 0; i + 1 < differences.size(); ++i) differences[i] = differences[i + 1] - differences[i];
    differences.pop_back();
    factor *= (q - order) / length;
  }
  return out;
}

}  // namespace

TEST_CASE("every kind: the blending functions sum to 1 and give the points of the curve") {
  for (Type type : kAllTypes)
    for (int count : {2, 3, 5, 7, 11}) {
      CAPTURE(int(type));
      CAPTURE(count);
      Model model = curve::defaultModel();
      model.points = scattered(count, 3, false);
      model.weights.assign(model.points.size(), 1.0);
      curve::setType(model, Type::BSpline);
      curve::setDegree(model, 3);
      curve::setType(model, type);
      if (curve::isRational(type))
        for (std::size_t i = 0; i < model.weights.size(); ++i) model.weights[i] = 0.5 + 0.4 * double(i % 4);
      const Evaluator evaluator(model);
      for (double t : kParameters) {
        const std::vector<double> basis = evaluator.basis(t);
        REQUIRE(basis.size() == model.points.size());
        CHECK(sum(basis) == doctest::Approx(1.0).epsilon(1e-10));
        af::Vec3 expected = af::Vec3::Zero();
        for (std::size_t i = 0; i < basis.size(); ++i) expected += basis[i] * model.points[i];
        CHECK((evaluator.point(t) - expected).norm() < 1e-9);
      }
      // The first and the last point are on every curve of these (the knots
      // being clamped).
      CHECK((evaluator.point(0.0) - model.points.front()).norm() < 1e-9);
      CHECK((evaluator.point(1.0) - model.points.back()).norm() < 1e-9);
      // Out of range is the nearer end.
      CHECK(evaluator.point(-1.0) == evaluator.point(0.0));
      CHECK(evaluator.point(2.0) == evaluator.point(1.0));
      const std::vector<af::Vec3> polygon = evaluator.sample(5);
      REQUIRE(polygon.size() == 5);
      CHECK(polygon[2] == evaluator.point(0.5));
      CHECK(evaluator.sample(0).size() == 2);
    }
}

TEST_CASE("Bezier and B-spline curves are the framework's") {
  Model model = as(Type::Bezier);
  Evaluator bezier(model);
  for (double t : kParameters) {
    const std::vector<double> B = curve::bernstein(6, t);
    CHECK(maxDifference(bezier.basis(t), B) < 1e-13);
  }
  CHECK(bezier.pieceDegree() == 6);
  CHECK(bezier.marks() == std::vector<double>{0, 1.0 / 6, 2.0 / 6, 3.0 / 6, 4.0 / 6, 5.0 / 6, 1});

  model = curve::defaultModel();
  curve::moveKnot(model, 5, 0.6);
  Evaluator spline(model);
  af::NurbsCurve reference;
  reference.basis.degree = 3;
  reference.basis.knots = model.knots;
  reference.points = model.points;
  for (double t : kParameters) CHECK((spline.point(t) - reference.eval(t)).norm() < 1e-12);
  CHECK(spline.marks() == model.knots);
  CHECK_FALSE(spline.marksAreFootpoints());
  CHECK(spline.weighting(0.5).empty());
  CHECK(spline.parameters().empty());
}

TEST_CASE("knots that are not clamped: the curve runs over the middle of them") {
  for (Type type : {Type::BSpline, Type::Nurbs}) {
    Model model = as(type);
    if (type == Type::Nurbs) model.weights = {1, 2, 0.5, 3, 1, 0.25, 1};
    curve::setClamped(model, false);
    const Evaluator evaluator(model);
    // 11 knots at i / 10: the domain is [3 / 10, 7 / 10].
    CHECK(evaluator.domainLow() == doctest::Approx(0.3));
    CHECK(evaluator.domainHigh() == doctest::Approx(0.7));
    CHECK(evaluator.plotPosition(0.5) == doctest::Approx(0.5));
    CHECK(evaluator.parameterAt(0.4) == doctest::Approx(0.25));
    CHECK(evaluator.parameterAt(0.1) == 0.0);
    af::NurbsCurve reference;
    reference.basis.degree = 3;
    reference.basis.knots = model.knots;
    reference.points = model.points;
    if (type == Type::Nurbs) reference.weights = model.weights;
    for (double t : kParameters) {
      CHECK((evaluator.point(t) - reference.eval(0.3 + 0.4 * t)).norm() < 1e-10);
      CHECK(sum(evaluator.basis(t)) == doctest::Approx(1.0).epsilon(1e-12));
      CHECK(maxDifference(evaluator.plotBasis(0.3 + 0.4 * t), evaluator.basis(t)) < 1e-12);
    }
    // The curve does not start at its first control point.
    CHECK((evaluator.point(0.0) - model.points.front()).norm() > 1.0);
    // Outside the domain the plot shows the B-splines as they are.
    if (type == Type::BSpline) {
      CHECK(maxDifference(evaluator.plotBasis(0.15), curve::bsplines(model.knots, 3, 0.15)) < 1e-14);
      CHECK(sum(evaluator.plotBasis(0.15)) < 1.0);
    }
    CHECK(evaluator.marks().size() == 5);  // the knots 0.3 .. 0.7, as t
    CHECK(evaluator.marks().front() == doctest::Approx(0.0));
    CHECK(evaluator.marks().back() == doctest::Approx(1.0));
  }
}

TEST_CASE("rational curves: a quarter of a circle") {
  // Weights 1, sqrt(1/2), 1 over the corner of a square.
  Model model = curve::defaultModel();
  const double r = 5.0;
  model.points = {{r, 0, 0}, {r, r, 0}, {0, r, 0}};
  model.weights = {1, std::sqrt(0.5), 1};
  for (Type type : {Type::RationalBezier, Type::Nurbs}) {
    curve::setType(model, type);
    if (type == Type::Nurbs) curve::setDegree(model, 2);
    const Evaluator evaluator(model);
    for (double t : kParameters) {
      const af::Vec3 p = evaluator.point(t);
      CHECK(p.norm() == doctest::Approx(r).epsilon(1e-12));
      const curve::Frame frame = evaluator.frame(t);
      CHECK(frame.curvature == doctest::Approx(1 / r).epsilon(1e-9));
      CHECK(frame.signedCurvature == doctest::Approx(1 / r).epsilon(1e-9));  // it turns left
      CHECK((frame.normal + p / r).norm() < 1e-9);                            // towards the centre
      CHECK((frame.binormal - af::Vec3(0, 0, 1)).norm() < 1e-9);
      CHECK((frame.side - p / r).norm() < 1e-9);                              // to the right: outwards
      CHECK(frame.tangent.dot(p) == doctest::Approx(0.0).epsilon(1e-9));
      // The centre of the osculating circle.
      CHECK((frame.point - frame.side / frame.signedCurvature).norm() < 1e-7);
    }
    // In Bezier form: itself.
    const auto segments = evaluator.bezierSegments();
    REQUIRE(segments.size() == 1);
    REQUIRE(segments[0].points.size() == 3);
    for (std::size_t i = 0; i < 3; ++i) {
      CHECK((segments[0].points[i] - model.points[i]).norm() < 1e-10);
      CHECK(segments[0].weights[i] == doctest::Approx(model.weights[i]).epsilon(1e-10));
    }
  }
}

TEST_CASE("frames: a straight line has a tangent and no normal") {
  Model model = curve::defaultModel();
  model.points = {{0, 0, 0}, {1, 1, 0}, {2, 2, 0}, {5, 5, 0}};
  model.weights.assign(4, 1.0);
  for (Type type : kAllTypes) {
    CAPTURE(int(type));
    curve::setType(model, type);
    const curve::Frame frame = Evaluator(model).frame(0.4);
    CHECK((frame.tangent - af::Vec3(1, 1, 0).normalized()).norm() < 1e-6);
    CHECK(frame.curvature < 1e-5);
  }
}

TEST_CASE("frames of the curves without derivatives agree with the exact ones") {
  // A P-Bezier curve with d = 1 is the Bezier curve: here by differences,
  // there exactly.
  Model proximity = as(Type::PBezier);
  proximity.proximity = 1;
  const Evaluator numeric(proximity), exact(as(Type::Bezier));
  for (double t : {0.0, 0.1, 0.25, 0.5, 0.8, 1.0}) {
    const curve::Frame a = numeric.frame(t), b = exact.frame(t);
    CHECK((a.point - b.point).norm() < 1e-8);
    if (t > 0 && t < 1) {
      CHECK((a.tangent - b.tangent).norm() < 1e-5);
      CHECK((a.normal - b.normal).norm() < 1e-4);
      CHECK(a.signedCurvature == doctest::Approx(b.signedCurvature).epsilon(1e-3));
    }
  }
}

TEST_CASE("interpolating splines pass through their points, for every rule") {
  for (int count = 2; count <= 10; ++count)
    for (int k = 1; k <= curve::kMaxSplineOrder; ++k)
      for (KnotPolicy policy : kPolicies)
        for (Parameterization how : kParameterizations) {
          CAPTURE(count);
          CAPTURE(k);
          CAPTURE(int(policy));
          CAPTURE(int(how));
          const Model model = interpolating(count, k, policy, how);
          const Evaluator evaluator(model);
          const auto& t = evaluator.parameters();
          REQUIRE(t.size() == std::size_t(count));
          CHECK(t.front() == 0.0);
          CHECK(t.back() == 1.0);
          double scale = 0;
          for (const af::Vec3& p : model.points) scale = std::max(scale, p.norm());
          for (int i = 0; i < count; ++i) {
            CHECK((evaluator.point(t[std::size_t(i)]) - model.points[std::size_t(i)]).norm() < 1e-8 * scale);
            // The cardinal functions: 1 at their own point, 0 at the others.
            const std::vector<double> basis = evaluator.basis(t[std::size_t(i)]);
            for (int j = 0; j < count; ++j) CHECK(basis[std::size_t(j)] == doctest::Approx(i == j ? 1.0 : 0.0).epsilon(1e-8));
          }
          // The degree: 2k - 1, or what the points allow.
          const int n = count - 1;
          const int expected = policy == KnotPolicy::Natural ? 2 * std::min(k, n + 1) - 1 : std::min(2 * k - 1, n);
          CHECK(evaluator.pieceDegree() == expected);
          REQUIRE(evaluator.spline().has_value());
          // Simple knots inside: C^(degree - 1).
          const auto& knots = evaluator.spline()->basis.knots;
          for (std::size_t i = std::size_t(expected) + 1; i + std::size_t(expected) + 2 < knots.size(); ++i)
            CHECK(knots[i] < knots[i + 1]);
        }
}

TEST_CASE("natural splines: the derivatives k .. 2k-2 vanish at the ends") {
  for (int k = 1; k <= curve::kMaxSplineOrder; ++k)
    for (Parameterization how : kParameterizations) {
      CAPTURE(k);
      const Model model = interpolating(9, k, KnotPolicy::Natural, how);
      const Evaluator evaluator(model);
      const af::NurbsCurve& spline = *evaluator.spline();
      CHECK(spline.basis.degree == 2 * k - 1);
      // Knots at the parameters of the points.
      const auto& t = evaluator.parameters();
      for (std::size_t i = 1; i + 1 < t.size(); ++i) CHECK(spline.basis.knots[std::size_t(2 * k - 1) + i] == t[i]);
      for (double end : {0.0, 1.0}) {
        std::vector<af::Vec3> der;
        spline.eval(end, 2 * k - 1, der);
        for (int order = k; order <= 2 * k - 2; ++order) {
          // (Against the size of a derivative of that order.)
          CHECK(der[std::size_t(order)].norm() < 1e-7 * std::pow(9.0, order) * 10);
        }
        if (k > 1) CHECK(der[1].norm() > 1e-3);
      }
    }
}

TEST_CASE("the natural cubic spline is the one of the textbook") {
  // Second derivatives M_i from the tridiagonal system
  //   h_{i-1} M_{i-1} + 2 (h_{i-1} + h_i) M_i + h_i M_{i+1} = 6 (d_i - d_{i-1}),  M_0 = M_n = 0,
  // d_i = (y_{i+1} - y_i) / h_i; on [t_i, t_{i+1}] the spline is the cubic
  // with these values and second derivatives.
  const Model model = interpolating(8, 2, KnotPolicy::Natural, Parameterization::Chordal, 5);
  const Evaluator evaluator(model);
  const auto& t = evaluator.parameters();
  const int n = model.n();
  Eigen::MatrixXd A = Eigen::MatrixXd::Zero(n + 1, n + 1);
  Eigen::MatrixXd rhs = Eigen::MatrixXd::Zero(n + 1, 3);
  A(0, 0) = A(n, n) = 1;
  for (int i = 1; i < n; ++i) {
    const double h0 = t[std::size_t(i)] - t[std::size_t(i) - 1], h1 = t[std::size_t(i) + 1] - t[std::size_t(i)];
    A(i, i - 1) = h0;
    A(i, i) = 2 * (h0 + h1);
    A(i, i + 1) = h1;
    rhs.row(i) = 6 * ((model.points[std::size_t(i) + 1] - model.points[std::size_t(i)]) / h1 -
                      (model.points[std::size_t(i)] - model.points[std::size_t(i) - 1]) / h0).transpose();
  }
  const Eigen::MatrixXd M = A.fullPivLu().solve(rhs);
  for (int i = 0; i < n; ++i) {
    const double h = t[std::size_t(i) + 1] - t[std::size_t(i)];
    for (double s : {0.0, 0.2, 0.5, 0.9}) {
      const double x = t[std::size_t(i)] + s * h, a = t[std::size_t(i) + 1] - x, b = x - t[std::size_t(i)];
      const af::Vec3 m0 = M.row(i).transpose(), m1 = M.row(i + 1).transpose();
      const af::Vec3 expected = (a * a * a * m0 + b * b * b * m1) / (6 * h) +
                                (model.points[std::size_t(i)] / h - m0 * h / 6) * a +
                                (model.points[std::size_t(i) + 1] / h - m1 * h / 6) * b;
      CHECK((evaluator.point(x) - expected).norm() < 1e-9);
    }
  }
}

TEST_CASE("interpolating splines reproduce polynomials of their degree (but the natural ones)") {
  // Points of a curve that is a polynomial of degree 2k - 1 in its
  // parameter: with those parameters the spline is that curve.
  for (int k = 1; k <= 3; ++k)
    for (KnotPolicy policy : {KnotPolicy::Averaging, KnotPolicy::NotAKnot, KnotPolicy::Uniform}) {
      CAPTURE(k);
      CAPTURE(int(policy));
      const int degree = 2 * k - 1, count = 9;
      const auto polynomial = [&](double t) {
        af::Vec3 p(t, 0, 0);  // (x = t: the uniform parameterization finds the parameters back)
        for (int power = 0; power <= degree; ++power) {
          p.y() += (power + 1) * std::pow(t, power) * (power % 2 ? -1 : 1);
          p.z() += std::pow(t - 0.3, power);
        }
        return p;
      };
      Model model = curve::defaultModel();
      model.points.clear();
      for (int i = 0; i < count; ++i) model.points.push_back(polynomial(double(i) / (count - 1)));
      model.weights.assign(model.points.size(), 1.0);
      curve::setType(model, Type::Interpolating);
      model.splineOrder = k;
      model.knotPolicy = policy;
      model.parameterization = Parameterization::Uniform;
      const Evaluator evaluator(model);
      for (double t : kParameters) CHECK((evaluator.point(t) - polynomial(t)).norm() < 1e-8);
    }
}

TEST_CASE("interpolating splines: too few points for the degree, coincident points, knots that do not fit") {
  // Two points: a straight line, whatever is asked for.
  for (KnotPolicy policy : kPolicies)
    for (int k = 1; k <= 4; ++k) {
      Model model = interpolating(2, k, policy, Parameterization::Chordal);
      const Evaluator evaluator(model);
      for (double t : kParameters)
        CHECK((evaluator.point(t) - ((1 - t) * model.points[0] + t * model.points[1])).norm() < 1e-9);
    }
  // Fewer than 2k points: the polynomial through them (not natural).
  Model model = interpolating(4, 4, KnotPolicy::NotAKnot, Parameterization::Uniform);
  CHECK(Evaluator(model).pieceDegree() == 3);
  CHECK(Evaluator(model).bezierSegments().size() == 1);

  // Coincident points get parameters of their own, and the curve exists.
  for (KnotPolicy policy : kPolicies)
    for (Parameterization how : kParameterizations) {
      CAPTURE(int(policy));
      CAPTURE(int(how));
      Model twice = interpolating(7, 2, policy, how);
      twice.points[3] = twice.points[2];
      const Evaluator evaluator(twice);
      const auto& t = evaluator.parameters();
      for (std::size_t i = 0; i + 1 < t.size(); ++i) CHECK(t[i + 1] - t[i] >= 0.99 * curve::kMinSpacing);
      for (std::size_t i = 0; i < t.size(); ++i) CHECK((evaluator.point(t[i]) - twice.points[i]).norm() < 1e-5);
    }
  // All points in one place.
  Model same = interpolating(5, 2, KnotPolicy::Natural, Parameterization::Chordal);
  for (af::Vec3& p : same.points) p = af::Vec3(1, 2, 3);
  for (double t : kParameters) CHECK((Evaluator(same).point(t) - af::Vec3(1, 2, 3)).norm() < 1e-9);

  // Uniform knots under parameters crowded at one end: no spline, and the
  // message says which rule failed.
  Model crowded = interpolating(9, 2, KnotPolicy::Uniform, Parameterization::Chordal);
  for (std::size_t i = 0; i < crowded.points.size(); ++i) crowded.points[i] = af::Vec3(i < 8 ? 0.001 * double(i) : 1000.0, 0, 0);
  try {
    const Evaluator evaluator(crowded);
    FAIL("uniform knots should not fit these points");
  } catch (const af::Error& e) {
    CHECK(std::string(e.what()).find("uniform") != std::string::npos);
  }
  // With parameters that do not follow the distances the same knots do.
  crowded.parameterization = Parameterization::Uniform;
  CHECK_NOTHROW(Evaluator{crowded});
}

TEST_CASE("parameterize: uniform, by chord length, by its square root") {
  const std::vector<af::Vec3> points{{0, 0, 0}, {1, 0, 0}, {1, 4, 0}, {1, 4, 9}};
  CHECK(curve::parameterize(points, Parameterization::Uniform) == std::vector<double>{0, 1.0 / 3, 2.0 / 3, 1});
  const auto chordal = curve::parameterize(points, Parameterization::Chordal);
  CHECK(chordal[1] == doctest::Approx(1.0 / 14));
  CHECK(chordal[2] == doctest::Approx(5.0 / 14));
  const auto centripetal = curve::parameterize(points, Parameterization::Centripetal);
  CHECK(centripetal[1] == doctest::Approx(1.0 / 6));
  CHECK(centripetal[2] == doctest::Approx(3.0 / 6));
  for (const auto& t : {chordal, centripetal}) {
    CHECK(t.front() == 0.0);
    CHECK(t.back() == 1.0);
  }
}

TEST_CASE("Catmull-Rom splines pass through their points; k = 0 is the polygon") {
  for (int count = 2; count <= 9; ++count)
    for (int k = 0; k <= curve::kMaxCatmullRomOrder; ++k)
      for (EndRule ends : {EndRule::Shifted, EndRule::Reflected})
        for (Parameterization how : kParameterizations) {
          CAPTURE(count);
          CAPTURE(k);
          CAPTURE(int(ends));
          CAPTURE(int(how));
          const Model model = catmullRom(count, k, ends, how);
          const Evaluator evaluator(model);
          const auto& t = evaluator.parameters();
          for (int i = 0; i < count; ++i) {
            CHECK((evaluator.point(t[std::size_t(i)]) - model.points[std::size_t(i)]).norm() < 1e-9);
            const std::vector<double> basis = evaluator.basis(t[std::size_t(i)]);
            for (int j = 0; j < count; ++j) CHECK(basis[std::size_t(j)] == doctest::Approx(i == j ? 1.0 : 0.0).epsilon(1e-9));
          }
          for (double u : kParameters) CHECK(sum(evaluator.basis(u)) == doctest::Approx(1.0).epsilon(1e-10));
          CHECK(evaluator.pieceDegree() == 2 * std::min(k, count - 2) + 1);
          CHECK_FALSE(evaluator.spline().has_value());
          if (k == 0)
            for (int i = 0; i + 1 < count; ++i) {
              const double middle = 0.5 * (t[std::size_t(i)] + t[std::size_t(i) + 1]);
              CHECK((evaluator.point(middle) - 0.5 * (model.points[std::size_t(i)] + model.points[std::size_t(i) + 1])).norm() < 1e-10);
            }
        }
}

TEST_CASE("Catmull-Rom, k = 1, uniform: the classic cubic") {
  // On the segment P1 P2 of P0 .. P3:
  //   C(s) = ((-s^3 + 2 s^2 - s) P0 + (3 s^3 - 5 s^2 + 2) P1 + (-3 s^3 + 4 s^2 + s) P2 + (s^3 - s^2) P3) / 2
  const Model model = catmullRom(7, 1, EndRule::Shifted, Parameterization::Uniform);
  const Evaluator evaluator(model);
  for (int i = 1; i + 2 < 7; ++i)
    for (double s : {0.0, 0.3, 0.5, 0.8}) {
      const auto& P = model.points;
      const std::size_t a = std::size_t(i);
      const double s2 = s * s, s3 = s2 * s;
      const af::Vec3 expected = ((-s3 + 2 * s2 - s) * P[a - 1] + (3 * s3 - 5 * s2 + 2) * P[a] +
                                 (-3 * s3 + 4 * s2 + s) * P[a + 1] + (s3 - s2) * P[a + 2]) / 2;
      CHECK((evaluator.point((i + s) / 6.0) - expected).norm() < 1e-10);
    }
}

TEST_CASE("Catmull-Rom, k = 1, any parameters: the pyramid of Barry and Goldman") {
  for (Parameterization how : {Parameterization::Chordal, Parameterization::Centripetal}) {
    const Model model = catmullRom(8, 1, EndRule::Shifted, how, 7);
    const Evaluator evaluator(model);
    const auto& t = evaluator.parameters();
    const auto& P = model.points;
    for (std::size_t i = 1; i + 2 < 8; ++i)
      for (double s : {0.1, 0.5, 0.75}) {
        const double x = t[i] + s * (t[i + 1] - t[i]);
        const auto lerp = [&](const af::Vec3& a, const af::Vec3& b, double ta, double tb) {
          return ((tb - x) * a + (x - ta) * b) / (tb - ta);
        };
        const af::Vec3 A1 = lerp(P[i - 1], P[i], t[i - 1], t[i]), A2 = lerp(P[i], P[i + 1], t[i], t[i + 1]),
                       A3 = lerp(P[i + 1], P[i + 2], t[i + 1], t[i + 2]);
        const af::Vec3 B1 = lerp(A1, A2, t[i - 1], t[i + 1]), B2 = lerp(A2, A3, t[i], t[i + 2]);
        CHECK((evaluator.point(x) - lerp(B1, B2, t[i], t[i + 1])).norm() < 1e-10);
      }
  }
}

TEST_CASE("Catmull-Rom of order k: C^k, pieces of degree 2k + 1, exact for polynomials of degree k + 1") {
  for (int k = 0; k <= curve::kMaxCatmullRomOrder; ++k)
    for (EndRule ends : {EndRule::Shifted, EndRule::Reflected})
      for (Parameterization how : kParameterizations) {
        CAPTURE(k);
        CAPTURE(int(ends));
        CAPTURE(int(how));
        const Model model = catmullRom(10, k, ends, how, 11);
        const Evaluator evaluator(model);
        const auto segments = evaluator.bezierSegments();
        REQUIRE(segments.size() == 9);
        for (const auto& segment : segments) REQUIRE(segment.points.size() == std::size_t(2 * k + 2));
        // The pieces are the curve.
        for (const auto& segment : segments)
          for (double s : {0.0, 0.21, 0.5, 0.93, 1.0})
            CHECK((evaluate(segment, s) - evaluator.point(segment.from + s * (segment.to - segment.from))).norm() < 1e-7);
        // Where they meet, the derivatives up to order k agree — and the
        // next one does not (the curve is no smoother than it says).
        double jump = 0;
        for (std::size_t s = 0; s + 1 < segments.size(); ++s) {
          const auto left = endDerivatives(segments[s], true, k + 1), right = endDerivatives(segments[s + 1], false, k + 1);
          for (int order = 0; order <= k; ++order) {
            const double size = 1 + left[std::size_t(order)].norm();
            CHECK((left[std::size_t(order)] - right[std::size_t(order)]).norm() < 1e-6 * size * std::pow(10.0, order));
          }
          jump = std::max(jump, (left[std::size_t(k) + 1] - right[std::size_t(k) + 1]).norm());
        }
        CHECK(jump > 1e-3);
      }
  // Points of a polynomial curve of degree k + 1, at its parameters.
  for (int k = 0; k <= curve::kMaxCatmullRomOrder; ++k) {
    const auto polynomial = [&](double t) {
      af::Vec3 p(t, 0, 0);
      for (int power = 0; power <= k + 1; ++power) p.y() += (power + 1) * std::pow(t, power) * (power % 2 ? -1 : 1);
      return p;
    };
    Model model = curve::defaultModel();
    model.points.clear();
    for (int i = 0; i < 9; ++i) model.points.push_back(polynomial(i / 8.0));
    model.weights.assign(9, 1.0);
    curve::setType(model, Type::CatmullRom);
    model.catmullRomOrder = k;
    model.parameterization = Parameterization::Uniform;
    model.endRule = EndRule::Shifted;
    const Evaluator evaluator(model);
    for (double t : kParameters) CHECK((evaluator.point(t) - polynomial(t)).norm() < 1e-9);
  }
}

TEST_CASE("Bezier segments are the curve, piece by piece") {
  const auto same = [](const Model& model, std::size_t pieces, int degree) {
    const Evaluator evaluator(model);
    const auto segments = evaluator.bezierSegments();
    REQUIRE(segments.size() == pieces);
    CHECK(segments.front().from == 0.0);
    CHECK(segments.back().to == 1.0);
    double scale = 0;
    for (const af::Vec3& p : model.points) scale = std::max(scale, p.norm());
    for (std::size_t s = 0; s < segments.size(); ++s) {
      const auto& segment = segments[s];
      REQUIRE(segment.points.size() == std::size_t(degree) + 1);
      if (s > 0) {
        CHECK(segment.from == segments[s - 1].to);
        CHECK(segment.points.front() == segments[s - 1].points.back());
      }
      for (double x : {0.0, 0.1, 0.5, 0.77, 1.0})
        CHECK((evaluate(segment, x) - evaluator.point(segment.from + x * (segment.to - segment.from))).norm() < 1e-8 * scale);
      for (double w : segment.weights) CHECK(w > 0);
    }
  };
  for (int p = 1; p <= 6; ++p) {
    Model model = curve::defaultModel();
    curve::setDegree(model, p);
    same(model, std::size_t(6 - p + 1), p);
    curve::setClamped(model, false);
    same(model, std::size_t(6 - p + 1), p);
    curve::setType(model, Type::Nurbs);
    model.weights = {1, 2, 0.5, 3, 1, 0.25, 1};
    same(model, std::size_t(6 - p + 1), p);
  }
  // A knot of the multiplicity of the degree: the pieces meet in a control point.
  Model model = curve::defaultModel();
  curve::insertPoint(model, 0.5);
  curve::insertPoint(model, 0.5);
  same(model, 4, 3);
  const auto segments = Evaluator(model).bezierSegments();
  CHECK((segments[1].points.back() - model.points[4]).norm() < 1e-9);
  // The other kinds.
  same(as(Type::Bezier), 1, 6);
  model = as(Type::RationalBezier);
  model.weights = {1, 2, 0.5, 3, 1, 0.25, 1};
  same(model, 1, 6);
  same(as(Type::Interpolating), 6, 3);
  same(as(Type::CatmullRom), 6, 3);
  CHECK(Evaluator(as(Type::PBezier)).bezierSegments().empty());
  CHECK(Evaluator(as(Type::PBSpline)).bezierSegments().empty());
  // A Bezier curve in Bezier form: its own points.
  const auto bezier = Evaluator(as(Type::Bezier)).bezierSegments();
  for (std::size_t i = 0; i < 7; ++i) CHECK((bezier[0].points[i] - curve::defaultModel().points[i]).norm() < 1e-8);
}

TEST_CASE("proximity curves: weighting functions, marks, and what they are plotted over") {
  for (Type type : {Type::PBezier, Type::PBSpline}) {
    Model model = as(type);
    const Evaluator evaluator(model);
    CHECK(evaluator.weighting(0.4).size() == 7);
    CHECK(evaluator.marks() == model.footpoints);
    CHECK(evaluator.marksAreFootpoints());
    CHECK(evaluator.domainLow() == 0.0);
    CHECK(evaluator.domainHigh() == 1.0);
    CHECK(evaluator.plotBasis(0.4) == evaluator.basis(0.4));
    CHECK(evaluator.pieceDegree() == 0);
    // Between the polygon and the smooth curve.
    Model polygon = model, smooth = model;
    polygon.proximity = 0;
    smooth.proximity = 1;
    const af::Vec3 a = Evaluator(polygon).point(0.3), b = Evaluator(smooth).point(0.3), c = evaluator.point(0.3);
    CHECK((c - a).norm() > 1.0);
    CHECK((c - b).norm() > 1.0);
    CHECK((c - a).norm() < (b - a).norm() + 1e-9);
  }
  Model model = as(Type::PBSpline);
  model.editKnots = true;
  CHECK(Evaluator(model).marks() == model.knots);
  CHECK_FALSE(Evaluator(model).marksAreFootpoints());
  // d = 1: the Bezier and the B-spline curve.
  Model one = as(Type::PBezier);
  one.proximity = 1;
  const Evaluator pBezier(one), bezier(as(Type::Bezier));
  Model two = as(Type::PBSpline);
  two.proximity = 1;
  const Evaluator pSpline(two), spline(curve::defaultModel());
  for (double t : kParameters) {
    CHECK((pBezier.point(t) - bezier.point(t)).norm() < 1e-7);
    CHECK((pSpline.point(t) - spline.point(t)).norm() < 1e-7);
  }
}

TEST_CASE("chamfered polygon: cubic pieces between the middles of the chamfers, C^1") {
  for (curve::OffsetRule rule : {curve::OffsetRule::Proportional, curve::OffsetRule::Equal})
    for (bool flat : {true, false}) {
      Model model = as(Type::Chamfer);
      curve::setPoints(model, scattered(7, 5, flat));
      model.chamferOffset = 0.2;
      model.offsetRule = rule;
      const Evaluator evaluator(model);
      const std::vector<af::Vec3>& V = model.points;
      const int n = model.n();
      const std::vector<curve::BezierSegment> pieces = evaluator.bezierSegments();
      REQUIRE(int(pieces.size()) == n);
      CHECK(evaluator.pieceDegree() == 3);
      for (int e = 0; e < n; ++e) {
        const curve::BezierSegment& piece = pieces[std::size_t(e)];
        REQUIRE(piece.points.size() == 4);
        CHECK(piece.from == doctest::Approx(double(e) / n));
        // The two marked points are on the edge, in order.
        const af::Vec3 edge = V[std::size_t(e) + 1] - V[std::size_t(e)];
        const double a = (piece.points[1] - V[std::size_t(e)]).dot(edge) / edge.squaredNorm();
        const double b = (piece.points[2] - V[std::size_t(e)]).dot(edge) / edge.squaredNorm();
        CHECK((V[std::size_t(e)] + a * edge - piece.points[1]).norm() < 1e-9);
        CHECK((V[std::size_t(e)] + b * edge - piece.points[2]).norm() < 1e-9);
        CHECK(a > 0);
        CHECK(a < b);
        CHECK(b < 1);
        if (rule == curve::OffsetRule::Proportional) {
          CHECK(a == doctest::Approx(0.2));
          CHECK(b == doctest::Approx(0.8));
        }
        if (e > 0) {
          const curve::BezierSegment& last = pieces[std::size_t(e) - 1];
          // The pieces meet in the middle of the chamfer, with one derivative.
          CHECK((piece.points[0] - 0.5 * (last.points[2] + piece.points[1])).norm() < 1e-9);
          CHECK(((piece.points[1] - piece.points[0]) - (last.points[3] - last.points[2])).norm() < 1e-9);
          if (rule == curve::OffsetRule::Equal) {
            // Both edges lose the same length at the corner.
            CHECK((piece.points[1] - V[std::size_t(e)]).norm() == doctest::Approx((last.points[2] - V[std::size_t(e)]).norm()));
          }
        }
      }
      CHECK(evaluator.marks().size() == std::size_t(2 * n + 6));  // every knot of the cubic
    }
}

TEST_CASE("chamfered polygon: the curvature is continuous if the offsets are proportional to the edges") {
  for (double f : {0.05, 0.2, 1.0 / 3, 0.45})
    for (curve::OffsetRule rule : {curve::OffsetRule::Proportional, curve::OffsetRule::Equal})
      for (bool flat : {true, false}) {
        CAPTURE(f);
        CAPTURE(int(rule));
        Model model = as(Type::Chamfer);
        curve::setPoints(model, scattered(9, 11, flat));
        model.chamferOffset = f;
        model.offsetRule = rule;
        const Evaluator evaluator(model);
        const std::vector<curve::Joint> joints = evaluator.joints();
        const std::vector<curve::BezierSegment> pieces = evaluator.bezierSegments();
        const int n = model.n();
        REQUIRE(int(joints.size()) == n - 1);
        double worst = 1;
        for (int e = 1; e < n; ++e) {
          const curve::Joint& joint = joints[std::size_t(e) - 1];
          CHECK(joint.t == doctest::Approx(double(e) / n));
          REQUIRE(joint.before > 0);
          REQUIRE(joint.after > 0);
          // The curvatures are those of the curve itself, on either side.
          const double h = 1e-9;
          CHECK(evaluator.frame(joint.t - h).curvature == doctest::Approx(joint.before).epsilon(1e-5));
          CHECK(evaluator.frame(joint.t + h).curvature == doctest::Approx(joint.after).epsilon(1e-5));
          // Their ratio is that of (what is left of the edge) / (what the
          // corner cuts off it), of the two edges.
          const curve::BezierSegment& A = pieces[std::size_t(e) - 1];
          const curve::BezierSegment& B = pieces[std::size_t(e)];
          const af::Vec3& corner = model.points[std::size_t(e)];
          const double mA = (A.points[2] - A.points[1]).norm(), dA = (A.points[2] - corner).norm();
          const double mB = (B.points[2] - B.points[1]).norm(), dB = (B.points[1] - corner).norm();
          CHECK(joint.before / joint.after == doctest::Approx((mA / dA) / (mB / dB)).epsilon(1e-9));
          if (rule == curve::OffsetRule::Equal) CHECK(joint.before / joint.after == doctest::Approx(mA / mB).epsilon(1e-9));
          worst = std::max({worst, joint.before / joint.after, joint.after / joint.before});
        }
        if (rule == curve::OffsetRule::Proportional) CHECK(worst < 1 + 1e-9);
        else CHECK(worst > 1.5);  // these edges are of quite different lengths
      }
  // No joints: a single edge, and the other kinds.
  Model model = as(Type::Chamfer);
  curve::setPoints(model, scattered(2));
  CHECK(Evaluator(model).joints().empty());
  CHECK(Evaluator(as(Type::BSpline)).joints().empty());
}

TEST_CASE("chamfered polygon: the offset 1/3 gives the uniform cubic B-spline curve") {
  // (Away from the ends, where the B-spline curve has no clamped knots.)
  Model model = as(Type::Chamfer);
  curve::setPoints(model, scattered(8, 4));
  model.chamferOffset = 1.0 / 3;
  const Evaluator evaluator(model);
  const std::vector<af::Vec3>& V = model.points;
  const int n = model.n();
  for (int e = 1; e + 1 < n; ++e)
    for (double s : {0.0, 0.3, 0.5, 0.9}) {
      // The piece of the uniform cubic B-spline with the points V_e-1 .. V_e+2.
      const double b0 = (1 - s) * (1 - s) * (1 - s) / 6, b1 = (3 * s * s * s - 6 * s * s + 4) / 6,
                   b2 = (-3 * s * s * s + 3 * s * s + 3 * s + 1) / 6, b3 = s * s * s / 6;
      const af::Vec3 expected = b0 * V[std::size_t(e) - 1] + b1 * V[std::size_t(e)] + b2 * V[std::size_t(e) + 1] + b3 * V[std::size_t(e) + 2];
      CHECK((evaluator.point((e + s) / n) - expected).norm() < 1e-9);
    }
}

TEST_CASE("chamfered polygon: coincident points, the limits of the offset, a point more") {
  Model model = as(Type::Chamfer);
  curve::setPoints(model, {{0, 0, 0}, {1, 0, 0}, {1, 0, 0}, {1, 2, 0}, {1, 2, 0}});
  for (curve::OffsetRule rule : {curve::OffsetRule::Proportional, curve::OffsetRule::Equal}) {
    model.offsetRule = rule;
    const Evaluator evaluator(model);
    for (double t : kParameters) CHECK(evaluator.point(t).allFinite());
    for (const curve::Joint& joint : evaluator.joints()) {
      CHECK(std::isfinite(joint.before));
      CHECK(std::isfinite(joint.after));
    }
    CHECK(std::isfinite(evaluator.frame(0.5).curvature));
  }
  model.chamferOffset = 0.5;
  CHECK_FALSE(curve::check(model).empty());
  model.chamferOffset = 0;
  CHECK_FALSE(curve::check(model).empty());
  model.chamferOffset = std::nan("");
  CHECK_FALSE(curve::check(model).empty());

  Model more = as(Type::Chamfer);
  const int n = more.n();
  const af::Vec3 expected = 0.75 * more.points[2] + 0.25 * more.points[3];
  CHECK(curve::insertPoint(more, 2.25 / n) == 3);
  CHECK(more.n() == n + 1);
  CHECK((more.points[3] - expected).norm() < 1e-9);
  CHECK(curve::check(more).empty());
  CHECK(curve::insertPoint(more, 0.0) == -1);
  CHECK(curve::insertPoint(more, 1.0) == -1);
}
