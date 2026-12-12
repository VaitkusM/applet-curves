// The curve model and what the interface does to it (curve/model.hh).
#include "helpers.hh"

using namespace helpers;

namespace {

// The greatest distance between two curves at many parameters.
double distance(const Model& a, const Model& b, int samples = 400) {
  const Evaluator ea(a), eb(b);
  double worst = 0;
  for (int i = 0; i <= samples; ++i) {
    const double t = double(i) / samples;
    worst = std::max(worst, (ea.point(t) - eb.point(t)).norm());
  }
  return worst;
}

}  // namespace

TEST_CASE("the default curve is that of the reference applet") {
  const Model model = curve::defaultModel();
  CHECK(curve::check(model).empty());
  CHECK(model.type == Type::BSpline);
  CHECK(model.n() == 6);
  CHECK(model.degree == 3);
  CHECK(model.knots == std::vector<double>{0, 0, 0, 0, 0.25, 0.5, 0.75, 1, 1, 1, 1});
  CHECK(model.points.front() == af::Vec3(-400, 0, 0));
  CHECK(model.points.back() == af::Vec3(0, 350, 0));
}

TEST_CASE("uniformKnots: clamped as the reference's createUniform, and not clamped") {
  // JS: createUniform(n, p): p + 1 zeros, m - 2p - 1 steps of 1 / (m - 2p), p + 1 ones; m = n + p + 1.
  for (int n = 1; n <= 12; ++n)
    for (int p = 1; p <= 10; ++p) {
      const int q = std::min(p, n), m = n + q + 1;
      const std::vector<double> knots = curve::uniformKnots(n, p);
      REQUIRE(int(knots.size()) == m + 1);
      for (int i = 0; i <= q; ++i) {
        CHECK(knots[std::size_t(i)] == 0.0);
        CHECK(knots[std::size_t(m - i)] == 1.0);
      }
      for (int i = 1; i <= m - 2 * q - 1; ++i)
        CHECK(knots[std::size_t(q + i)] == doctest::Approx(double(i) / (m - 2 * q)).epsilon(1e-15));
      const std::vector<double> open = curve::uniformKnots(n, p, false);
      REQUIRE(open.size() == knots.size());
      CHECK(open.front() == 0.0);
      CHECK(open.back() == 1.0);
      for (std::size_t i = 0; i + 1 < open.size(); ++i)
        CHECK(open[i + 1] - open[i] == doctest::Approx(1.0 / m).epsilon(1e-12));
    }
  CHECK(curve::greville({0, 0, 0, 0, 0.25, 0.5, 0.75, 1, 1, 1, 1}, 3, 7) ==
        std::vector<double>{0, 0.25 / 3, 0.25, 0.5, 0.75, 2.75 / 3, 1});
}

TEST_CASE("setType: every kind can be shown as every other, and evaluated") {
  for (Type from : kAllTypes)
    for (Type to : kAllTypes)
      for (int count : {2, 3, 4, 7, 12}) {
        CAPTURE(int(from));
        CAPTURE(int(to));
        CAPTURE(count);
        Model model = curve::defaultModel();
        model.points = scattered(count);
        model.weights.assign(model.points.size(), 1.0);
        curve::setType(model, Type::BSpline);  // (knots for this number of points)
        curve::setDegree(model, 3);
        curve::setType(model, from);
        REQUIRE(curve::check(model).empty());
        curve::setType(model, to);
        REQUIRE(curve::check(model).empty());
        const Evaluator evaluator(model);
        for (double t : kParameters) CHECK(evaluator.point(t).allFinite());
        if (curve::hasKnots(to)) CHECK(model.degree <= count - 1);
        if (curve::isProximity(to)) CHECK(model.baseCount == count);
      }
}

TEST_CASE("setType: knots are kept between the kinds they belong to") {
  Model model = curve::defaultModel();
  curve::moveKnot(model, 5, 0.6);
  const std::vector<double> knots = model.knots;
  curve::setType(model, Type::Nurbs);
  CHECK(model.knots == knots);
  curve::setType(model, Type::PBSpline);
  CHECK(model.knots == knots);
  CHECK(model.footpoints == curve::greville(knots, 3, 7));
  curve::setType(model, Type::BSpline);
  CHECK(model.knots == knots);
  // ... but not through a kind without them that changed the points.
  curve::setType(model, Type::Bezier);
  curve::elevateDegree(model);
  curve::setType(model, Type::BSpline);
  CHECK(model.knots == curve::uniformKnots(7, 3));
  // Knots that are not clamped are no knots of a P-B-spline.
  curve::setClamped(model, false);
  curve::setType(model, Type::PBSpline);
  CHECK(model.knots == curve::uniformKnots(7, 3));
  curve::setType(model, Type::BSpline);
  CHECK(model.knots == curve::uniformKnots(7, 3, false));
}

TEST_CASE("setDegree: within range, with uniform knots") {
  Model model = curve::defaultModel();
  CHECK_FALSE(curve::setDegree(model, 3));
  CHECK(curve::setDegree(model, 5));
  CHECK(model.knots == curve::uniformKnots(6, 5));
  CHECK(curve::setDegree(model, 99));
  CHECK(model.degree == 6);
  CHECK(curve::setDegree(model, 0));
  CHECK(model.degree == 1);
  // Moved knots are uniform again after "the same" degree is set.
  curve::setDegree(model, 3);
  curve::moveKnot(model, 5, 0.6);
  CHECK(curve::setDegree(model, 3));
  CHECK(model.knots == curve::uniformKnots(6, 3));
  // A Bezier curve has no degree to set.
  curve::setType(model, Type::Bezier);
  CHECK_FALSE(curve::setDegree(model, 2));
  // A P-B-spline gets its footpoints with the knots.
  curve::setType(model, Type::PBSpline);
  curve::insertPoint(model, 0.4);
  CHECK(model.baseCount == 7);
  CHECK(curve::setDegree(model, 2));
  CHECK(model.baseCount == 8);
  CHECK(model.footpoints == curve::greville(model.knots, 2, 8));
  CHECK(curve::check(model).empty());
}

TEST_CASE("Bezier: elevating the degree keeps the curve, reducing an elevated one gives it back") {
  for (Type type : {Type::Bezier, Type::RationalBezier}) {
    Model model = as(type);
    if (type == Type::RationalBezier) model.weights = {1, 2, 0.5, 3, 1, 0.25, 1};
    const Model original = model;
    REQUIRE(curve::elevateDegree(model));
    CHECK(model.n() == 7);
    CHECK(distance(model, original) < 1e-10);
    REQUIRE(curve::elevateDegree(model));
    CHECK(distance(model, original) < 1e-10);
    REQUIRE(curve::reduceDegree(model));
    REQUIRE(curve::reduceDegree(model));
    REQUIRE(model.n() == 6);
    for (std::size_t i = 0; i < model.points.size(); ++i) {
      CHECK((model.points[i] - original.points[i]).norm() < 1e-9);
      CHECK(model.weights[i] == doctest::Approx(original.weights[i]).epsilon(1e-10));
    }
  }
  // The limits.
  Model model = as(Type::Bezier);
  while (curve::elevateDegree(model)) {}
  CHECK(model.n() == curve::kMaxBezierDegree);
  while (curve::reduceDegree(model)) {}
  CHECK(model.n() == 1);
  CHECK(model.points.front() == af::Vec3(-400, 0, 0));
  CHECK((model.points.back() - af::Vec3(0, 350, 0)).norm() < 1e-9);
  // Other kinds have another notion of degree.
  model = curve::defaultModel();
  CHECK_FALSE(curve::elevateDegree(model));
  CHECK_FALSE(curve::reduceDegree(model));
}

TEST_CASE("Bezier: the reduction of the reference applet, by hand") {
  // n = 3 -> 2: Q0 = P0, Q2 = P3; forwards Q1 = (P1 - Q0 / 3) / (2 / 3), then
  // backwards, overwriting it: Q1 = (P2 - Q2 / 3) / (2 / 3).
  Model model = curve::defaultModel();
  model.points = {{0, 0, 0}, {1, 2, 0}, {3, 3, 0}, {6, 0, 0}};
  model.weights.assign(4, 1.0);
  curve::setType(model, Type::Bezier);
  REQUIRE(curve::reduceDegree(model));
  REQUIRE(model.n() == 2);
  CHECK(model.points[0] == af::Vec3(0, 0, 0));
  CHECK((model.points[1] - af::Vec3(1.5, 4.5, 0)).norm() < 1e-12);
  CHECK(model.points[2] == af::Vec3(6, 0, 0));
  // n = 4 -> 3: Q1 forwards from P1, Q2 backwards from P3.
  model.points = {{0, 0, 0}, {1, 2, 0}, {3, 3, 0}, {6, 0, 0}, {8, 4, 0}};
  model.weights.assign(5, 1.0);
  REQUIRE(curve::reduceDegree(model));
  CHECK((model.points[1] - af::Vec3(4.0 / 3, 8.0 / 3, 0)).norm() < 1e-12);  // (P1 - Q0 / 4) / (3 / 4)
  CHECK((model.points[2] - (af::Vec3(6, 0, 0) - af::Vec3(8, 4, 0) / 4) / 0.75).norm() < 1e-12);
}

TEST_CASE("B-spline, NURBS: inserting a knot keeps the curve") {
  for (Type type : {Type::BSpline, Type::Nurbs})
    for (bool clamped : {true, false})
      for (int p : {1, 2, 3, 5}) {
        CAPTURE(int(type));
        CAPTURE(clamped);
        CAPTURE(p);
        Model model = as(type);
        if (type == Type::Nurbs) model.weights = {1, 2, 0.5, 3, 1, 0.25, 1};
        curve::setDegree(model, p);
        curve::setClamped(model, clamped);
        const Model original = model;
        for (double t : {0.5, 0.31, 0.5, 0.87, 0.02}) {
          const int before = model.n();
          const int index = curve::insertPoint(model, t);
          if (index < 0) {
            CHECK(model.n() == before);
            continue;
          }
          CHECK(model.n() == before + 1);
          CHECK(curve::check(model).empty());
          CHECK(int(model.knots.size()) == model.n() + p + 2);
          CHECK(distance(model, original) < 1e-9);
        }
        CHECK(model.n() > original.n());
      }
}

TEST_CASE("B-spline: a knot is inserted until it has the multiplicity of the degree, and inside the domain") {
  Model model = curve::defaultModel();
  curve::setDegree(model, 2);
  CHECK(curve::insertPoint(model, 0.3) >= 0);
  CHECK(curve::insertPoint(model, 0.3) >= 0);
  CHECK(curve::insertPoint(model, 0.3) == -1);  // the third: refused
  CHECK(model.n() == 8);
  CHECK(std::count(model.knots.begin(), model.knots.end(), 0.3) == 2);
  // A knot that is there (the knots are 0.2, 0.4, ...) counts.
  CHECK(curve::insertPoint(model, 0.4) >= 0);
  CHECK(curve::insertPoint(model, 0.4) == -1);
  CHECK(model.n() == 9);
  CHECK(curve::insertPoint(model, 0.0) == -1);
  CHECK(curve::insertPoint(model, 1.0) == -1);
  CHECK(curve::insertPoint(model, -0.5) == -1);
  CHECK(curve::insertPoint(model, 1.5) == -1);
  CHECK(curve::insertPoint(model, std::nan("")) == -1);
  // A Bezier curve gets points by a higher degree.
  curve::setType(model, Type::Bezier);
  CHECK(curve::insertPoint(model, 0.5) == -1);
}

TEST_CASE("proximity curves: a footpoint more, with a point between its neighbours") {
  for (Type type : {Type::PBezier, Type::PBSpline}) {
    Model model = as(type);
    const Model original = model;
    const double t = 0.37;
    const int index = curve::insertPoint(model, t);
    REQUIRE(index >= 1);
    REQUIRE(model.n() == 7);
    CHECK(curve::check(model).empty());
    CHECK(model.footpoints[std::size_t(index)] == t);
    CHECK(model.baseCount == 7);  // the basis it starts from stays
    CHECK(model.knots == original.knots);
    const double before = original.footpoints[std::size_t(index) - 1], after = original.footpoints[std::size_t(index)];
    const double lm = (after - t) / (after - before);
    const af::Vec3 expected = lm * original.points[std::size_t(index) - 1] + (1 - lm) * original.points[std::size_t(index)];
    CHECK((model.points[std::size_t(index)] - expected).norm() < 1e-12);
    // With d = 0 the curve is its control polygon, which this keeps.
    Model polygon = model, was = original;
    polygon.proximity = was.proximity = 0;
    CHECK(distance(polygon, was) < 1e-9);
    // No second footpoint at the same place, or at an end.
    CHECK(curve::insertPoint(model, t) == -1);
    CHECK(curve::insertPoint(model, 0.0) == -1);
    CHECK(curve::insertPoint(model, 1.0) == -1);
    CHECK(model.n() == 7);
    const Evaluator evaluator(model);
    for (double u : kParameters) CHECK(sum(evaluator.basis(u)) == doctest::Approx(1.0).epsilon(1e-10));
  }
}

TEST_CASE("interpolating curves: a point more, on the curve") {
  for (Type type : {Type::Interpolating, Type::CatmullRom}) {
    Model model = as(type);
    const Evaluator evaluator(model);
    const double t = 0.4;
    const af::Vec3 at = evaluator.point(t);
    const auto& parameters = evaluator.parameters();
    const int index = curve::insertPoint(model, t, at, parameters);
    REQUIRE(index >= 1);
    CHECK(model.n() == 7);
    CHECK(model.points[std::size_t(index)] == at);
    CHECK(parameters[std::size_t(index) - 1] < t);
    CHECK(parameters[std::size_t(index)] > t);
    CHECK(curve::check(model).empty());
    // Not at a point that is there, nor without the parameters.
    CHECK(curve::insertPoint(model, 0.0, at, Evaluator(model).parameters()) == -1);
    CHECK(curve::insertPoint(model, 0.3, at) == -1);
  }
}

TEST_CASE("moveKnot, moveFootpoint: between the neighbours; the ends stay") {
  Model model = curve::defaultModel();  // knots 0 0 0 0 .25 .5 .75 1 1 1 1
  CHECK(curve::moveKnot(model, 5, 0.6) == 0.6);
  CHECK(curve::moveKnot(model, 5, 0.9) == doctest::Approx(0.75 - curve::kMinSpacing));
  CHECK(curve::moveKnot(model, 5, -3.0) == doctest::Approx(0.25 + curve::kMinSpacing));
  CHECK(curve::moveKnot(model, 4, 0.0) == doctest::Approx(curve::kMinSpacing));
  for (int fixed : {0, 1, 2, 3, 7, 8, 9, 10}) {
    const double was = model.knots[std::size_t(fixed)];
    CHECK(curve::moveKnot(model, fixed, 0.5) == was);
  }
  CHECK(curve::moveKnot(model, 5, std::nan("")) == model.knots[5]);
  CHECK(curve::check(model).empty());
  CHECK_THROWS_AS(curve::moveKnot(model, 11, 0.5), af::Error);
  CHECK_THROWS_AS(curve::moveKnot(model, -1, 0.5), af::Error);
  CHECK_THROWS_AS(curve::moveFootpoint(model, 1, 0.5), af::Error);

  // Not clamped: all but the first and the last move.
  curve::setClamped(model, false);
  CHECK(curve::moveKnot(model, 1, 0.05) == 0.05);
  CHECK(curve::moveKnot(model, 0, 0.05) == 0.0);
  CHECK(curve::moveKnot(model, 10, 0.5) == 1.0);
  CHECK(curve::check(model).empty());

  // A P-B-spline: its footpoints follow its knots.
  model = as(Type::PBSpline);
  curve::moveKnot(model, 4, 0.2);
  CHECK(model.footpoints == curve::greville(model.knots, 3, 7));
  CHECK(curve::moveFootpoint(model, 3, 0.45) == 0.45);
  CHECK(curve::moveFootpoint(model, 0, 0.2) == 0.0);
  CHECK(curve::moveFootpoint(model, 6, 0.2) == 1.0);
  CHECK(curve::moveFootpoint(model, 3, 5.0) == doctest::Approx(model.footpoints[4] - curve::kMinSpacing));
  CHECK(curve::check(model).empty());
  curve::setType(model, Type::Bezier);
  CHECK_THROWS_AS(curve::moveKnot(model, 4, 0.5), af::Error);
}

TEST_CASE("setWeight, setPoints, check") {
  Model model = as(Type::Nurbs);
  curve::setWeight(model, 2, 4.0);
  CHECK(model.weights[2] == 4.0);
  curve::setWeight(model, 2, 0.0);
  CHECK(model.weights[2] == 1e-3);
  curve::setWeight(model, 2, 1e9);
  CHECK(model.weights[2] == 1e3);
  CHECK_THROWS_AS(curve::setWeight(model, 7, 1.0), af::Error);
  CHECK_THROWS_AS(curve::setWeight(model, 0, std::nan("")), af::Error);

  for (Type type : kAllTypes) {
    Model m = as(type);
    curve::setPoints(m, scattered(4));
    CHECK(m.n() == 3);
    CHECK(curve::check(m).empty());
    curve::setPoints(m, scattered(2));
    CHECK(curve::check(m).empty());
    CHECK_THROWS_AS(curve::setPoints(m, scattered(1)), af::Error);
    CHECK_THROWS_AS(curve::setPoints(m, {{0, 0, 0}, {std::nan(""), 0, 0}}), af::Error);
    CHECK(m.n() == 1);
    if (curve::isBezier(type)) CHECK_THROWS_AS(curve::setPoints(m, scattered(22)), af::Error);
    else CHECK_NOTHROW(curve::setPoints(m, scattered(22)));
    CHECK(curve::check(m).empty());
  }

  // What check() finds.
  Model bad = curve::defaultModel();
  bad.knots[5] = 0.1;
  CHECK_FALSE(curve::check(bad).empty());
  bad = curve::defaultModel();
  bad.degree = 7;
  CHECK_FALSE(curve::check(bad).empty());
  bad = curve::defaultModel();
  bad.weights[1] = -1;
  CHECK_FALSE(curve::check(bad).empty());
  bad = curve::defaultModel();
  bad.points.resize(1);
  CHECK_FALSE(curve::check(bad).empty());
  bad = as(Type::PBezier);
  bad.footpoints[2] = bad.footpoints[1];
  CHECK_FALSE(curve::check(bad).empty());
  bad = as(Type::PBezier);
  bad.proximity = 1.5;
  CHECK_FALSE(curve::check(bad).empty());
  bad = as(Type::Interpolating);
  bad.splineOrder = 9;
  CHECK_FALSE(curve::check(bad).empty());
  CHECK_THROWS_AS(Evaluator{bad}, af::Error);
}
