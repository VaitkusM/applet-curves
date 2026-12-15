// The text format of curves (curve/io.hh).
#include "helpers.hh"

using namespace helpers;

TEST_CASE("every kind is read back as it was written") {
  for (Type type : kAllTypes) {
    CAPTURE(int(type));
    Model model = as(type);
    model.proximity = 0.3125;
    model.splineOrder = 3;
    model.catmullRomOrder = 2;
    model.parameterization = curve::Parameterization::Chordal;
    model.knotPolicy = curve::KnotPolicy::NotAKnot;
    model.endRule = curve::EndRule::Reflected;
    model.chamferOffset = 0.1875;
    model.offsetRule = curve::OffsetRule::Equal;
    model.points[2] = af::Vec3(0.1, -1.0 / 3, 1e-7);
    if (curve::isRational(type)) model.weights = {1, 2, 0.5, 3, 1, 0.25, 1};
    if (type == Type::BSpline || type == Type::Nurbs) curve::moveKnot(model, 5, 0.6);
    if (curve::isProximity(type)) {
      curve::moveFootpoint(model, 2, 0.3);
      curve::insertPoint(model, 0.55);
    }
    REQUIRE(curve::check(model).empty());
    const std::string text = curve::write(model);
    const Model back = curve::read(text);
    CHECK(back.type == model.type);
    REQUIRE(back.points.size() == model.points.size());
    for (std::size_t i = 0; i < model.points.size(); ++i) CHECK(back.points[i] == model.points[i]);  // exactly
    if (curve::isRational(type)) CHECK(back.weights == model.weights);
    if (curve::hasKnots(type)) {
      CHECK(back.degree == model.degree);
      CHECK(back.knots == model.knots);
    }
    if (curve::isProximity(type)) {
      CHECK(back.proximity == model.proximity);
      CHECK(back.footpoints == model.footpoints);
      CHECK(back.baseCount == model.baseCount);
    }
    if (type == Type::Interpolating) {
      CHECK(back.splineOrder == 3);
      CHECK(back.knotPolicy == model.knotPolicy);
      CHECK(back.parameterization == model.parameterization);
    }
    if (type == Type::CatmullRom) {
      CHECK(back.catmullRomOrder == 2);
      CHECK(back.endRule == model.endRule);
      CHECK(back.parameterization == model.parameterization);
    }
    if (type == Type::Chamfer) {
      CHECK(back.chamferOffset == model.chamferOffset);
      CHECK(back.offsetRule == model.offsetRule);
    }
    CHECK(curve::write(back) == text);
    const Evaluator a(model), b(back);
    for (double t : kParameters) CHECK(a.point(t) == b.point(t));
  }
  // Knots that are not clamped.
  Model open = curve::defaultModel();
  curve::setClamped(open, false);
  const Model back = curve::read(curve::write(open));
  CHECK_FALSE(back.clamped);
  CHECK(back.knots == open.knots);
}

TEST_CASE("files of the reference applet are read") {
  // What its "Save curve" writes for the curve it starts with ...
  const Model spline = curve::read("TYPE B-spline\nP 3\nKNOT 0\nKNOT 0\nKNOT 0\nKNOT 0\nKNOT 0.25\nKNOT 0.5\nKNOT 0.75\n"
                                   "KNOT 1\nKNOT 1\nKNOT 1\nKNOT 1\nCP -400 0 0\nCP -200 300 0\nCP 0 0 0\nCP 200 0 0\n"
                                   "CP 300 200 0\nCP 200 350 0\nCP 0 350 0\n");
  CHECK(spline.type == Type::BSpline);
  CHECK(spline.clamped);
  CHECK(spline.points == curve::defaultModel().points);
  CHECK(spline.knots == curve::defaultModel().knots);
  // ... shown as a Bezier curve (with either spelling, and Windows line ends) ...
  for (const char* name : {"B\xC3\xA9zier", "Bezier"}) {
    const Model bezier = curve::read(std::string("TYPE ") + name + "\r\nCP 0 0 0\r\nCP 1 2 0\r\nCP 3 0 0\r\n");
    CHECK(bezier.type == Type::Bezier);
    CHECK(bezier.n() == 2);
    CHECK(curve::check(bezier).empty());
  }
  // ... as a P-Bezier curve: its footpoints are KNOT lines ...
  const Model pBezier = curve::read("TYPE P-Bezier\nD 0.5\nPD 2\nKNOT 0\nKNOT 0.4\nKNOT 1\nCP 0 0 0\nCP 1 2 0\nCP 3 0 0\n");
  CHECK(pBezier.type == Type::PBezier);
  CHECK(pBezier.footpoints == std::vector<double>{0, 0.4, 1});
  CHECK(pBezier.baseCount == 3);
  CHECK(pBezier.proximity == 0.5);
  // ... and as a P-B-spline: knots, and footpoints as PKNOT lines.
  const Model pSpline = curve::read("TYPE P-Bspline\nP 2\nD 0.25\nPD 3\nKNOT 0\nKNOT 0\nKNOT 0\nKNOT 0.5\nKNOT 1\nKNOT 1\n"
                                    "KNOT 1\nPKNOT 0\nPKNOT 0.25\nPKNOT 0.75\nPKNOT 1\nCP 0 0 0\nCP 1 2 0\nCP 3 0 0\nCP 4 4 0\n");
  CHECK(pSpline.type == Type::PBSpline);
  CHECK(pSpline.degree == 2);
  CHECK(pSpline.knots.size() == 7);
  CHECK(pSpline.footpoints == std::vector<double>{0, 0.25, 0.75, 1});
  CHECK(curve::check(pSpline).empty());
  // A B-spline file without knots gets uniform ones; unknown lines are skipped.
  const Model bare = curve::read("# a comment\nTYPE B-spline\nP 2\nFOO bar\n\nCP 0 0 0\nCP 1 2 0\nCP 3 0 0\nCP 4 4 0\n");
  CHECK(bare.knots == curve::uniformKnots(3, 2));
}

TEST_CASE("what is not a curve is refused, with a reason") {
  const auto fails = [](const char* text, const char* word) {
    try {
      curve::read(text);
      FAIL("read without an error: " << text);
    } catch (const af::Error& e) {
      CAPTURE(std::string(e.what()));
      CHECK(std::string(e.what()).find(word) != std::string::npos);
    }
  };
  fails("", "TYPE");
  fails("v 0 0 0\nv 1 0 0\nf 1 2 3\n", "TYPE");
  fails("TYPE Spiral\nCP 0 0 0\nCP 1 1 0\n", "Spiral");
  fails("TYPE B\xC3\xA9zier\nCP 0 0 0\n", "two points");
  fails("TYPE B\xC3\xA9zier\nCP 0 0\nCP 1 1 0\n", "CP needs 3");
  fails("TYPE B\xC3\xA9zier\nCP 0 0 x\nCP 1 1 0\n", "not a number");
  fails("TYPE B\xC3\xA9zier\nCP 0 0 inf\nCP 1 1 0\n", "not a number");
  fails("TYPE B-spline\nCP 0 0 0\nCP 1 1 0\n", "degree");
  fails("TYPE B-spline\nP 5\nCP 0 0 0\nCP 1 1 0\n", "degree");
  fails("TYPE B-spline\nP 1\nKNOT 0\nKNOT 1\nCP 0 0 0\nCP 1 1 0\n", "knots");
  fails("TYPE B-spline\nP 1\nKNOT 0\nKNOT 0\nKNOT 0.7\nKNOT 0.3\nKNOT 1\nKNOT 1\nCP 0 0 0\nCP 1 1 0\nCP 2 0 0\nCP 3 3 0\n", "knots");
  fails("TYPE P-Bezier\nKNOT 0\nKNOT 1\nCP 0 0 0\nCP 1 1 0\n", "proximity");
  fails("TYPE P-Bezier\nD 0.5\nKNOT 0\nKNOT 0.5\nCP 0 0 0\nCP 1 1 0\n", "footpoints");
  fails("TYPE NURBS\nP 1\nCP 0 0 0 1\nCP 1 1 0 -2\n", "weights");
  fails("TYPE Catmull-Rom\nK 9\nCP 0 0 0\nCP 1 1 0\n", "order");
  fails("TYPE Chamfer\nOFFSET 0.5\nCP 0 0 0\nCP 1 1 0\n", "offset");
  fails("TYPE Chamfer\nOFFSETS some\nCP 0 0 0\nCP 1 1 0\n", "some");
  fails("TYPE Catmull-Rom\nPARAM zigzag\nCP 0 0 0\nCP 1 1 0\n", "zigzag");
  fails("TYPE B\xC3\xA9zier\nCP 0 0 0\nCP 1 1 0\nCP 2 2 0\nCP 0 0 0\nCP 1 1 0\nCP 2 2 0\nCP 0 0 0\nCP 1 1 0\nCP 2 2 0\nCP 0 0 0\nCP 1 1 0\n"
        "CP 2 2 0\nCP 0 0 0\nCP 1 1 0\nCP 2 2 0\nCP 0 0 0\nCP 1 1 0\nCP 2 2 0\nCP 0 0 0\nCP 1 1 0\nCP 2 2 0\nCP 0 0 0\n", "degree");
}
