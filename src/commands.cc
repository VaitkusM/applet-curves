// The script commands of the applet (see README.md, "Scripting").
#include "curves.hh"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace curves {
namespace {

constexpr std::array<const char*, 3> kParameterizations{"uniform", "chordal", "centripetal"};
constexpr std::array<const char*, 4> kPolicies{"natural", "averaging", "not-a-knot", "uniform"};
constexpr std::array<const char*, 2> kEndRules{"shifted", "reflected"};
constexpr std::array<const char*, 2> kOffsetRules{"proportional", "equal"};

// The kinds by the names scripts use: those of the files, in ASCII.
constexpr std::array<const char*, curve::kTypes> kTypeNames{
    "bezier", "b-spline", "p-bezier", "p-bspline", "rational-bezier", "nurbs", "interpolating-spline", "catmull-rom",
    "chamfer"};

template <std::size_t N>
int indexOf(const std::array<const char*, N>& names, const af::Json& value, const char* what) {
  if (value.is_string()) {
    const std::string name = value.get<std::string>();
    for (std::size_t i = 0; i < N; ++i)
      if (name == names[i]) return int(i);
  }
  std::string known;
  for (const char* name : names) known += std::string(known.empty() ? "" : ", ") + name;
  throw af::Error(std::string("unknown ") + what + " " + value.dump() + " (one of: " + known + ")");
}

double number(const af::Json& value, const char* what) {
  if (!value.is_number()) throw af::Error(std::string(what) + " must be a number");
  const double x = value.get<double>();
  if (!std::isfinite(x)) throw af::Error(std::string(what) + " must be a finite number");
  return x;
}

int integer(const af::Json& value, const char* what) {
  if (!value.is_number_integer()) throw af::Error(std::string(what) + " must be a whole number");
  const std::int64_t x = value.get<std::int64_t>();
  if (x < -1000000 || x > 1000000) throw af::Error(std::string(what) + " is out of range");
  return int(x);
}

bool flag(const af::Json& value, const char* what) {
  if (!value.is_boolean()) throw af::Error(std::string(what) + " must be true or false");
  return value.get<bool>();
}

af::Json vec(const af::Vec3& p) { return af::Json::array({p.x(), p.y(), p.z()}); }

}  // namespace

af::Json Curves::stateJson() const {
  af::Json j;
  j["type"] = kTypeNames[std::size_t(model_.type)];
  j["file"] = fileName_;
  j["n"] = model_.n();
  j["points"] = af::Json::array();
  for (const af::Vec3& p : model_.points) j["points"].push_back(vec(p));
  j["weights"] = model_.weights;
  j["degree"] = model_.degree;
  j["knots"] = model_.knots;
  j["clamped"] = model_.clamped;
  j["proximity"] = model_.proximity;
  j["footpoints"] = model_.footpoints;
  j["baseCount"] = model_.baseCount;
  j["editKnots"] = model_.editKnots;
  j["splineOrder"] = model_.splineOrder;
  j["catmullRomOrder"] = model_.catmullRomOrder;
  j["knotPolicy"] = kPolicies[std::size_t(model_.knotPolicy)];
  j["endRule"] = kEndRules[std::size_t(model_.endRule)];
  j["parameterization"] = kParameterizations[std::size_t(model_.parameterization)];
  j["chamferOffset"] = model_.chamferOffset;
  j["offsetRule"] = kOffsetRules[std::size_t(model_.offsetRule)];
  j["t"] = t_;
  j["3d"] = mode3d_;
  j["problem"] = problem_;
  j["valid"] = evaluator_.has_value();
  if (evaluator_) {
    j["pieceDegree"] = evaluator_->pieceDegree();
    j["domain"] = {evaluator_->domainLow(), evaluator_->domainHigh()};
    j["parameters"] = evaluator_->parameters();
    j["marks"] = evaluator_->marks();
    j["joints"] = af::Json::array();
    for (const curve::Joint& joint : evaluator_->joints()) j["joints"].push_back({joint.t, joint.before, joint.after});
  }
  j["show"] = {{"marks", showMarks_},         {"point", showPoint_},       {"fence", showFence_},
               {"frame", showFrame_},         {"circle", showCircle_},     {"weighting", showWeighting_},
               {"segments", showSegments_},   {"functions", showPlot_},    {"grid", showGrid_}};
  j["inserted"] = inserted_ ? af::Json(*inserted_) : af::Json(nullptr);
  j["marked"] = controls_ && controls_->marked ? af::Json(*controls_->marked) : af::Json(nullptr);
  return j;
}

void Curves::addCommands() {
  const auto requireCurve = [this]() -> const curve::Evaluator& {
    if (!evaluator_) throw af::Error("the curve cannot be evaluated: " + problem_);
    return *evaluator_;
  };
  const auto reply = [this] {
    af::Reply r;
    r.result = stateJson();
    requestRedraw();
    return r;
  };

  af::commands().add(
      "curve.info",
      R"(Get the curve and what is shown of it. The commands that change the curve return the same.
Returns:
  type: string - the kind of curve, as curve.set takes it
  file: string - the name of the file it came from
  points: list of [x, y, z] - the control points, or the points interpolated
  n: integer - the number of points less one
  weights: list of numbers - one per point (used by the rational kinds)
  degree: integer - the degree p of the B-spline kinds
  knots: list of numbers - of the B-spline kinds
  clamped: true or false - whether a B-spline or NURBS curve ends at its end points
  proximity: number - d of the proximity kinds, from 0 to 1
  footpoints: list of numbers - of the proximity kinds, one per point
  baseCount: integer - the number of functions a proximity curve starts from
  editKnots: true or false - P-B-spline: the knots are edited, and the footpoints follow
  splineOrder: integer - k of the interpolating spline (degree 2k - 1)
  catmullRomOrder: integer - k of the Catmull-Rom curve (degree 2k + 1)
  knotPolicy, endRule, parameterization: strings - as curve.set takes them
  chamferOffset: number - the offset f of the chamfered polygon
  offsetRule: string - as curve.set takes it
  t: number - the parameter of the moving point, from 0 to 1
  3d: true or false - whether the curve is shown in space
  valid: true or false - whether the curve can be evaluated; if not, problem says why
  problem: string - empty for a valid curve
  pieceDegree: integer - the degree of its polynomial pieces (valid curves only, as the next three)
  domain: [low, high] - the knot interval the curve is defined over, which t from 0 to 1 covers
  parameters: list of numbers - the parameters of the points of an interpolating kind
  marks: list of numbers - the parameters marked on the curve (knots or footpoints)
  joints: list of [t, before, after] - chamfered polygon: where its pieces meet, with the curvature on either side (valid curves only; empty for the other kinds)
  show: object - what is drawn, with the true or false options of curve.show
  inserted: integer or nothing - the point added last
  marked: integer or nothing - the point marked in the picture)",
      [reply](const af::Json&, const af::Arrays&) { return reply(); });

  af::commands().add(
      "curve.set",
      R"(Change the kind of the curve and its settings. Only what is given changes, in the order below; if the result cannot be evaluated, or a setting does not belong to the kind of curve, it is an error and nothing changes.
Arguments (all optional):
  type: "bezier", "b-spline", "p-bezier", "p-bspline", "rational-bezier", "nurbs", "interpolating-spline", "catmull-rom" or "chamfer"
  degree: integer, 1 to the number of points less one, 10 at most - the degree p of the B-spline kinds
  bezierDegree: integer, 1 to 20 - the Bezier kinds: raises or lowers the degree, which changes the control points
  clamped: true or false - B-spline and NURBS
  proximity: number from 0 to 1 - the proximity kinds
  editKnots: true or false - P-B-spline: edit the knots instead of the footpoints
  splineOrder: integer, 1 to 4 - k of the interpolating spline
  catmullRomOrder: integer, 0 to 3 - k of the Catmull-Rom curve
  knotPolicy: "natural", "averaging", "not-a-knot" or "uniform" - the knots of the interpolating spline
  endRule: "shifted" or "reflected" - the ends of the Catmull-Rom curve
  parameterization: "uniform", "chordal" or "centripetal" - the parameters of interpolated points
  chamferOffset: number from 0.01 to 0.49 - chamfered polygon: the part of an edge a corner cuts off
  offsetRule: "proportional" or "equal" - chamfered polygon: a corner cuts the same part of both its edges, or the same length (that part of the shorter one)
  t: number from 0 to 1 - the parameter of the moving point
  3d: true or false - show the curve in space
Returns: what curve.info returns, after the change.
Example: {"type": "catmull-rom", "catmullRomOrder": 2, "parameterization": "chordal"}
Example: {"type": "chamfer", "chamferOffset": 0.25, "offsetRule": "equal"}
Example: {"t": 0.25})",
      [this, reply](const af::Json& args, const af::Arrays&) {
        if (!args.is_object()) throw af::Error("the arguments must be an object");
        static constexpr const char* kKeys[] = {"type", "degree", "bezierDegree", "clamped", "proximity", "editKnots",
                                                "splineOrder", "catmullRomOrder", "knotPolicy", "endRule",
                                                "parameterization", "chamferOffset", "offsetRule", "t", "3d"};
        for (const auto& [key, value] : args.items())
          if (std::find_if(std::begin(kKeys), std::end(kKeys), [&](const char* k) { return key == k; }) == std::end(kKeys))
            throw af::Error("unknown setting '" + key + "'");
        // Everything is read before anything changes.
        const double t = args.contains("t") ? number(args["t"], "t") : t_;
        if (!(t >= 0 && t <= 1)) throw af::Error("t must be in [0, 1]");
        const bool spatial = args.contains("3d") ? flag(args["3d"], "3d") : mode3d_;
        const bool structural = args.contains("type") || args.contains("degree") || args.contains("bezierDegree");
        change([&](curve::Model& m) {
          if (args.contains("type")) curve::setType(m, curve::Type(indexOf(kTypeNames, args["type"], "kind of curve")));
          if (args.contains("degree")) {
            if (!curve::hasKnots(m.type)) throw af::Error("this kind of curve has no degree p (see bezierDegree, splineOrder)");
            const int p = integer(args["degree"], "degree");
            if (p < 1 || p > std::min(m.n(), curve::kMaxDegree)) throw af::Error("the degree must be between 1 and the number of points less one (10 at most)");
            curve::setDegree(m, p);
          }
          if (args.contains("bezierDegree")) {
            if (!curve::isBezier(m.type)) throw af::Error("bezierDegree is for the Bezier kinds");
            const int degree = integer(args["bezierDegree"], "bezierDegree");
            if (degree < 1 || degree > curve::kMaxBezierDegree) throw af::Error("bezierDegree must be between 1 and 20");
            while (m.n() < degree && curve::elevateDegree(m)) {}
            while (m.n() > degree && curve::reduceDegree(m)) {}
            if (m.n() != degree) throw af::Error("the degree cannot be changed to that");
          }
          if (args.contains("clamped")) {
            if (m.type != curve::Type::BSpline && m.type != curve::Type::Nurbs) throw af::Error("clamped is for B-spline and NURBS curves");
            curve::setClamped(m, flag(args["clamped"], "clamped"));
          }
          if (args.contains("proximity")) {
            const double d = number(args["proximity"], "proximity");
            if (!(d >= 0 && d <= 1)) throw af::Error("the proximity must be in [0, 1]");
            m.proximity = d;
          }
          if (args.contains("editKnots")) m.editKnots = flag(args["editKnots"], "editKnots");
          if (args.contains("splineOrder")) {
            const int k = integer(args["splineOrder"], "splineOrder");
            if (k < 1 || k > curve::kMaxSplineOrder) throw af::Error("splineOrder must be between 1 and 4");
            m.splineOrder = k;
          }
          if (args.contains("catmullRomOrder")) {
            const int k = integer(args["catmullRomOrder"], "catmullRomOrder");
            if (k < 0 || k > curve::kMaxCatmullRomOrder) throw af::Error("catmullRomOrder must be between 0 and 3");
            m.catmullRomOrder = k;
          }
          if (args.contains("knotPolicy")) m.knotPolicy = curve::KnotPolicy(indexOf(kPolicies, args["knotPolicy"], "rule for the knots"));
          if (args.contains("endRule")) m.endRule = curve::EndRule(indexOf(kEndRules, args["endRule"], "rule for the ends"));
          if (args.contains("parameterization"))
            m.parameterization = curve::Parameterization(indexOf(kParameterizations, args["parameterization"], "parameterization"));
          if (args.contains("chamferOffset")) {
            const double f = number(args["chamferOffset"], "chamferOffset");
            if (!(f >= curve::kMinChamferOffset && f <= curve::kMaxChamferOffset)) throw af::Error("chamferOffset must be between 0.01 and 0.49");
            m.chamferOffset = f;
          }
          if (args.contains("offsetRule")) m.offsetRule = curve::OffsetRule(indexOf(kOffsetRules, args["offsetRule"], "rule for the offsets"));
        });
        if (structural) inserted_.reset();
        t_ = t;
        if (spatial != mode3d_) set3D(spatial);
        showAtParameter();
        return reply();
      });

  af::commands().add(
      "curve.show",
      R"(Switch what is drawn, and how finely. Only what is given changes.
Arguments (all optional):
  marks: true or false - the knots or footpoints, on the curve
  point: true or false - the moving point at t
  fence: true or false - the curvature comb
  frame: true or false - the Frenet frame at the moving point
  circle: true or false - the osculating circle there
  weighting: true or false - plot the weighting functions of a proximity curve instead of its basis
  segments: true or false - the Bezier pieces of the curve
  functions: true or false - the plot of the functions
  grid: true or false
  resolution: integer, 10 to 1000 - points the curve is drawn with
  fenceResolution: integer, 10 to 600 - teeth of the curvature comb
  fenceLength: number from 0 to 10 - their length
  pointRadius: number from 1 to 20 - of the control points, in pixels
  thickness: number from 0.5 to 5 - of the curve
Returns: what curve.info returns.
Example: {"fence": true, "fenceLength": 2, "segments": true})",
      [this, reply](const af::Json& args, const af::Arrays&) {
        if (!args.is_object()) throw af::Error("the arguments must be an object");
        const struct {
          const char* key;
          bool* value;
        } flags[] = {{"marks", &showMarks_},         {"point", &showPoint_},     {"fence", &showFence_},
                     {"frame", &showFrame_},         {"circle", &showCircle_},   {"weighting", &showWeighting_},
                     {"segments", &showSegments_},   {"functions", &showPlot_},  {"grid", &showGrid_}};
        static constexpr const char* kNumbers[] = {"resolution", "fenceResolution", "fenceLength", "pointRadius", "thickness"};
        for (const auto& [key, value] : args.items()) {
          const bool known = std::any_of(std::begin(flags), std::end(flags), [&](const auto& f) { return key == f.key; }) ||
                             std::any_of(std::begin(kNumbers), std::end(kNumbers), [&](const char* k) { return key == k; });
          if (!known) throw af::Error("unknown setting '" + key + "'");
        }
        // Read everything, then set it.
        std::vector<std::pair<bool*, bool>> values;
        for (const auto& f : flags)
          if (args.contains(f.key)) values.emplace_back(f.value, flag(args[f.key], f.key));
        const auto within = [&](const char* key, double low, double high, double current) {
          if (!args.contains(key)) return current;
          const double x = number(args[key], key);
          if (x < low || x > high) throw af::Error(std::string(key) + " is out of range");
          return x;
        };
        const double resolution = within("resolution", 10, 1000, resolution_);
        const double fenceResolution = within("fenceResolution", 10, 600, fenceResolution_);
        const double fenceLength = within("fenceLength", 0, 10, fenceLength_);
        const double pointRadius = within("pointRadius", 1, 20, pointRadius_);
        const double thickness = within("thickness", 0.5, 5, thickness_);
        for (const auto& [target, value] : values) *target = value;
        resolution_ = int(resolution);
        fenceResolution_ = int(fenceResolution);
        fenceLength_ = fenceLength;
        pointRadius_ = float(pointRadius);
        thickness_ = float(thickness);
        plotDirty_ = true;
        showCurve();
        return reply();
      });

  af::commands().add(
      "curve.points",
      R"(Give the curve other points. Its kind stays; knots and footpoints are set up anew if the number of points changes.
Arguments:
  points: list of [x, y, z] or [x, y] - the points, unless the array points is sent
  weights: list of numbers above 0, optional - one per point
Arrays (instead of the argument points):
  points: N x 3 numbers
Returns: what curve.info returns, after the change.
Example: {"points": [[0, 0], [1, 2], [3, 2], [4, 0]]}
Example: {"weights": [1, 2, 2, 1]} + points)",
      [this, reply](const af::Json& args, const af::Arrays& arrays) {
        std::vector<af::Vec3> points;
        if (arrays.has("points")) {
          points = arrays.points("points");
        } else {
          if (!args.contains("points") || !args["points"].is_array()) throw af::Error("give points: [[x, y, z], ...]");
          for (const af::Json& p : args["points"]) {
            if (!p.is_array() || (p.size() != 2 && p.size() != 3)) throw af::Error("a point is [x, y] or [x, y, z]");
            points.emplace_back(number(p[0], "a coordinate"), number(p[1], "a coordinate"),
                                p.size() == 3 ? number(p[2], "a coordinate") : 0.0);
          }
        }
        std::vector<double> weights;
        if (args.contains("weights")) {
          if (!args["weights"].is_array()) throw af::Error("weights must be a list of numbers");
          for (const af::Json& w : args["weights"]) weights.push_back(number(w, "a weight"));
          if (weights.size() != points.size()) throw af::Error("there must be one weight per point");
          for (double w : weights)
            if (!(w > 0)) throw af::Error("the weights must be positive");
        }
        change([&](curve::Model& m) {
          curve::setPoints(m, points);
          for (std::size_t i = 0; i < weights.size(); ++i) curve::setWeight(m, int(i), weights[i]);
        });
        inserted_.reset();
        editor.clear();
        return reply();
      });

  af::commands().add(
      "curve.insert", R"(Add a point to the curve at a parameter. It is a knot for the B-spline kinds (the shape stays), a footpoint for the proximity kinds, a point of the curve for the interpolating kinds; the Bezier kinds take none (see bezierDegree of curve.set). An error if none can be added there.
Arguments:
  t: number from 0 to 1, optional - default: the parameter of the moving point
Returns: what curve.info returns, after the change, and
  index: integer - the place of the new knot, footpoint or point
Example: {"t": 0.4})",
      [this, reply, requireCurve](const af::Json& args, const af::Arrays&) {
        const curve::Evaluator& curve = requireCurve();
        const double t = args.contains("t") ? number(args["t"], "t") : t_;
        if (!(t >= 0 && t <= 1)) throw af::Error("t must be in [0, 1]");
        const af::Vec3 at = curve.point(t);
        const std::vector<double> parameters = curve.parameters();
        int index = -1;
        change([&](curve::Model& m) {
          index = curve::insertPoint(m, t, at, parameters);
          if (index < 0) throw af::Error("no point can be added at this parameter");
        });
        inserted_ = model_.type == curve::Type::BSpline || model_.type == curve::Type::Nurbs ? std::nullopt : std::optional<int>(index);
        af::Reply r = reply();
        r.result["index"] = index;
        return r;
      });

  af::commands().add(
      "curve.knot", R"(Move a knot of a B-spline kind. It goes as far as its neighbours let it; the knots at a clamped end do not move.
Arguments:
  index: integer - which of curve.info's knots, counted from 0
  value: number - where it should go
Returns: what curve.info returns, after the change, and
  value: number - where it went
Example: {"index": 4, "value": 0.3})",
      [this, reply](const af::Json& args, const af::Arrays&) {
        const int index = integer(args.at("index"), "index");
        const double value = number(args.at("value"), "value");
        double got = 0;
        change([&](curve::Model& m) { got = curve::moveKnot(m, index, value); });
        af::Reply r = reply();
        r.result["value"] = got;
        return r;
      });

  af::commands().add(
      "curve.footpoint", R"(Move a footpoint of a proximity curve (p-bezier, p-bspline). It goes as far as its neighbours let it; the first and the last stay at 0 and 1.
Arguments:
  index: integer - which of curve.info's footpoints, counted from 0
  value: number - where it should go
Returns: what curve.info returns, after the change, and
  value: number - where it went
Example: {"index": 1, "value": 0.3})",
      [this, reply](const af::Json& args, const af::Arrays&) {
        const int index = integer(args.at("index"), "index");
        const double value = number(args.at("value"), "value");
        double got = 0;
        change([&](curve::Model& m) { got = curve::moveFootpoint(m, index, value); });
        af::Reply r = reply();
        r.result["value"] = got;
        return r;
      });

  af::commands().add(
      "curve.weight", R"(Set the weight of a point (the rational kinds use it).
Arguments:
  index: integer - the point, counted from 0
  weight: number above 0 - kept within 0.001 and 1000
Returns: what curve.info returns, after the change.
Example: {"index": 1, "weight": 2.5})",
      [this, reply](const af::Json& args, const af::Arrays&) {
        const int index = integer(args.at("index"), "index");
        const double weight = number(args.at("weight"), "weight");
        if (!(weight > 0)) throw af::Error("a weight must be positive");
        change([&](curve::Model& m) { curve::setWeight(m, index, weight); });
        return reply();
      });

  af::commands().add(
      "curve.eval",
      R"(Evaluate the curve at a parameter.
Arguments:
  t: number from 0 to 1, optional - default: the parameter of the moving point
Returns:
  t: number - the parameter
  point: [x, y, z]
  basis: list of numbers - the value of each point's basis function there
  weighting: list of numbers - of each weighting function (proximity kinds)
  tangent, normal, binormal: [x, y, z] - the Frenet frame
  curvature, signedCurvature: numbers
Example: {"t": 0.25})",
      [this, requireCurve](const af::Json& args, const af::Arrays&) {
        const curve::Evaluator& curve = requireCurve();
        const double t = args.contains("t") ? number(args["t"], "t") : t_;
        if (!(t >= 0 && t <= 1)) throw af::Error("t must be in [0, 1]");
        const curve::Frame frame = curve.frame(t);
        af::Reply r;
        r.result = {{"t", t},
                    {"point", vec(curve.point(t))},
                    {"basis", curve.basis(t)},
                    {"weighting", curve.weighting(t)},
                    {"tangent", vec(frame.tangent)},
                    {"normal", vec(frame.normal)},
                    {"binormal", vec(frame.binormal)},
                    {"curvature", frame.curvature},
                    {"signedCurvature", frame.signedCurvature}};
        return r;
      });

  af::commands().add(
      "curve.sample", R"(Get points of the curve at equal steps of the parameter.
Arguments:
  count: integer, 2 to 100000, optional - how many (default 101)
Returns:
  count: integer
Returns arrays:
  points: count x 3 numbers
Example: {"count": 200})",
      [requireCurve](const af::Json& args, const af::Arrays&) {
        const curve::Evaluator& curve = requireCurve();
        const int count = args.contains("count") ? integer(args["count"], "count") : 101;
        if (count < 2 || count > 100000) throw af::Error("count must be between 2 and 100000");
        const std::vector<af::Vec3> points = curve.sample(count);
        af::Reply r;
        r.result = {{"count", count}};
        r.arrays.addPoints("points", points);
        return r;
      });

  af::commands().add(
      "curve.segments", R"(Get the polynomial pieces of the curve in Bezier form.
Returns:
  segments: a list with, for each piece, from and to (the ends of its parameter interval), points (a list of [x, y, z], its Bezier points) and weights (a list of numbers); empty for the proximity kinds)",
      [requireCurve](const af::Json&, const af::Arrays&) {
        const curve::Evaluator& curve = requireCurve();
        af::Reply r;
        r.result["segments"] = af::Json::array();
        for (const curve::BezierSegment& segment : curve.bezierSegments()) {
          af::Json points = af::Json::array();
          for (const af::Vec3& p : segment.points) points.push_back(vec(p));
          r.result["segments"].push_back({{"from", segment.from}, {"to", segment.to}, {"points", points}, {"weights", segment.weights}});
        }
        return r;
      });

  af::commands().add(
      "curve.text", R"(Get the curve as text, or read a curve from text. The text is what "Save curve" writes: a line TYPE with the kind, a line CP x y z per point, and the settings of the kind.
Arguments:
  text: string, optional - a curve to read, as a file dropped onto the applet would be
Returns:
  text: string - the curve (after reading, the one read)
Example: {"text": "TYPE Bezier\nCP 0 0 0\nCP 1 2 0\nCP 3 2 0\nCP 4 0 0\n"})",
      [this](const af::Json& args, const af::Arrays&) {
        if (args.contains("text")) {
          if (!args["text"].is_string()) throw af::Error("text must be a string");
          load(af::File{"curve.txt", args["text"].get<std::string>()}, false, false);
        }
        af::Reply r;
        r.result = {{"text", curve::write(model_)}};
        requestRedraw();
        return r;
      });

  af::commands().add(
      "curve.open", R"(Open one of the bundled samples, or list them.
Arguments:
  name: string, optional - a sample: "default.txt", "bezier.txt", "nurbs-circle.txt", "p-bspline.txt", "interpolating.txt", "catmull-rom.txt" or "chamfer.txt"
Returns: with a name what curve.info returns; without one
  samples: list of strings - the names
Example: {"name": "nurbs-circle.txt"})",
      [this, reply](const af::Json& args, const af::Arrays&) {
        if (!args.contains("name")) {
          af::Reply r;
          r.result["samples"] = af::Json::array();
          for (const char* sample : kSamples) r.result["samples"].push_back(sample);
          return r;
        }
        if (!args["name"].is_string()) throw af::Error("name must be a string");
        const std::string name = args["name"].get<std::string>();
        if (std::find_if(std::begin(kSamples), std::end(kSamples), [&](const char* s) { return name == s; }) == std::end(kSamples))
          throw af::Error("there is no sample '" + name + "'");
        const auto file = af::platform::readData(AF_DATA_DIR, name);
        if (!file) throw af::Error("Missing sample " + name);
        load(*file, true);
        return reply();
      });

  af::commands().add(
      "curve.view", R"(Get where the curve and the plot are on the page. Optionally frame the curve first.
Arguments:
  reset: true or false, optional - frame the curve in the view first
Returns:
  x, y, w, h: numbers - the rectangle of the view, in logical pixels from the top left
  plot: object with x, y, w, h - the rectangle of the plot of the functions, if it is shown
Example: {"reset": true})",
      [this](const af::Json& args, const af::Arrays&) {
        if (args.value("reset", false)) resetView();
        af::Reply r;
        r.result = {{"x", view.rect.x}, {"y", view.rect.y}, {"w", view.rect.w}, {"h", view.rect.h}};
        if (showPlot_ && plotRect_.w > 0)
          r.result["plot"] = {{"x", plotRect_.x}, {"y", plotRect_.y}, {"w", plotRect_.w}, {"h", plotRect_.h}};
        requestRedraw();
        return r;
      });

  af::commands().add(
      "curve.recent", R"(Get the recent files (File > Recent; twenty at most). Optionally open one, take one off the list, or empty the list.
Arguments:
  open: integer, optional - open that file of the list again, counted from 0
  remove: integer, optional - take that file off the list, counted from 0
  clear: true or false, optional - empty the list
Returns:
  files: a list, most recent first, with for each file its name, sample (true for a bundled sample) and bytes (its size)
Example: {"open": 0})",
      [this](const af::Json& args, const af::Arrays&) {
        if (args.contains("open")) {
          const int index = integer(args["open"], "open");
          if (index < 0 || std::size_t(index) >= recent_.entries().size()) throw af::Error("there is no such recent file");
          const af::RecentFiles::Entry entry = recent_.entries()[std::size_t(index)];  // (opening reorders the list)
          if (entry.sample) {
            const auto file = af::platform::readData(AF_DATA_DIR, entry.name);
            if (!file) throw af::Error("Missing sample " + entry.name);
            load(*file, true);
          } else {
            load(af::File{entry.name, entry.data});
          }
        } else if (args.contains("remove")) {
          const int index = integer(args["remove"], "remove");
          if (index < 0 || std::size_t(index) >= recent_.entries().size()) throw af::Error("there is no such recent file");
          recent_.remove(std::size_t(index));
        } else if (args.value("clear", false)) {
          recent_.clear();
        }
        af::Reply r;
        r.result["files"] = af::Json::array();
        for (const af::RecentFiles::Entry& entry : recent_.entries())
          r.result["files"].push_back({{"name", entry.name}, {"sample", entry.sample}, {"bytes", entry.data.size()}});
        requestRedraw();
        return r;
      });
}

}  // namespace curves
