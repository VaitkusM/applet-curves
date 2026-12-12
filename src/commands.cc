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

// The kinds by the names scripts use: those of the files, in ASCII.
constexpr std::array<const char*, curve::kTypes> kTypeNames{
    "bezier", "b-spline", "p-bezier", "p-bspline", "rational-bezier", "nurbs", "interpolating-spline", "catmull-rom"};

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
  j["t"] = t_;
  j["3d"] = mode3d_;
  j["problem"] = problem_;
  j["valid"] = evaluator_.has_value();
  if (evaluator_) {
    j["pieceDegree"] = evaluator_->pieceDegree();
    j["domain"] = {evaluator_->domainLow(), evaluator_->domainHigh()};
    j["parameters"] = evaluator_->parameters();
    j["marks"] = evaluator_->marks();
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
      "The curve and what is shown of it: {type, n, points, weights, degree, knots, clamped, proximity, "
      "footpoints, baseCount, editKnots, splineOrder, catmullRomOrder, knotPolicy, endRule, parameterization, t, "
      "3d, valid, problem, pieceDegree, domain, parameters, marks, show: {...}, inserted, marked, file}.",
      [reply](const af::Json&, const af::Arrays&) { return reply(); });

  af::commands().add(
      "curve.set",
      "Change the curve; any of {type: bezier|b-spline|p-bezier|p-bspline|rational-bezier|nurbs|"
      "interpolating-spline|catmull-rom, degree: p, bezierDegree: n (raises or lowers the degree), clamped, "
      "proximity, editKnots, splineOrder, catmullRomOrder, knotPolicy: natural|averaging|not-a-knot|uniform, "
      "endRule: shifted|reflected, parameterization: uniform|chordal|centripetal, t, 3d}. They are applied in this "
      "order; if the result cannot be evaluated, nothing changes. Returns what curve.info returns.",
      [this, reply](const af::Json& args, const af::Arrays&) {
        if (!args.is_object()) throw af::Error("the arguments must be an object");
        static constexpr const char* kKeys[] = {"type", "degree", "bezierDegree", "clamped", "proximity", "editKnots",
                                                "splineOrder", "catmullRomOrder", "knotPolicy", "endRule",
                                                "parameterization", "t", "3d"};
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
        });
        if (structural) inserted_.reset();
        t_ = t;
        if (spatial != mode3d_) set3D(spatial);
        showAtParameter();
        return reply();
      });

  af::commands().add(
      "curve.show",
      "Switch what is drawn: any of {marks (knots / footpoints on the curve), point (the moving point at t), fence "
      "(curvature comb), frame (Frenet frame), circle (osculating circle), weighting (plot the weighting functions "
      "of a proximity curve), segments (Bezier pieces), functions (the plot), grid: bool, resolution: 10..1000, "
      "fenceResolution: 10..600, fenceLength: 0..10, pointRadius: 1..20, thickness: 0.5..5}.",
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
      "Give the curve other points: {points: [[x, y, z], ...]} or an N x 3 array \"points\"; optionally {weights: "
      "[...]} (one per point, positive). The kind stays; knots and footpoints are set up anew if the number of "
      "points changes.",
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
      "curve.insert", "Add a point at the parameter {t} (default: the parameter of the moving point): a knot, a "
                      "footpoint, or a point of an interpolating curve. Fails if none can be added there.",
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
      "curve.knot", "Move a knot: {index, value}; it goes as far as its neighbours let it. Returns the value it "
                    "got as {value}, with what curve.info returns.",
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
      "curve.footpoint", "Move a footpoint of a proximity curve: {index, value}, as curve.knot.",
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
      "curve.weight", "Set the weight of a point: {index, weight} (kept within 0.001 .. 1000).",
      [this, reply](const af::Json& args, const af::Arrays&) {
        const int index = integer(args.at("index"), "index");
        const double weight = number(args.at("weight"), "weight");
        if (!(weight > 0)) throw af::Error("a weight must be positive");
        change([&](curve::Model& m) { curve::setWeight(m, index, weight); });
        return reply();
      });

  af::commands().add(
      "curve.eval",
      "The curve at {t} (default: the parameter of the moving point): {t, point, basis: [...], weighting: [...], "
      "tangent, normal, binormal, curvature, signedCurvature}.",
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
      "curve.sample", "The curve as a polygon: {count} points (default 101, 2 .. 100000) at equal steps of t, as "
                      "the array \"points\" (count x 3).",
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
      "curve.segments", "The polynomial pieces of the curve in Bezier form: {segments: [{from, to, points: [[x, y, "
                        "z], ...], weights: [...]}]} (none for proximity curves).",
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
      "curve.text", "The curve as the text \"Save curve\" writes: {text}. With {text: ...}: read a curve from such "
                    "a text instead (as a file dropped onto the applet).",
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
      "curve.open", "Open a bundled sample: {name} (see File > Samples); without a name: {samples: [...]}.",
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
      "curve.view", "Frame the curve in the view ({reset: true}); returns {x, y, w, h} of the view in pixels, and "
                    "{plot: {x, y, w, h}} of the plot of the functions if it is shown.",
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
      "curve.recent", "The recent files (File > Recent), most recent first: {files: [{name, sample, bytes}]}. "
                      "{open: index} opens one of them again, {clear: true} empties the list.",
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
