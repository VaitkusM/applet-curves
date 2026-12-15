#include <curve/io.hh>

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <optional>
#include <string>
#include <vector>

namespace curve {
namespace {

constexpr std::array<const char*, kTypes> kTypeNames{
    "B\xC3\xA9zier", "B-spline", "P-Bezier", "P-Bspline", "Rational-Bezier", "NURBS", "Interpolating-spline",
    "Catmull-Rom", "Chamfer"};
constexpr std::array<const char*, 3> kParameterizations{"uniform", "chordal", "centripetal"};
constexpr std::array<const char*, 4> kPolicies{"natural", "averaging", "not-a-knot", "uniform"};
constexpr std::array<const char*, 2> kEndRules{"shifted", "reflected"};
constexpr std::array<const char*, 2> kOffsetRules{"proportional", "equal"};

// A number as short as it can be written and still read back exactly.
std::string number(double value) {
  char buffer[32];
  const auto end = std::to_chars(buffer, buffer + sizeof buffer, value).ptr;
  return std::string(buffer, end);
}

std::vector<std::string_view> tokens(std::string_view line) {
  std::vector<std::string_view> out;
  std::size_t at = 0;
  while (at < line.size()) {
    while (at < line.size() && (line[at] == ' ' || line[at] == '\t' || line[at] == '\r')) ++at;
    std::size_t end = at;
    while (end < line.size() && line[end] != ' ' && line[end] != '\t' && line[end] != '\r') ++end;
    if (end > at) out.push_back(line.substr(at, end - at));
    at = end;
  }
  return out;
}

double toNumber(std::string_view text, int line) {
  double value = 0;
  // (std::from_chars for double is not everywhere yet.)
  const std::string copy(text);
  char* end = nullptr;
  value = std::strtod(copy.c_str(), &end);
  if (copy.empty() || end != copy.c_str() + copy.size() || !std::isfinite(value))
    throw af::Error("line " + std::to_string(line) + ": '" + copy + "' is not a number");
  return value;
}

int toInteger(std::string_view text, int line) {
  const double value = toNumber(text, line);
  if (value != std::floor(value) || std::abs(value) > 1e6)
    throw af::Error("line " + std::to_string(line) + ": '" + std::string(text) + "' is not a whole number");
  return int(value);
}

template <std::size_t N>
int nameIndex(const std::array<const char*, N>& names, std::string_view name, int line, const char* what) {
  for (std::size_t i = 0; i < N; ++i)
    if (name == names[i]) return int(i);
  throw af::Error("line " + std::to_string(line) + ": unknown " + what + " '" + std::string(name) + "'");
}

}  // namespace

const char* typeName(Type type) { return kTypeNames[std::size_t(type)]; }

std::string write(const Model& model) {
  std::string out = std::string("TYPE ") + typeName(model.type) + "\n";
  const auto list = [&](const char* key, const std::vector<double>& values) {
    for (double value : values) out += std::string(key) + " " + number(value) + "\n";
  };
  switch (model.type) {
    case Type::BSpline:
    case Type::Nurbs:
      out += "P " + std::to_string(model.degree) + "\n";
      out += std::string("CLAMPED ") + (model.clamped ? "1" : "0") + "\n";
      list("KNOT", model.knots);
      break;
    case Type::PBSpline:
      out += "P " + std::to_string(model.degree) + "\n";
      out += "D " + number(model.proximity) + "\n";
      out += "PD " + std::to_string(model.baseCount - 1) + "\n";
      list("KNOT", model.knots);
      list("PKNOT", model.footpoints);
      break;
    case Type::PBezier:
      out += "D " + number(model.proximity) + "\n";
      out += "PD " + std::to_string(model.baseCount - 1) + "\n";
      list("KNOT", model.footpoints);
      break;
    case Type::Interpolating:
      out += "K " + std::to_string(model.splineOrder) + "\n";
      out += std::string("PARAM ") + kParameterizations[std::size_t(model.parameterization)] + "\n";
      out += std::string("KNOTS ") + kPolicies[std::size_t(model.knotPolicy)] + "\n";
      break;
    case Type::CatmullRom:
      out += "K " + std::to_string(model.catmullRomOrder) + "\n";
      out += std::string("PARAM ") + kParameterizations[std::size_t(model.parameterization)] + "\n";
      out += std::string("ENDS ") + kEndRules[std::size_t(model.endRule)] + "\n";
      break;
    case Type::Chamfer:
      out += "OFFSET " + number(model.chamferOffset) + "\n";
      out += std::string("OFFSETS ") + kOffsetRules[std::size_t(model.offsetRule)] + "\n";
      break;
    case Type::Bezier:
    case Type::RationalBezier:
      break;
  }
  const bool rational = isRational(model.type);
  for (std::size_t i = 0; i < model.points.size(); ++i) {
    const af::Vec3& p = model.points[i];
    out += "CP " + number(p.x()) + " " + number(p.y()) + " " + number(p.z());
    if (rational) out += " " + number(model.weights[i]);
    out += "\n";
  }
  return out;
}

Model read(std::string_view text) {
  std::optional<Type> type;
  std::optional<int> p, pd, k;
  std::optional<double> d;
  std::optional<bool> clamped;
  std::vector<double> knots, pknots, weights;
  std::vector<af::Vec3> points;
  Model model;  // (takes the settings as they are read; the rest follows below)

  int number = 0;
  std::size_t at = 0;
  while (at <= text.size()) {
    const std::size_t end = std::min(text.find('\n', at), text.size());
    const std::string_view line = text.substr(at, end - at);
    at = end + 1;
    ++number;
    const std::vector<std::string_view> token = tokens(line);
    if (token.empty()) continue;
    const std::string_view key = token[0];
    const auto need = [&](std::size_t count) {
      if (token.size() < count + 1)
        throw af::Error("line " + std::to_string(number) + ": " + std::string(key) + " needs " +
                        std::to_string(count) + (count == 1 ? " value" : " values"));
    };
    if (key == "TYPE") {
      need(1);
      type = token[1] == "Bezier" ? Type::Bezier : Type(nameIndex(kTypeNames, token[1], number, "kind of curve"));
    } else if (key == "P") {
      need(1);
      p = toInteger(token[1], number);
    } else if (key == "PD") {
      need(1);
      pd = toInteger(token[1], number);
    } else if (key == "K") {
      need(1);
      k = toInteger(token[1], number);
    } else if (key == "D") {
      need(1);
      d = toNumber(token[1], number);
    } else if (key == "CLAMPED") {
      need(1);
      clamped = toInteger(token[1], number) != 0;
    } else if (key == "KNOT") {
      need(1);
      knots.push_back(toNumber(token[1], number));
    } else if (key == "PKNOT") {
      need(1);
      pknots.push_back(toNumber(token[1], number));
    } else if (key == "PARAM") {
      need(1);
      model.parameterization = Parameterization(nameIndex(kParameterizations, token[1], number, "parameterization"));
    } else if (key == "KNOTS") {
      need(1);
      model.knotPolicy = KnotPolicy(nameIndex(kPolicies, token[1], number, "rule for the knots"));
    } else if (key == "ENDS") {
      need(1);
      model.endRule = EndRule(nameIndex(kEndRules, token[1], number, "rule for the ends"));
    } else if (key == "OFFSET") {
      need(1);
      model.chamferOffset = toNumber(token[1], number);
    } else if (key == "OFFSETS") {
      need(1);
      model.offsetRule = OffsetRule(nameIndex(kOffsetRules, token[1], number, "rule for the offsets"));
    } else if (key == "CP") {
      need(3);
      points.emplace_back(toNumber(token[1], number), toNumber(token[2], number), toNumber(token[3], number));
      weights.push_back(token.size() > 4 ? toNumber(token[4], number) : 1.0);
    }
  }
  if (!type) throw af::Error("not a curve file: it has no TYPE line");
  model.type = *type;
  model.points = std::move(points);
  model.weights = std::move(weights);
  const int n = model.n();
  if (n < 1) throw af::Error("a curve needs at least two points (CP lines)");

  if (hasKnots(*type)) {
    if (!p) throw af::Error("the file gives no degree (P)");
    model.degree = *p;
  }
  switch (*type) {
    case Type::BSpline:
    case Type::Nurbs:
      // Without knots (or with the wrong number of them): uniform ones, as
      // the reference applet has them after its degree was set.
      // (A file of the reference applet does not say whether its knots
      // are clamped: they tell.)
      model.clamped = clamped.value_or(knots.size() <= std::size_t(std::max(model.degree, 0)) ||
                                       knots[std::size_t(std::max(model.degree, 0))] == knots.front());
      if (int(knots.size()) == n + model.degree + 2) model.knots = std::move(knots);
      else if (knots.empty() && model.degree >= 1) model.knots = uniformKnots(n, model.degree, model.clamped);
      else throw af::Error("the file has " + std::to_string(knots.size()) + " knots; " +
                           std::to_string(n + model.degree + 2) + " fit its points and degree");
      break;
    case Type::PBSpline:
      model.baseCount = pd.value_or(n) + 1;
      model.knots = std::move(knots);
      model.footpoints = std::move(pknots);
      break;
    case Type::PBezier:
      model.baseCount = pd.value_or(n) + 1;
      model.footpoints = std::move(knots);
      break;
    case Type::Interpolating:
      if (k) model.splineOrder = *k;
      break;
    case Type::CatmullRom:
      if (k) model.catmullRomOrder = *k;
      break;
    case Type::Chamfer:
    case Type::Bezier:
    case Type::RationalBezier:
      break;
  }
  if (isProximity(*type)) {
    if (!d) throw af::Error("the file gives no proximity (D)");
    model.proximity = *d;
  }
  // What the kind does not use, as a change to another kind would set it up.
  if (!hasKnots(*type)) {
    model.degree = std::clamp(3, 1, std::min(n, kMaxDegree));
    model.knots = uniformKnots(n, model.degree);
  }
  if (!isProximity(*type)) {
    model.baseCount = n + 1;
    model.footpoints.resize(std::size_t(n) + 1);
    for (int i = 0; i <= n; ++i) model.footpoints[std::size_t(i)] = double(i) / n;
  }
  if (const std::string problem = check(model); !problem.empty()) throw af::Error("not a valid curve: " + problem);
  return model;
}

}  // namespace curve
