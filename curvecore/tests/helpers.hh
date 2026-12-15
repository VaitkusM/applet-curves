// What the tests share.
#pragma once

#include <curve/evaluator.hh>
#include <curve/io.hh>
#include <curve/model.hh>
#include <curve/pbasis.hh>

#include <doctest.h>

#include <cmath>
#include <numeric>
#include <random>
#include <vector>

namespace helpers {

using curve::Evaluator;
using curve::Model;
using curve::Type;

inline const std::vector<Type> kAllTypes{Type::Bezier,         Type::BSpline, Type::PBezier,       Type::PBSpline,
                                         Type::RationalBezier, Type::Nurbs,   Type::Interpolating, Type::CatmullRom,
                                         Type::Chamfer};

inline double sum(const std::vector<double>& values) { return std::accumulate(values.begin(), values.end(), 0.0); }

inline double maxDifference(const std::vector<double>& a, const std::vector<double>& b) {
  REQUIRE(a.size() == b.size());
  double worst = 0;
  for (std::size_t i = 0; i < a.size(); ++i) worst = std::max(worst, std::abs(a[i] - b[i]));
  return worst;
}

// The default curve shown as another kind.
inline Model as(Type type) {
  Model model = curve::defaultModel();
  curve::setType(model, type);
  return model;
}

// `count` points in the plane, not in any special position (the same for a seed).
inline std::vector<af::Vec3> scattered(int count, unsigned seed = 1, bool flat = true) {
  std::mt19937 random(seed);
  std::uniform_real_distribution<double> jitter(-0.4, 0.4);
  std::vector<af::Vec3> points;
  for (int i = 0; i < count; ++i)
    points.emplace_back(i + jitter(random), 2 * std::sin(0.9 * i) + jitter(random), flat ? 0.0 : jitter(random));
  return points;
}

// The parameters the tests look at: the ends, and some in between that are
// no knots of anything.
inline const std::vector<double> kParameters{0.0, 0.013, 0.1, 0.25, 1.0 / 3, 0.5, 0.61803, 0.75, 0.9, 0.999, 1.0};

// De Casteljau's algorithm, for a rational piece in homogeneous coordinates.
inline af::Vec3 evaluate(const curve::BezierSegment& segment, double s) {
  std::vector<Eigen::Vector4d> b;
  for (std::size_t i = 0; i < segment.points.size(); ++i) {
    const double w = segment.weights.empty() ? 1.0 : segment.weights[i];
    b.emplace_back(w * segment.points[i].x(), w * segment.points[i].y(), w * segment.points[i].z(), w);
  }
  for (std::size_t level = 1; level < b.size(); ++level)
    for (std::size_t i = 0; i + level < b.size(); ++i) b[i] = (1 - s) * b[i] + s * b[i + 1];
  return b[0].head<3>() / b[0].w();
}

}  // namespace helpers
