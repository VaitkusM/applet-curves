// The blending functions (curve/pbasis.hh).
#include "helpers.hh"

#include <af/geom/spline.hh>

using namespace helpers;

TEST_CASE("bernstein: the polynomials of degree n") {
  CHECK(curve::bernstein(0, 0.3) == std::vector<double>{1.0});
  for (int n = 1; n <= 20; ++n)
    for (double u : kParameters) {
      const std::vector<double> B = curve::bernstein(n, u);
      REQUIRE(B.size() == std::size_t(n) + 1);
      CHECK(sum(B) == doctest::Approx(1.0).epsilon(1e-13));
      // B_i = C(n, i) u^i (1 - u)^(n - i)
      double binomial = 1;
      for (int i = 0; i <= n; ++i) {
        CHECK(B[std::size_t(i)] == doctest::Approx(binomial * std::pow(u, i) * std::pow(1 - u, n - i)).epsilon(1e-10));
        binomial = binomial * (n - i) / (i + 1);
      }
    }
}

TEST_CASE("bsplines: all functions over any knots, also outside the domain of a curve") {
  for (bool clamped : {true, false})
    for (int n = 1; n <= 9; ++n)
      for (int p = 1; p <= std::min(n, 6); ++p) {
        CAPTURE(clamped);
        CAPTURE(n);
        CAPTURE(p);
        std::vector<double> knots = curve::uniformKnots(n, p, clamped);
        // Not uniform: move the inner knots a little (keeping their order).
        for (std::size_t i = std::size_t(p) + 1; i + std::size_t(p) + 1 < knots.size(); ++i)
          knots[i] += 0.3 * std::sin(double(i)) * (knots[i + 1] - knots[i]);
        af::BSplineBasis basis;
        basis.degree = p;
        basis.knots = knots;
        REQUIRE(basis.count() == n + 1);
        for (int step = 0; step <= 200; ++step) {
          const double u = step / 200.0;
          const std::vector<double> N = curve::bsplines(knots, p, u);
          REQUIRE(N.size() == std::size_t(n) + 1);
          for (double value : N) CHECK(value >= -1e-15);
          if (u >= basis.lo() && u <= basis.hi()) {
            // Inside the domain: the framework's functions, which sum to 1.
            Eigen::MatrixXd local;
            const int span = basis.eval(u, 0, local);
            std::vector<double> expected(std::size_t(n) + 1, 0.0);
            for (int j = 0; j <= p; ++j) expected[std::size_t(span - p + j)] = local(0, j);
            CHECK(maxDifference(N, expected) < 1e-13);
            CHECK(sum(N) == doctest::Approx(1.0).epsilon(1e-13));
          } else {
            CHECK(sum(N) < 1.0);  // fewer functions than a full set
          }
        }
        // The ends of the knot vector, and beyond.
        CHECK(sum(curve::bsplines(knots, p, 0.0)) == doctest::Approx(clamped ? 1.0 : 0.0));
        CHECK(sum(curve::bsplines(knots, p, 1.0)) == doctest::Approx(clamped ? 1.0 : 0.0));
        CHECK(sum(curve::bsplines(knots, p, -0.1)) == 0.0);
        CHECK(sum(curve::bsplines(knots, p, 1.1)) == 0.0);
      }
  // Multiple knots.
  const std::vector<double> knots{0, 0, 0, 0, 0.5, 0.5, 0.5, 1, 1, 1, 1};
  CHECK(curve::bsplines(knots, 3, 0.5)[3] == doctest::Approx(1.0));
  CHECK(curve::bsplines(knots, 3, 1.0).back() == doctest::Approx(1.0));
}

namespace {

std::vector<double> hats(const std::vector<double>& nodes, double t) {
  std::vector<double> out(nodes.size(), 0.0);
  for (std::size_t i = 0; i + 1 < nodes.size(); ++i)
    if (t >= nodes[i] && t <= nodes[i + 1]) {
      const double a = (t - nodes[i]) / (nodes[i + 1] - nodes[i]);
      out[i] = 1 - a;
      out[i + 1] = a;
      break;
    }
  return out;
}

std::vector<double> equallySpaced(int count) {
  std::vector<double> u;
  for (int i = 0; i < count; ++i) u.push_back(double(i) / (count - 1));
  return u;
}

}  // namespace

TEST_CASE("P-Bezier: between the control polygon (d = 0) and the Bezier curve (d = 1)") {
  for (int n = 1; n <= 12; ++n) {
    CAPTURE(n);
    const std::vector<double> footpoints = equallySpaced(n + 1);
    for (double t : kParameters) {
      CAPTURE(t);
      const auto one = curve::proximityBezier(t, footpoints, 1.0, n + 1);
      CHECK(maxDifference(one.basis, curve::bernstein(n, t)) < 1e-10);
      const auto zero = curve::proximityBezier(t, footpoints, 0.0, n + 1);
      CHECK(maxDifference(zero.basis, hats(footpoints, t)) < 1e-12);
      for (double d : {0.05, 0.3, 0.5, 0.77}) {
        const auto between = curve::proximityBezier(t, footpoints, d, n + 1);
        CHECK(sum(between.basis) == doctest::Approx(1.0).epsilon(1e-11));
        REQUIRE(between.weighting.size() == footpoints.size());
        for (double f : between.weighting) CHECK(f >= -1e-12);
        CHECK(between.weighting.front() == 0.0);
      }
    }
  }
}

TEST_CASE("P-Bezier: any footpoints, and more footpoints than the basis it starts from") {
  // Seven footpoints over the Bernstein basis of degree 4.
  const std::vector<double> footpoints{0, 0.1, 0.37, 0.45, 0.6, 0.93, 1};
  for (int baseCount : {2, 3, 5, 7})
    for (double d : {0.0, 0.2, 0.5, 1.0})
      for (double t : kParameters) {
        const auto b = curve::proximityBezier(t, footpoints, d, baseCount);
        REQUIRE(b.basis.size() == footpoints.size());
        CHECK(sum(b.basis) == doctest::Approx(1.0).epsilon(1e-11));
        for (double value : b.basis) CHECK(std::isfinite(value));
        // The functions reproduce the footpoints: sum_i basis_i u_i = t (the
        // curve over the footpoints as "control points" is the parameter).
        double position = 0;
        for (std::size_t i = 0; i < footpoints.size(); ++i) position += b.basis[i] * footpoints[i];
        CHECK(position == doctest::Approx(t).epsilon(1e-10));
      }
  // The ends: the first and the last point.
  CHECK(curve::proximityBezier(0.0, footpoints, 0.4, 5).basis.front() == 1.0);
  CHECK(curve::proximityBezier(1.0, footpoints, 0.4, 5).basis.back() == 1.0);
  // Close to an end the functions come close to that.
  CHECK(curve::proximityBezier(1e-9, footpoints, 0.4, 5).basis.front() == doctest::Approx(1.0).epsilon(1e-6));
  CHECK(curve::proximityBezier(1 - 1e-9, footpoints, 0.4, 5).basis.back() == doctest::Approx(1.0).epsilon(1e-6));
}

TEST_CASE("P-B-spline: between the control polygon (d = 0) and the B-spline curve (d = 1)") {
  for (int n = 1; n <= 10; ++n)
    for (int p = 1; p <= std::min(n, 6); ++p) {
      CAPTURE(n);
      CAPTURE(p);
      std::vector<double> knots = curve::uniformKnots(n, p);
      for (std::size_t i = std::size_t(p) + 1; i + std::size_t(p) + 1 < knots.size(); ++i)
        knots[i] += 0.25 * std::cos(double(i)) * (knots[i + 1] - knots[i]);
      const std::vector<double> footpoints = curve::greville(knots, p, n + 1);
      for (double t : kParameters) {
        CAPTURE(t);
        const auto one = curve::proximityBSpline(t, footpoints, 1.0, p, knots, n + 1);
        CHECK(maxDifference(one.basis, curve::bsplines(knots, p, t)) < 1e-10);
        const auto zero = curve::proximityBSpline(t, footpoints, 0.0, p, knots, n + 1);
        CHECK(maxDifference(zero.basis, hats(footpoints, t)) < 1e-12);
        for (double d : {0.3, 0.5}) {
          const auto between = curve::proximityBSpline(t, footpoints, d, p, knots, n + 1);
          CHECK(sum(between.basis) == doctest::Approx(1.0).epsilon(1e-11));
          double position = 0;
          for (std::size_t i = 0; i < footpoints.size(); ++i) position += between.basis[i] * footpoints[i];
          CHECK(position == doctest::Approx(t).epsilon(1e-10));
        }
      }
    }
}

TEST_CASE("P-B-spline: footpoints moved, and more of them than the basis has functions") {
  const int p = 3, baseCount = 7;
  const std::vector<double> knots = curve::uniformKnots(baseCount - 1, p);
  std::vector<double> footpoints = curve::greville(knots, p, baseCount);
  footpoints[2] = 0.3;
  footpoints[4] = 0.7;
  footpoints.insert(footpoints.begin() + 3, 0.37);
  footpoints.insert(footpoints.begin() + 6, 0.8);
  REQUIRE(std::is_sorted(footpoints.begin(), footpoints.end()));
  for (double d : {0.0, 0.4, 1.0})
    for (double t : kParameters) {
      const auto b = curve::proximityBSpline(t, footpoints, d, p, knots, baseCount);
      REQUIRE(b.basis.size() == footpoints.size());
      REQUIRE(b.weighting.size() == footpoints.size());
      CHECK(sum(b.basis) == doctest::Approx(1.0).epsilon(1e-11));
      for (double value : b.basis) CHECK(std::isfinite(value));
      for (double f : b.weighting) CHECK(f >= 0.0);
    }
}
