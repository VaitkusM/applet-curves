#include <curve/pbasis.hh>

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace curve {
namespace {

// (The comments "JS:" name what the code is a port of, in the reference
// applet's MeanBase.js; the variable names are kept so that the two can be
// read side by side.)

// JS: JSCAGD.PBase.getSide — the functions at an end of the curve.
std::vector<double> side(double t, std::size_t count) {
  std::vector<double> basis(count, 0.0);
  if (t == 0) basis.front() = 1;
  else if (t == 1) basis.back() = 1;
  return basis;
}

// JS: findSpanP — where u lies among `knots`, and how far into that span.
struct Span {
  std::size_t index;
  double alpha;
};
Span findSpan(const std::vector<double>& knots, double u) {
  for (std::size_t i = 0; i + 1 < knots.size(); ++i)
    if (u >= knots[i] && u < knots[i + 1]) return {i, (u - knots[i]) / (knots[i + 1] - knots[i])};
  return {knots.size() - 2, 1.0};
}

// The "distances" r_i(t) to the nodes u_i that have the given functions
// B_i (which sum to 1) as their second divided differences, halved — and
// from them the weighting functions f_i = r_i^2 - (u_i - t)^2.
// JS: the recursion at the head of every evalP... function.  `absolute`:
// the B-spline versions take |f_i|.
std::vector<double> weightingAtNodes(const std::vector<double>& nodes, const std::vector<double>& B, double t,
                                     bool absolute) {
  const std::size_t count = nodes.size();
  std::vector<double> r(count), func(count), b(count - 1);
  for (std::size_t i = 0; i + 1 < count; ++i) b[i] = 1 / (nodes[i + 1] - nodes[i]);
  func[0] = 0;
  r[0] = t;
  r[1] = (2 * B[0] - 1 + r[0] * b[0]) / b[0];
  func[1] = r[1] * r[1] - (nodes[1] - t) * (nodes[1] - t);
  for (std::size_t i = 1; i + 1 < count; ++i) {
    r[i + 1] = (2 * B[i] - r[i - 1] * b[i - 1] + (b[i - 1] + b[i]) * r[i]) / b[i];
    func[i + 1] = r[i + 1] * r[i + 1] - (nodes[i + 1] - t) * (nodes[i + 1] - t);
  }
  if (absolute)
    for (std::size_t i = 1; i < count; ++i) func[i] = std::abs(func[i]);
  return func;
}

// The blending functions of footpoints with weighting functions `func`:
// r_i = sqrt((u_i - t)^2 + d f_i), then half their second divided differences.
// JS: the tail of every evalP... function.
std::vector<double> blend(double t, const std::vector<double>& footpoints, const std::vector<double>& func,
                          double d) {
  const std::size_t count = footpoints.size();
  if (t == 0 || t == 1) return side(t, count);
  std::vector<double> r(count), b(count - 1), basis(count);
  for (std::size_t i = 0; i < count; ++i) {
    // (f_i is not negative, but for rounding: the reference takes the root
    // of what comes out, which can then be NaN.)
    const double square = (footpoints[i] - t) * (footpoints[i] - t) + func[i] * d;
    r[i] = std::sqrt(std::max(square, 0.0));
  }
  for (std::size_t i = 0; i + 1 < count; ++i) b[i] = 1 / (footpoints[i + 1] - footpoints[i]);
  basis[0] = (r[1] * b[0] - r[0] * b[0]) + 1;
  for (std::size_t i = 1; i + 1 < count; ++i)
    basis[i] = r[i - 1] * b[i - 1] + r[i + 1] * b[i] - (b[i - 1] + b[i]) * r[i];
  basis[count - 1] = (r[count - 2] * b[count - 2] - r[count - 1] * b[count - 2]) + 1;
  for (double& value : basis) value /= 2;
  return basis;
}

// JS: evalPBsplineNonUniform(...).func with the Greville abscissae as
// footpoints: the weighting functions of a B-spline basis at its own nodes.
std::vector<double> bsplineWeighting(double t, int p, const std::vector<double>& knots, int count,
                                     const std::vector<double>& nodes) {
  return weightingAtNodes(nodes, bsplines(knots, p, t), t, true);
  (void)count;
}

std::vector<double> grevilleOf(const std::vector<double>& knots, int p, int count) {
  std::vector<double> nodes(std::size_t(count), 0.0);
  for (int i = 0; i < count; ++i) {
    for (int j = 1; j <= p; ++j) nodes[std::size_t(i)] += knots[std::size_t(i + j)];
    nodes[std::size_t(i)] /= p;
  }
  return nodes;
}

}  // namespace

std::vector<double> bernstein(int n, double u) {
  // JS: JSCAGD.BernsteinBase.evalAll.
  std::vector<double> B(std::size_t(n) + 1, 0.0);
  const double u1 = 1.0 - u;
  B[0] = 1.0;
  for (int j = 1; j <= n; ++j) {
    double saved = 0.0;
    for (int k = 0; k < j; ++k) {
      const double temp = B[std::size_t(k)];
      B[std::size_t(k)] = saved + u1 * temp;
      saved = u * temp;
    }
    B[std::size_t(j)] = saved;
  }
  return B;
}

std::vector<double> bsplines(const std::vector<double>& knots, int p, double u) {
  const int count = int(knots.size()) - p - 1;
  std::vector<double> N(std::size_t(std::max(count, 0)), 0.0);
  if (count <= 0 || !(u >= knots.front()) || !(u <= knots.back())) return N;
  // The span of u: knots[s] <= u < knots[s + 1]; the last knot belongs to
  // the last span that is not empty.
  const int last = int(knots.size()) - 1;
  int s = int(std::upper_bound(knots.begin(), knots.end(), u) - knots.begin()) - 1;
  if (s >= last) {
    s = last - 1;
    while (s > 0 && knots[std::size_t(s)] == knots[std::size_t(s) + 1]) --s;
  }
  // The triangular scheme of Cox and de Boor over the p + 1 functions that
  // can be non-zero there, N_{s-p} .. N_s — those of them that exist.
  std::vector<double> local(std::size_t(p) + 1, 0.0), left(std::size_t(p) + 1), right(std::size_t(p) + 1);
  const auto knot = [&](int i) { return knots[std::size_t(std::clamp(i, 0, last))]; };
  local[0] = 1.0;
  for (int j = 1; j <= p; ++j) {
    left[std::size_t(j)] = u - knot(s + 1 - j);
    right[std::size_t(j)] = knot(s + j) - u;
    double saved = 0.0;
    for (int r = 0; r < j; ++r) {
      const double span = right[std::size_t(r) + 1] + left[std::size_t(j - r)];
      const double temp = span != 0 ? local[std::size_t(r)] / span : 0.0;
      local[std::size_t(r)] = saved + right[std::size_t(r) + 1] * temp;
      saved = left[std::size_t(j - r)] * temp;
    }
    local[std::size_t(j)] = saved;
  }
  for (int j = 0; j <= p; ++j) {
    const int i = s - p + j;
    if (i >= 0 && i < count) N[std::size_t(i)] = local[std::size_t(j)];
  }
  return N;
}

ProximityBasis proximityBezier(double t, const std::vector<double>& footpoints, double d, int baseCount) {
  // JS: JSCAGD.MeanBase.evalPBezierNonUniformMultidegree(u, knot, d, degree),
  // degree = baseCount.
  std::vector<double> nodes(static_cast<std::size_t>(baseCount));
  for (int i = 0; i < baseCount; ++i) nodes[std::size_t(i)] = double(i) / (baseCount - 1);
  const std::vector<double> func = weightingAtNodes(nodes, bernstein(baseCount - 1, t), t, false);
  // The weighting functions of the footpoints: between those of the nodes.
  ProximityBasis out;
  out.weighting.resize(footpoints.size());
  for (std::size_t i = 0; i < footpoints.size(); ++i) {
    const Span span = findSpan(nodes, footpoints[i]);
    out.weighting[i] = func[span.index] * (1 - span.alpha) + func[span.index + 1] * span.alpha;
  }
  out.basis = blend(t, footpoints, out.weighting, d);
  return out;
}

ProximityBasis proximityBSpline(double t, const std::vector<double>& footpoints, double d, int p,
                                const std::vector<double>& knots, int baseCount) {
  // JS: JSCAGD.MeanBase.evalPBsplineNonUniformHigherDegree(u, n, d, p, U,
  // footpoints), n = baseCount.
  const std::vector<double> gerville = grevilleOf(knots, p, baseCount);
  const std::vector<double> func = bsplineWeighting(t, p, knots, baseCount, gerville);

  // The same for the basis of a degree higher by one, on the knots with one
  // more 0 and 1: its nodes lie between those of this one.
  std::vector<double> newU;
  newU.reserve(knots.size() + 2);
  newU.push_back(0);
  newU.insert(newU.end(), knots.begin(), knots.end());
  newU.push_back(1);
  const std::vector<double> newgerville = grevilleOf(newU, p + 1, baseCount + 1);
  const std::vector<double> funcHigher = bsplineWeighting(t, p + 1, newU, baseCount + 1, newgerville);

  ProximityBasis out;
  out.weighting.resize(footpoints.size());
  for (std::size_t i = 0; i < footpoints.size(); ++i) {
    const Span spanFP = findSpan(gerville, footpoints[i]);
    const std::size_t k = spanFP.index;
    if (footpoints[i] <= newgerville[k + 1]) {
      const double a = (footpoints[i] - gerville[k]) / (newgerville[k + 1] - gerville[k]);
      out.weighting[i] = func[k] * (1 - a) + funcHigher[k + 1] * a;
    } else {
      const double a = (footpoints[i] - newgerville[k + 1]) / (-newgerville[k + 1] + gerville[k + 1]);
      out.weighting[i] = func[k + 1] * a + funcHigher[k + 1] * (1 - a);
    }
  }
  out.basis = blend(t, footpoints, out.weighting, d);
  return out;
}

}  // namespace curve
