// Menus, the sidebar, the plot of the blending functions with its knot strip.
#include "curves.hh"

#include <algorithm>
#include <cfloat>
#include <cmath>

namespace curves {
namespace {

constexpr const char* kHelp =
    "Mouse\n"
    "  drag a control point to move it\n"
    "  drag elsewhere (or with the right button): pan     wheel: zoom\n"
    "  in 3D: drag rotates, a click on a point shows its arrows\n"
    "  double-click a slider to type its value\n"
    "\n"
    "Keys\n"
    "  D or +  /  A or -   degree up / down (proximity curves: proximity;\n"
    "                       interpolating curves: the order k; chamfered\n"
    "                       polygon: the offset)\n"
    "  Right or F  /  Left or B   parameter t up / down\n"
    "  G  grid     P  picture of the curve     S  picture of the functions\n"
    "\n"
    "Curves\n"
    "  B\xC3\xA9zier, B-spline, rational B\xC3\xA9zier and NURBS curves are defined by "
    "their control points; the knots of the spline kinds can be dragged in the "
    "strip under the blending functions. P-B\xC3\xA9zier and P-B-spline curves lie "
    "between their control polygon (proximity 0) and the B\xC3\xA9zier or B-spline "
    "curve (proximity 1); the strip shows their footpoints. Interpolating "
    "splines and Catmull-Rom splines pass through their points. A chamfered "
    "polygon has a cubic piece per edge between its cut corners: the pieces "
    "share a derivative where they meet, and with offsets proportional to the "
    "edges also the curvature (see the curvature fence).\n"
    "\n"
    "Files\n"
    "  \"Save curve\" writes a text file that File > Open (or a drop onto the "
    "page) reads again; the files of the Curves applet of I. Kovacs are read "
    "as well.\n"
    "\n"
    "Scripting\n"
    "  Everything here can also be done by commands, from Python, Julia or "
    "JavaScript. In the browser, add ?python to the address of the page for a "
    "Python console in which app is this applet; app.help() says how a command "
    "is called and lists them, app.help(\"curve.set\") describes one with its "
    "arguments and an example.";

constexpr const char* kPolicyLabels[] = {"Natural (at the points)", "Averaged (de Boor)", "Not-a-knot", "Uniform"};
constexpr const char* kParameterizationLabels[] = {"Uniform", "Chordal", "Centripetal"};
constexpr const char* kEndLabels[] = {"Shifted (first / last k+2 points)", "Reflected points"};
constexpr const char* kOffsetLabels[] = {"Proportional", "Equal"};

// The colour of the i-th blending function: around the colour wheel in
// steps of a fifth, as in the reference (hsl(0.2 i, 100 %, 43 %)).
af::Vec3 functionColor(int i) {
  const double h = 0.2 * i - std::floor(0.2 * i), s = 1.0, l = 0.43;
  const double q = l < 0.5 ? l * (1 + s) : l + s - l * s, p = 2 * l - q;
  const auto channel = [&](double t) {
    if (t < 0) t += 1;
    if (t > 1) t -= 1;
    if (t < 1.0 / 6) return p + (q - p) * 6 * t;
    if (t < 1.0 / 2) return q;
    if (t < 2.0 / 3) return p + (q - p) * (2.0 / 3 - t) * 6;
    return p;
  };
  return {channel(h + 1.0 / 3), channel(h), channel(h - 1.0 / 3)};
}

bool sliderDouble(const char* label, double& value, double low, double high, const char* format = "%.3f") {
  return ImGui::SliderScalar(label, ImGuiDataType_Double, &value, &low, &high, format, ImGuiSliderFlags_AlwaysClamp);
}

template <std::size_t N>
bool combo(const char* label, int& value, const char* const (&items)[N]) {
  return ImGui::Combo(label, &value, items, int(N));
}

}  // namespace

void Curves::gui() {
  // Frame the curve: its points, a little room around them.
  if (fitFrames_ > 0 && controls_) {
    --fitFrames_;
    af::Box3 box = controls_->bounds();
    box.extend(curveLine_->bounds());
    if (!box.empty()) {
      view.fit(box);
      if (view.flat) {
        // (fit() frames a sphere; a drawing can come closer.)
        const af::Vec3 size = box.size();
        const double wanted = 1.25 * std::max({size.x() / std::max(view.rect.w, 1.0f),
                                               size.y() / std::max(view.rect.h, 1.0f), 1e-9});
        const double now = view.worldPerPixel(view.camera.target);
        if (now > 0) view.camera.distance *= wanted / now;
      }
      // The grid is part of what is seen, also from the side.
      view.camera.sceneRadius = std::max(view.camera.sceneRadius, 1500.0 + (view.camera.target).norm());
    }
    requestRedraw();
  }
  applyLook();
  menuBar();
  sidebar();
  if (showHelp_) {
    ImGui::SetNextWindowSize(ImVec2(460, 0), ImGuiCond_FirstUseEver);
    if (ImGui::Begin("Help", &showHelp_)) ImGui::TextWrapped("%s", kHelp);
    ImGui::End();
  }
}

void Curves::menuBar() {
  if (!ImGui::BeginMainMenuBar()) return;
  if (ImGui::BeginMenu("File")) {
    // The desktop build has no file dialog: files are dropped onto the window.
    const bool dialog = af::platform::hasFileDialog();
    if (ImGui::MenuItem("Open...", "Ctrl+O", false, dialog))
      af::platform::openFile(".txt", [this](af::File file) { open(file); });
    if (!dialog) ImGui::TextDisabled("(drop files onto the window)");
    if (ImGui::BeginMenu("Samples")) {
      for (const char* sample : kSamples)
        if (ImGui::MenuItem(sample)) openSample(sample);
      ImGui::EndMenu();
    }
    // The files opened lately, here and in earlier sessions (af/recent.hh).
    if (ImGui::BeginMenu("Recent", !recent_.entries().empty())) {
      std::optional<af::RecentFiles::Entry> chosen;  // opened after the loop: opening reorders the list
      std::optional<std::size_t> removed;            // likewise
      for (std::size_t i = 0; i < recent_.entries().size(); ++i) {
        const af::RecentFiles::Entry& entry = recent_.entries()[i];
        ImGui::PushID(int(i));
        // (A button does not close the menu: several can be removed in a row.)
        if (ImGui::SmallButton("x")) removed = i;
        ImGui::SetItemTooltip("Remove from this list");
        ImGui::SameLine();
        if (ImGui::MenuItem(entry.name.c_str(), entry.sample ? "sample" : nullptr)) chosen = entry;
        ImGui::PopID();
      }
      if (removed) recent_.remove(*removed);
      ImGui::Separator();
      if (ImGui::MenuItem("Clear this list")) recent_.clear();
      ImGui::SetItemTooltip("The list, with the files in it, is kept on this computer between sessions:\n"
                            "in the browser's storage for this page, or in a configuration folder on the desktop.");
      ImGui::EndMenu();
      if (chosen) {
        if (chosen->sample) openSample(chosen->name);
        else open(af::File{chosen->name, chosen->data});
      }
    }
    ImGui::Separator();
    if (ImGui::MenuItem("Save curve")) saveCurve();
    // The pictures are taken when this frame is complete.
    if (ImGui::MenuItem("Save picture of the curve", "P")) snapshotCurve();
    if (ImGui::MenuItem("Save picture of the functions", "S", false, showPlot_)) snapshotPlot();
    ImGui::EndMenu();
  }
  if (ImGui::BeginMenu("View")) {
    if (ImGui::MenuItem("Reset view")) resetView();
    ImGui::MenuItem("Grid", "G", &showGrid_);
    bool spatial = mode3d_;
    if (ImGui::MenuItem("3D", nullptr, &spatial)) set3D(spatial);
    ImGui::EndMenu();
  }
  if (ImGui::MenuItem("Help")) showHelp_ = !showHelp_;
  ImGui::EndMainMenuBar();
}

void Curves::sidebar() {
  if (!beginSidebar("Curves")) return;
  typeControls();
  plotSection();
  advancedSection();
  optionsSection();
  endSidebar();
}

void Curves::typeControls() {
  int type = int(model_.type);
  if (ImGui::Combo("Curve type", &type, kTypeLabels.data(), int(kTypeLabels.size()))) setType(curve::Type(type));
  if (!problem_.empty()) {
    ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.0f, 0.45f, 0.35f, 1.0f));
    ImGui::TextWrapped("%s", problem_.c_str());
    ImGui::PopStyleColor();
  }
  const int n = model_.n();

  if (curve::hasKnots(model_.type)) {
    int p = model_.degree;
    const int most = std::min(n, curve::kMaxDegree);
    ImGui::BeginDisabled(most <= 1);
    if (ImGui::SliderInt("Degree (p)", &p, 1, std::max(most, 1), "%d", ImGuiSliderFlags_AlwaysClamp) && p != model_.degree) {
      inserted_.reset();
      tryChange([&](curve::Model& m) { curve::setDegree(m, p); });
    }
    ImGui::EndDisabled();
    ImGui::SetItemTooltip("The knots become uniform when the degree changes (keys: D / A)");
  }
  if (model_.type == curve::Type::BSpline || model_.type == curve::Type::Nurbs) {
    bool clamped = model_.clamped;
    if (ImGui::Checkbox("Clamped knots", &clamped)) tryChange([&](curve::Model& m) { curve::setClamped(m, clamped); });
    ImGui::SetItemTooltip("Clamped: the end knots are repeated, and the curve starts and ends at its first and\n"
                          "last control point. Otherwise all knots are single (and uniform, until they are\n"
                          "dragged), and the curve runs over the middle part of them only.");
  }
  if (curve::isBezier(model_.type)) {
    int degree = n;
    if (ImGui::SliderInt("Degree (n)", &degree, 1, curve::kMaxBezierDegree, "%d", ImGuiSliderFlags_AlwaysClamp) && degree != n) {
      inserted_.reset();
      tryChange([&](curve::Model& m) {
        while (m.n() < degree && curve::elevateDegree(m)) {}
        while (m.n() > degree && curve::reduceDegree(m)) {}
      });
    }
    ImGui::SetItemTooltip("Raising the degree keeps the curve; lowering it does not, in general (keys: D / A)");
  }
  if (curve::isProximity(model_.type)) {
    double d = model_.proximity;
    if (sliderDouble("Proximity", d, 0.0, 1.0, "%.2f")) tryChange([&](curve::Model& m) { m.proximity = d; });
    ImGui::SetItemTooltip("0: the control polygon; 1: the B\xC3\xA9zier or B-spline curve (keys: D / A)");
  }
  if (model_.type == curve::Type::PBSpline) {
    bool knots = model_.editKnots;
    // (The footpoints follow the knots only while there is one per function
    // of the basis: until a point is inserted.)
    ImGui::BeginDisabled(model_.baseCount != n + 1);
    if (ImGui::Checkbox("B-spline knots / footpoints", &knots)) tryChange([&](curve::Model& m) { m.editKnots = knots; });
    ImGui::EndDisabled();
    ImGui::SetItemTooltip("What the strip under the functions edits: the knots of the B-spline basis\n"
                          "(the footpoints follow, as their Greville abscissae), or the footpoints.");
  }
  if (curve::isRational(model_.type)) {
    if (controls_->marked) {
      const int index = int(*controls_->marked);
      double weight = model_.weights[std::size_t(index)];
      const double low = 0.05, high = 20.0;
      const std::string label = "Weight of point " + std::to_string(index);
      if (ImGui::SliderScalar(label.c_str(), ImGuiDataType_Double, &weight, &low, &high, "%.3f",
                              ImGuiSliderFlags_Logarithmic | ImGuiSliderFlags_AlwaysClamp))
        tryChange([&](curve::Model& m) { curve::setWeight(m, index, weight); });
    } else {
      ImGui::TextDisabled("Click a control point to set its weight.");
    }
    const bool plain = std::all_of(model_.weights.begin(), model_.weights.end(), [](double w) { return w == 1.0; });
    ImGui::BeginDisabled(plain);
    if (ImGui::Button("Reset weights")) tryChange([](curve::Model& m) { m.weights.assign(m.points.size(), 1.0); });
    ImGui::EndDisabled();
  }
  if (model_.type == curve::Type::Interpolating) {
    int k = model_.splineOrder;
    if (ImGui::SliderInt("Order (k)", &k, 1, curve::kMaxSplineOrder, "%d", ImGuiSliderFlags_AlwaysClamp) && k != model_.splineOrder)
      tryChange([&](curve::Model& m) { m.splineOrder = k; });
    ImGui::SetItemTooltip("A spline of degree 2k - 1 with 2k - 2 continuous derivatives\n(k = 2: the cubic spline; keys: D / A)");
    int policy = int(model_.knotPolicy);
    if (combo("Knots", policy, kPolicyLabels)) tryChange([&](curve::Model& m) { m.knotPolicy = curve::KnotPolicy(policy); });
    ImGui::SetItemTooltip("Natural: knots at the parameters of the points; the derivatives k .. 2k-2 vanish at the ends.\n"
                          "Averaged: every knot is the mean of 2k-1 consecutive parameters.\n"
                          "Not-a-knot: knots at the parameters, but for the k-1 next to each end.\n"
                          "Uniform: equally spaced knots (they may not fit unevenly spaced points).");
  }
  if (model_.type == curve::Type::CatmullRom) {
    int k = model_.catmullRomOrder;
    if (ImGui::SliderInt("Order (k)", &k, 0, curve::kMaxCatmullRomOrder, "%d", ImGuiSliderFlags_AlwaysClamp) && k != model_.catmullRomOrder)
      tryChange([&](curve::Model& m) { m.catmullRomOrder = k; });
    ImGui::SetItemTooltip("Pieces of degree 2k + 1 with k continuous derivatives\n(k = 1: the classic cubic; k = 0: the polygon; keys: D / A)");
    int ends = int(model_.endRule);
    if (combo("Ends", ends, kEndLabels)) tryChange([&](curve::Model& m) { m.endRule = curve::EndRule(ends); });
    ImGui::SetItemTooltip("Near an end there are no points on one side for the polynomials the curve is\n"
                          "blended from: they use the first (last) k+2 points instead, or points\n"
                          "continued past the end by reflection in the end point.");
  }
  if (model_.type == curve::Type::Chamfer) {
    double f = model_.chamferOffset;
    if (sliderDouble("Offset (f)", f, curve::kMinChamferOffset, curve::kMaxChamferOffset))
      tryChange([&](curve::Model& m) { m.chamferOffset = std::clamp(f, curve::kMinChamferOffset, curve::kMaxChamferOffset); });
    ImGui::SetItemTooltip("How much of its two edges a corner cuts off. Every edge gets one cubic piece,\n"
                          "from the middle of one cut to the middle of the next\n"
                          "(1/3, proportional: the uniform cubic B-spline curve; keys: D / A)");
    int rule = int(model_.offsetRule);
    if (combo("Offsets", rule, kOffsetLabels)) tryChange([&](curve::Model& m) { m.offsetRule = curve::OffsetRule(rule); });
    ImGui::SetItemTooltip("Proportional (to the edge): a corner cuts the part f off each of its edges.\n"
                          "Equal (at a corner): it cuts the same length off both, f times the shorter one.\n"
                          "The pieces share their first derivative either way. With proportional offsets\n"
                          "they share their curvature too; with equal ones the curvatures on the two sides\n"
                          "of a corner are in the ratio of what is left of its two edges.");
    if (evaluator_) {
      // The largest ratio of the curvatures on the two sides of a joint.
      double worst = 1;
      bool any = false;
      for (const curve::Joint& joint : evaluator_->joints()) {
        if (!(joint.before > 0 && joint.after > 0)) continue;
        worst = std::max({worst, joint.before / joint.after, joint.after / joint.before});
        any = true;
      }
      ImGui::PushStyleColor(ImGuiCol_Text, ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
      if (!any) ImGui::TextWrapped("No joints with curvature.");
      else if (worst < 1 + 1e-9) ImGui::TextWrapped("Curvature at the joints: continuous.");
      else ImGui::TextWrapped("Curvature at the joints: jumps by a factor of up to %.3g.", worst);
      ImGui::PopStyleColor();
    }
  }
  if (curve::isInterpolating(model_.type)) {
    int how = int(model_.parameterization);
    if (combo("Parameters", how, kParameterizationLabels))
      tryChange([&](curve::Model& m) { m.parameterization = curve::Parameterization(how); });
    ImGui::SetItemTooltip("The parameters at which the curve passes through its points: equally spaced,\n"
                          "by the distances of the points, or by the square roots of the distances.");
    if (evaluator_) {
      const int wanted = model_.type == curve::Type::Interpolating ? 2 * model_.splineOrder - 1 : 2 * model_.catmullRomOrder + 1;
      if (evaluator_->pieceDegree() != wanted)
        ImGui::TextDisabled("Degree %d: too few points for degree %d.", evaluator_->pieceDegree(), wanted);
      else
        ImGui::TextDisabled("Degree %d.", wanted);
    }
  }
}

void Curves::updatePlot() {
  plotDirty_ = false;
  plotLines_.clear();
  plotRange_ = {0.0, 1.0};
  if (!evaluator_) return;
  const curve::Evaluator& curve = *evaluator_;
  plotIsWeighting_ = showWeighting_ && curve::isProximity(model_.type);

  // Where the functions are sampled: evenly, and at their knots, where they
  // may have corners.
  constexpr int kSamples = 400;
  std::vector<double> xs;
  for (int i = 0; i <= kSamples; ++i) xs.push_back(double(i) / kSamples);
  for (double t : curve.marks()) xs.push_back(curve.plotPosition(t));
  if (curve::hasKnots(model_.type)) xs.insert(xs.end(), model_.knots.begin(), model_.knots.end());
  std::sort(xs.begin(), xs.end());
  xs.erase(std::unique(xs.begin(), xs.end()), xs.end());

  // The weighting functions are drawn to the scale of their largest value
  // at a footpoint (and a tenth more), as in the reference.
  double scale = 1.0;
  if (plotIsWeighting_) {
    double largest = 0;
    for (double footpoint : model_.footpoints)
      for (double f : curve.weighting(footpoint)) largest = std::max(largest, 1.1 * f);
    scale = largest > 0 ? largest : 1.0;
  }
  plotLines_.assign(model_.points.size(), {});
  double low = 0, high = 1;
  for (double x : xs) {
    const std::vector<double> values = plotIsWeighting_ ? curve.weighting(x) : curve.plotBasis(x);
    for (std::size_t i = 0; i < plotLines_.size() && i < values.size(); ++i) {
      const double y = values[i] / scale;
      plotLines_[i].emplace_back(x, y);
      if (std::isfinite(y)) {
        low = std::min(low, y);
        high = std::max(high, y);
      }
    }
  }
  // Functions that leave [0, 1] (those of interpolating curves do) get the
  // room they need.
  if (low < 0 || high > 1) {
    const double margin = 0.04 * (high - low);
    plotRange_ = {low < 0 ? low - margin : 0.0, high > 1 ? high + margin : 1.0};
  }
}

void Curves::plotSection() {
  ImGui::SetNextItemOpen(true, ImGuiCond_FirstUseEver);
  showPlot_ = ImGui::CollapsingHeader("Blending functions and knots");
  if (!showPlot_) {
    plotRect_ = {};
    return;
  }
  if (plotDirty_ || plotIsWeighting_ != (showWeighting_ && curve::isProximity(model_.type))) updatePlot();

  std::vector<af::panels::PlotLine> lines;
  for (std::size_t i = 0; i < plotLines_.size(); ++i) {
    // The function of a point just added is black, and the others keep the
    // colours they had.
    int index = int(i);
    af::Vec3 color;
    if (inserted_ && index == *inserted_) color = af::Vec3(0.0, 0.0, 0.0);
    else color = functionColor(inserted_ && index > *inserted_ ? index - 1 : index);
    lines.push_back({plotLines_[i], color, 1.5f});
  }
  const float width = std::max(ImGui::GetContentRegionAvail().x, 50.0f);
  plotRect_ = af::panels::plot("functions", lines, {0.0, 1.0}, plotRange_, ImVec2(width, 200.0f));

  ImDrawList* draw = ImGui::GetWindowDrawList();
  const auto toY = [&](double y) {
    return plotRect_.y + float(1.0 - (y - plotRange_.min) / (plotRange_.max - plotRange_.min)) * plotRect_.h;
  };
  // The zero line, if the functions go below it.
  if (plotRange_.min < 0)
    draw->AddLine(ImVec2(plotRect_.x, toY(0.0)), ImVec2(plotRect_.x + plotRect_.w, toY(0.0)), IM_COL32(160, 160, 160, 255));
  if (evaluator_) {
    // Knots that are not clamped: the curve uses the part in the middle.
    const float low = plotRect_.x + float(evaluator_->domainLow()) * plotRect_.w;
    const float high = plotRect_.x + float(evaluator_->domainHigh()) * plotRect_.w;
    const ImU32 shade = IM_COL32(120, 120, 120, 70);
    if (evaluator_->domainLow() > 0) draw->AddRectFilled(ImVec2(plotRect_.x, plotRect_.y), ImVec2(low, plotRect_.y + plotRect_.h), shade);
    if (evaluator_->domainHigh() < 1) draw->AddRectFilled(ImVec2(high, plotRect_.y), ImVec2(plotRect_.x + plotRect_.w, plotRect_.y + plotRect_.h), shade);
    // The parameter of the moving point.
    if (showPoint_) {
      const float x = plotRect_.x + float(evaluator_->plotPosition(t_)) * plotRect_.w;
      draw->AddLine(ImVec2(x, plotRect_.y), ImVec2(x, plotRect_.y + plotRect_.h), IM_COL32(46, 152, 0, 160));
    }
  }
  knotStrip(width);
}

void Curves::knotStrip(float width) {
  constexpr float kHeight = 20.0f, kMarker = 8.0f, kReach = 7.0f;
  const ImVec2 origin = ImGui::GetCursorScreenPos();
  // Nothing between the plot and the strip.
  const ImVec2 top(origin.x, origin.y - ImGui::GetStyle().ItemSpacing.y);
  ImGui::SetCursorScreenPos(top);
  ImGui::InvisibleButton("knot strip", ImVec2(width, kHeight));
  const bool active = ImGui::IsItemActive(), pressed = ImGui::IsItemActivated();
  ImDrawList* draw = ImGui::GetWindowDrawList();
  draw->AddRectFilled(top, ImVec2(top.x + width, top.y + kHeight), IM_COL32(238, 238, 238, 255));
  if (!evaluator_) return;

  // What the strip shows: the knots or footpoints that can be dragged (and
  // those that cannot, greyed), and the parameter t.
  struct Marker {
    double x;
    int index;       // among the knots or footpoints; -1: the parameter
    bool draggable;
    ImU32 color;
  };
  std::vector<Marker> markers;
  const ImU32 knotColor = IM_COL32(47, 161, 214, 190), footColor = IM_COL32(255, 165, 0, 190),
              fixedColor = IM_COL32(150, 150, 150, 190);
  const curve::Type type = model_.type;
  const bool knots = type == curve::Type::BSpline || type == curve::Type::Nurbs || (type == curve::Type::PBSpline && model_.editKnots);
  if (knots) {
    const int last = int(model_.knots.size()) - 1, p = model_.degree;
    const bool clamped = type == curve::Type::PBSpline || model_.clamped;
    for (int i = 0; i <= last; ++i) {
      const bool fixed = i == 0 || i == last || (clamped && (i <= p || i >= last - p));
      if (fixed && clamped) continue;  // (the repeated end knots: nothing to see)
      markers.push_back({model_.knots[std::size_t(i)], i, !fixed, fixed ? fixedColor : knotColor});
    }
  } else if (curve::isProximity(type)) {
    const int last = int(model_.footpoints.size()) - 1;
    for (int i = 0; i <= last; ++i)
      markers.push_back({model_.footpoints[std::size_t(i)], i, i > 0 && i < last, i > 0 && i < last ? footColor : fixedColor});
  } else if (curve::isInterpolating(type)) {
    // The parameters of the points: they follow the points.
    const auto& parameters = evaluator_->parameters();
    for (std::size_t i = 0; i < parameters.size(); ++i) markers.push_back({parameters[i], int(i), false, footColor});
  }
  if (showPoint_) markers.push_back({evaluator_->plotPosition(t_), -1, true, IM_COL32(46, 152, 0, 220)});

  const auto toX = [&](double x) { return top.x + float(x) * width; };
  const float mouse = ImGui::GetIO().MousePos.x;
  if (pressed) {
    // The marker nearest to the pointer, within reach.
    draggedMarker_.reset();
    float best = kReach;
    for (const Marker& marker : markers) {
      const float distance = std::abs(toX(marker.x) - mouse);
      if (marker.draggable && distance <= best) {
        best = distance;
        draggedMarker_ = marker.index;
      }
    }
  }
  if (!active) draggedMarker_.reset();
  if (active && draggedMarker_ && ImGui::IsMouseDragging(ImGuiMouseButton_Left, 0.0f)) {
    const double value = std::clamp(double((mouse - top.x) / width), 0.0, 1.0);
    const int index = *draggedMarker_;
    if (index < 0) {
      t_ = evaluator_->parameterAt(value);
      showAtParameter();
    } else if (knots) {
      if (value != model_.knots[std::size_t(index)]) tryChange([&](curve::Model& m) { curve::moveKnot(m, index, value); });
    } else {
      if (value != model_.footpoints[std::size_t(index)]) tryChange([&](curve::Model& m) { curve::moveFootpoint(m, index, value); });
    }
  }
  ImGui::SetItemTooltip(knots ? "Drag a knot" : curve::isProximity(type) ? "Drag a footpoint" : "The parameters of the points");

  // A marker: a little house, its roof at the value.
  for (const Marker& marker : markers) {
    const float x = toX(marker.x), half = (marker.index < 0 ? 0.75f : 1.0f) * kMarker / 2;
    const ImVec2 shape[] = {{x, top.y},
                            {x + half, top.y + half},
                            {x + half, top.y + kHeight},
                            {x - half, top.y + kHeight},
                            {x - half, top.y + half}};
    draw->AddConvexPolyFilled(shape, 5, marker.color);
  }
}

void Curves::advancedSection() {
  if (!ImGui::CollapsingHeader("Advanced")) return;
  if (sliderDouble("Parameter (t)", t_, 0.0, 1.0)) showAtParameter();
  ImGui::SetItemTooltip("Keys: Right / Left (or F / B)");
  bool changed = false;
  changed |= ImGui::Checkbox("Knots / footpoints on the curve", &showMarks_);
  changed |= ImGui::Checkbox("Moving point at t", &showPoint_);
  changed |= ImGui::Checkbox("Curvature fence", &showFence_);
  changed |= ImGui::Checkbox("Frenet frame", &showFrame_);
  changed |= ImGui::Checkbox("Osculating circle", &showCircle_);
  if (curve::isProximity(model_.type)) {
    if (ImGui::Checkbox("Weighting functions", &showWeighting_)) plotDirty_ = true;
    ImGui::SetItemTooltip("Plot the weighting functions of the footpoints in place of the blending functions");
  }
  const bool pieces = !curve::isProximity(model_.type);
  ImGui::BeginDisabled(!pieces);
  changed |= ImGui::Checkbox("B\xC3\xA9zier segments", &showSegments_);
  ImGui::EndDisabled();
  ImGui::SetItemTooltip("The polynomial pieces of the curve with their B\xC3\xA9zier control polygons,\nin two colours by turns");
  bool spatial = mode3d_;
  if (ImGui::Checkbox("3D", &spatial)) set3D(spatial);
  ImGui::SetItemTooltip("Look at the curve in space: drag to rotate; a click on a point shows arrows to move it by.\n"
                        "Back in the plane, the curve is flattened onto it.");
  if (changed) showCurve();

  const bool insertable = !curve::isBezier(model_.type) && evaluator_.has_value();
  ImGui::BeginDisabled(!insertable);
  if (ImGui::Button(curve::isInterpolating(model_.type) ? "Insert point at t" : "Insert control point")) insertAt(t_);
  ImGui::EndDisabled();
  ImGui::SetItemTooltip("At the parameter t: a knot (B-spline, NURBS: the curve stays as it is),\n"
                        "a footpoint with a control point (proximity curves),\n"
                        "a point on an edge of the polygon (chamfered polygon),\n"
                        "or a point of the curve (interpolating curves).\n"
                        "A B\xC3\xA9zier curve gets more points by a higher degree.");
}

void Curves::optionsSection() {
  if (!ImGui::CollapsingHeader("Options")) return;
  ImGui::SliderFloat("CP radius", &pointRadius_, 1.0f, 20.0f, "%.0f px", ImGuiSliderFlags_AlwaysClamp);
  af::panels::color("CP color", pointColor_);
  af::panels::color("Background", config.background);
  af::panels::color("Curve color", curveColor_);
  ImGui::SliderFloat("Curve thickness", &thickness_, 0.5f, 5.0f, "%.1f", ImGuiSliderFlags_AlwaysClamp);
  bool changed = false;
  changed |= ImGui::SliderInt("Curve resolution", &resolution_, 10, 1000, "%d", ImGuiSliderFlags_AlwaysClamp);
  changed |= ImGui::SliderInt("Fence resolution", &fenceResolution_, 10, 600, "%d", ImGuiSliderFlags_AlwaysClamp);
  changed |= sliderDouble("Fence length", fenceLength_, 0.0, 10.0, "%.2f");
  if (changed) showCurve();
  ImGui::Checkbox("Show grid", &showGrid_);
  if (ImGui::Button("Reset view")) resetView();
  if (ImGui::Button("Save curve")) saveCurve();
  if (ImGui::Button("Snapshot basis func.")) snapshotPlot();
  ImGui::SameLine();
  if (ImGui::Button("Snapshot curve")) snapshotCurve();
  if (ImGui::Button("Help")) showHelp_ = !showHelp_;
}

}  // namespace curves
