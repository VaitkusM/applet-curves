// applet-curves — free-form curves and their blending functions.
//
// After the "Curves" applet of I. Kovacs (Budapest University of Technology
// and Economics; https://math.bme.hu/~kovacsi/cagd-applets/): Bezier,
// B-spline and proximity curves with its controls, displays and keys — and
// rational curves, interpolating splines, knots that are not clamped and
// Bezier segments besides.  Built on applet-framework; the curves themselves
// are in curvecore/ (no graphics).
//
// This file: the curve and its files.  See curves.hh for the others.
#include "curves.hh"

#include <algorithm>
#include <cmath>

namespace curves {

Curves::Curves() : af::App({.title = "Curves", .background = {1.0, 1.0, 1.0}}) {}

void Curves::setup() {
  model_ = curve::defaultModel();
  buildScene();
  set3D(false);
  addCommands();
  recent_.restore();
  modelChanged();
  resetView();
  // Curves named in the URL (?file=...) or on the command line arrive
  // through onFile().
}

bool Curves::modelChanged() {
  try {
    evaluator_.emplace(model_);
    problem_.clear();
  } catch (const af::Error& e) {
    evaluator_.reset();
    if (problem_ != e.what()) status(e.what());
    problem_ = e.what();
  }
  plotDirty_ = true;
  showCurve();
  requestRedraw();
  return evaluator_.has_value();
}

void Curves::setType(curve::Type type) {
  if (type == model_.type) return;
  inserted_.reset();
  tryChange([&](curve::Model& m) { curve::setType(m, type); });
}

void Curves::step(int direction) {
  inserted_.reset();
  switch (model_.type) {
    case curve::Type::BSpline:
    case curve::Type::Nurbs:
      tryChange([&](curve::Model& m) { curve::setDegree(m, m.degree + direction); });
      break;
    case curve::Type::PBezier:
    case curve::Type::PBSpline:
      tryChange([&](curve::Model& m) { m.proximity = std::clamp(m.proximity + 0.05 * direction, 0.0, 1.0); });
      break;
    case curve::Type::Bezier:
    case curve::Type::RationalBezier:
      tryChange([&](curve::Model& m) {
        if (direction > 0) curve::elevateDegree(m);
        else curve::reduceDegree(m);
      });
      break;
    case curve::Type::Interpolating:
      tryChange([&](curve::Model& m) { m.splineOrder = std::clamp(m.splineOrder + direction, 1, curve::kMaxSplineOrder); });
      break;
    case curve::Type::CatmullRom:
      tryChange([&](curve::Model& m) {
        m.catmullRomOrder = std::clamp(m.catmullRomOrder + direction, 0, curve::kMaxCatmullRomOrder);
      });
      break;
    case curve::Type::Chamfer:
      tryChange([&](curve::Model& m) {
        m.chamferOffset = std::clamp(m.chamferOffset + 0.05 * direction, curve::kMinChamferOffset, curve::kMaxChamferOffset);
      });
      break;
  }
}

void Curves::insertAt(double t) {
  if (!evaluator_) return;
  const af::Vec3 at = evaluator_->point(t);
  const std::vector<double> parameters = evaluator_->parameters();
  int index = -1;
  const bool done = tryChange([&](curve::Model& m) {
    index = curve::insertPoint(m, t, at, parameters);
    if (index < 0) throw af::Error("No point can be added at this parameter");
  });
  // The function of the new point is drawn in black — where the point is a
  // new one, not where a knot changed several.
  if (done) inserted_ = model_.type == curve::Type::BSpline || model_.type == curve::Type::Nurbs
                            ? std::nullopt
                            : std::optional<int>(index);
}

void Curves::set3D(bool on) {
  mode3d_ = on;
  view.flat = !on;
  editor.clear();
  editor.direct = !on;       // in the plane the points are dragged as they are;
  editor.clickSelects = on;  // in space a click gives a point its three arrows
  style.solidMarkers = on;
  af::Camera& camera = view.camera;
  camera.orthographic = !on;
  if (on) {
    camera.fovY = 25.0 * 3.14159265358979323846 / 180.0;
    camera.lookAlong({0.0, 2000.0, -800.0}, {0.0, 0.0, 1.0});  // as the reference: from the front, above
  } else {
    camera.lookAlong({0.0, 0.0, -1.0}, {0.0, 1.0, 0.0});
    // A curve of the plane lies in it.
    bool lifted = false;
    for (af::Vec3& p : model_.points) {
      lifted = lifted || p.z() != 0;
      p.z() = 0;
    }
    if (lifted && controls_) modelChanged();
  }
  if (controls_) controls_->flat = !on;
  resetView();
}

void Curves::resetView() {
  fitFrames_ = 3;  // (the size of the view settles while the sidebar appears)
  requestRedraw();
}

void Curves::load(const af::File& file, bool sample, bool remember) {
  curve::Model next;
  try {
    next = curve::read(file.data);
    const curve::Evaluator evaluator(next);
  } catch (const std::exception& e) {
    throw af::Error("Could not open " + file.name + ": " + e.what());
  }
  model_ = std::move(next);
  fileName_ = file.name;
  inserted_.reset();
  editor.clear();
  controls_->marked.reset();
  // A curve that leaves the plane is shown in space.
  const bool spatial = std::any_of(model_.points.begin(), model_.points.end(), [](const af::Vec3& p) { return p.z() != 0; });
  if (spatial != mode3d_ && spatial) set3D(true);
  modelChanged();
  resetView();
  status("Loaded " + file.name);
  if (remember) recent_.add(file, sample);
}

void Curves::open(const af::File& file, bool sample, bool remember) {
  try {
    load(file, sample, remember);
  } catch (const af::Error& e) {
    status(e.what());
  }
}

void Curves::openSample(const std::string& name, bool remember) {
  if (const auto file = af::platform::readData(AF_DATA_DIR, name)) open(*file, true, remember);
  else status("Missing sample " + name);
}

void Curves::saveCurve() {
  if (!af::platform::saveFile("curve.txt", curve::write(model_))) status("The curve could not be saved");
}

std::string Curves::pictureName(const char* what) const {
  // As the reference names its pictures: kind, proximity and number of points.
  std::string kind = curve::typeName(model_.type);
  if (const auto accent = kind.find("\xC3\xA9"); accent != std::string::npos) kind.replace(accent, 2, "e");
  char d[32];
  std::snprintf(d, sizeof d, "%g", model_.proximity);
  std::string digits;
  for (const char* c = d; *c; ++c)
    if (*c != '.') digits += *c;
  return kind + "_" + what + "_d" + digits + "_n" + std::to_string(model_.n()) + ".png";
}

void Curves::snapshotCurve() {
  const std::string name = pictureName("curve");
  capture([name](std::string png) { af::platform::saveFile(name, png); }, view.rect);
}

void Curves::snapshotPlot() {
  if (!showPlot_ || !(plotRect_.w > 0)) {
    status("The blending functions are not shown");
    return;
  }
  const std::string name = pictureName("basis");
  capture([name](std::string png) { af::platform::saveFile(name, png); }, plotRect_);
}

void Curves::onEdit(af::Object& object, std::size_t handle) {
  if (&object != controls_.get() || handle >= model_.points.size()) return;
  model_.points[handle] = controls_->points()[handle];
  modelChanged();
}

void Curves::onKey(ImGuiKey key) {
  const ImGuiIO& io = ImGui::GetIO();
  if (io.KeyCtrl || io.KeySuper) {
    if (key == ImGuiKey_O) {
      if (af::platform::hasFileDialog())
        af::platform::openFile(".txt", [this](af::File file) { open(file); });
      else
        status("No file dialog here: drop a file onto the window");
    }
    return;
  }
  if (io.KeyAlt) return;
  // The keys of the reference applet.
  switch (key) {
    case ImGuiKey_Equal:
    case ImGuiKey_KeypadAdd:
    case ImGuiKey_D:
      step(+1);
      break;
    case ImGuiKey_Minus:
    case ImGuiKey_KeypadSubtract:
    case ImGuiKey_A:
      step(-1);
      break;
    case ImGuiKey_RightArrow:
    case ImGuiKey_F:
      t_ = std::clamp(t_ + 0.01, 0.0, 1.0);
      showAtParameter();
      break;
    case ImGuiKey_LeftArrow:
    case ImGuiKey_B:
      t_ = std::clamp(t_ - 0.01, 0.0, 1.0);
      showAtParameter();
      break;
    case ImGuiKey_G:
      showGrid_ = !showGrid_;
      break;
    case ImGuiKey_S:
      snapshotPlot();
      break;
    case ImGuiKey_P:
      snapshotCurve();
      break;
    default:
      break;
  }
}

}  // namespace curves

AF_MAIN(curves::Curves)
