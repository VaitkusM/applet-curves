// The applet: a curve, its controls, and what is drawn of it.
//
//   display.cc     the scene: curve, control points, grid, comb, frame, ...
//   interface.cc   menus, sidebar, the plot of the blending functions with
//                  its knot strip, keys
//   commands.cc    the script commands (curve.*)
#pragma once

#include "control.hh"

#include <curve/evaluator.hh>
#include <curve/io.hh>
#include <curve/model.hh>

#include <af/af.hh>

#include <array>
#include <optional>
#include <string>
#include <vector>

namespace curves {

// Models shipped with the applet (the data/ directory).
inline constexpr const char* kSamples[] = {"default.txt",       "bezier.txt",      "nurbs-circle.txt",
                                           "p-bspline.txt",     "interpolating.txt", "catmull-rom.txt",
                                           "chamfer.txt"};

// The names of the kinds as the interface shows them, in the order of curve::Type.
inline constexpr std::array<const char*, curve::kTypes> kTypeLabels{
    "B\xC3\xA9zier", "B-spline", "P-B\xC3\xA9zier", "P-B-spline", "Rational B\xC3\xA9zier", "NURBS",
    "Interpolating spline", "Catmull-Rom", "Chamfered polygon"};

class Curves : public af::App {
public:
  Curves();

private:
  // --- The curve ---------------------------------------------------------------------
  curve::Model model_;
  // model_ made ready; empty while it cannot be evaluated (problem_ says why).
  std::optional<curve::Evaluator> evaluator_;
  std::string problem_;
  std::string fileName_ = "curve.txt";
  double t_ = 0.5;  // the parameter of the moving point

  // --- What is shown -----------------------------------------------------------------
  bool showMarks_ = false;      // knots / footpoints on the curve
  bool showPoint_ = false;      // the moving point at t
  bool showFence_ = false;      // the curvature comb
  bool showFrame_ = false;      // the Frenet frame at t
  bool showCircle_ = false;     // the osculating circle at t
  bool showWeighting_ = false;  // proximity kinds: plot the weighting functions
  bool showSegments_ = false;   // spline kinds: the Bezier pieces
  bool showPlot_ = true;        // the blending functions and the knot strip
  bool showGrid_ = true;
  bool mode3d_ = false;
  bool showHelp_ = false;

  // How it looks (the "Options" of the reference applet, with its defaults).
  float pointRadius_ = 12.0f;                  // of the control points, in pixels
  af::Vec3 pointColor_{0.94, 0.0, 0.0};
  af::Vec3 curveColor_{0.0, 0.0, 1.0};
  float thickness_ = 2.0f;                     // half the width of the curve, in pixels
  int resolution_ = 300;                       // segments of the curve
  int fenceResolution_ = 400;                  // teeth of the curvature comb
  double fenceLength_ = 5.0;                   // factor on their length

  std::shared_ptr<af::LinesObject> grid_, gridAxes_, fence_, curveLine_, circle_, frame_;
  std::array<std::shared_ptr<af::LinesObject>, 2> segmentLines_;
  std::array<std::shared_ptr<af::PointsObject>, 2> segmentPoints_;
  std::shared_ptr<ControlObject> controls_;
  std::shared_ptr<af::PointsObject> marks_, moving_;

  // The plot of the blending functions: one polyline per function, over
  // [0, 1]; made anew when the curve changes.
  std::vector<std::vector<af::Vec2>> plotLines_;
  af::Range plotRange_{0.0, 1.0};
  bool plotDirty_ = true;
  bool plotIsWeighting_ = false;
  af::Rect plotRect_{};         // where it was drawn, for its picture
  std::optional<int> inserted_; // the point added last: its function is drawn black
  // The marker of the knot strip that is being dragged: its index among the
  // knots or footpoints, or -1 for the parameter t.
  std::optional<int> draggedMarker_;
  int fitFrames_ = 0;           // frame the curve in this many coming frames

  af::RecentFiles recent_;

  // --- curves.cc: the curve and its files --------------------------------------------
  // The model changed: evaluate it and show it.  Returns false, with the
  // reason in problem_ (and shown), if it cannot be evaluated.
  bool modelChanged();
  // Do `edit` to a copy of the model and take it over if it can be
  // evaluated; otherwise nothing changes, and af::Error is thrown.
  template <class Edit>
  void change(Edit&& edit) {
    curve::Model next = model_;
    edit(next);
    const curve::Evaluator evaluator(next);  // throws if it cannot be evaluated
    model_ = std::move(next);
    modelChanged();
  }
  // change() for the interface: a failure is shown instead of thrown.
  template <class Edit>
  bool tryChange(Edit&& edit) {
    try {
      change(std::forward<Edit>(edit));
      return true;
    } catch (const af::Error& e) {
      status(e.what());
      return false;
    }
  }
  void setType(curve::Type type);
  // A step of the "degree" of the kind: the degree p, the degree n of a
  // Bezier curve, the order k, or the proximity (by 0.05).
  void step(int direction);
  void insertAt(double t);
  void set3D(bool on);
  void resetView();
  // Throws af::Error if the file is not a curve.
  void load(const af::File& file, bool sample = false, bool remember = true);
  void open(const af::File& file, bool sample = false, bool remember = true);
  void openSample(const std::string& name, bool remember = true);
  void saveCurve();
  void snapshotCurve();
  void snapshotPlot();
  std::string pictureName(const char* what) const;

  // --- display.cc --------------------------------------------------------------------
  void buildScene();
  void showCurve();        // everything that follows the curve
  void showAtParameter();  // what follows t: moving point, frame, circle
  void applyLook();        // colours, sizes and visibility

  // --- interface.cc ------------------------------------------------------------------
  void menuBar();
  void sidebar();
  void typeControls();
  void plotSection();
  void knotStrip(float width);
  void advancedSection();
  void optionsSection();
  void updatePlot();

  // --- commands.cc -------------------------------------------------------------------
  void addCommands();
  af::Json stateJson() const;

  // --- Hooks -------------------------------------------------------------------------
  void setup() override;
  void gui() override;
  void onKey(ImGuiKey key) override;
  void onFile(af::File file) override { load(file); }
  void onEdit(af::Object& object, std::size_t handle) override;
};

}  // namespace curves
