// The scene: what is drawn of the curve.
#include "curves.hh"

#include <algorithm>
#include <cmath>

namespace curves {
namespace {

// The colours of the reference applet.
const af::Vec3 kGridColor(0.53, 0.53, 0.53), kGridAxisColor(0.27, 0.27, 0.27);
const af::Vec3 kGreen(0.18, 0.60, 0.0);        // moving point, comb, circle (0x2e9800)
const af::Vec3 kKnotColor(0.18, 0.63, 0.84);    // 0x2fa1d6
const af::Vec3 kFootpointColor(1.0, 0.65, 0.0); // 0xFFA500
const af::Vec3 kPolygonColor(0.67, 0.0, 0.0), kFaintPolygonColor(1.0, 0.8, 0.8);
// The Bezier pieces, alternating.
const af::Vec3 kSegmentColors[2] = {{0.0, 0.5, 0.5}, {0.55, 0.2, 0.7}};

// World units of the reference: its grid, the length of the arrows of the
// frame, and what a curvature is multiplied by for the comb.
constexpr double kGridExtent = 500, kGridStep = 100, kArrowLength = 200, kFenceScale = 100;

}  // namespace

void Curves::buildScene() {
  scene.clear();
  // In the order they lie on each other in the plane (the later, the nearer
  // to the viewer: by the depth bias).
  grid_ = scene.add<af::LinesObject>("grid");
  grid_->color = kGridColor;
  grid_->width = 1.0f;
  grid_->depthBias = 0.0f;
  gridAxes_ = scene.add<af::LinesObject>("grid axes");
  gridAxes_->color = kGridAxisColor;
  gridAxes_->width = 1.0f;
  gridAxes_->depthBias = 2e-4f;
  std::vector<af::Vec3> lines, axes;
  for (int i = -int(kGridExtent / kGridStep); i <= int(kGridExtent / kGridStep); ++i) {
    std::vector<af::Vec3>& into = i == 0 ? axes : lines;
    const double at = i * kGridStep;
    into.insert(into.end(), {{at, -kGridExtent, 0}, {at, kGridExtent, 0}, {-kGridExtent, at, 0}, {kGridExtent, at, 0}});
  }
  grid_->addSegments(lines);
  gridAxes_->addSegments(axes);

  fence_ = scene.add<af::LinesObject>("curvature comb");
  fence_->color = kGreen;
  fence_->width = 1.0f;
  fence_->depthBias = 1e-3f;
  for (std::size_t i = 0; i < 2; ++i) {
    segmentLines_[i] = scene.add<af::LinesObject>(i == 0 ? "Bezier polygons (even)" : "Bezier polygons (odd)");
    segmentLines_[i]->color = kSegmentColors[i];
    segmentLines_[i]->width = 1.5f;
    segmentLines_[i]->depthBias = 1.5e-3f;
  }
  controls_ = scene.add<ControlObject>();
  curveLine_ = scene.add<af::LinesObject>("curve");
  curveLine_->depthBias = ControlObject::kCurveBias;
  circle_ = scene.add<af::LinesObject>("osculating circle");
  circle_->color = kGreen;
  circle_->width = 2.0f;
  circle_->depthBias = 3.5e-3f;
  frame_ = scene.add<af::LinesObject>("Frenet frame");
  frame_->color = af::Vec3(0.0, 0.0, 0.0);
  frame_->width = 2.0f;
  frame_->depthBias = 3.7e-3f;
  for (std::size_t i = 0; i < 2; ++i) {
    segmentPoints_[i] = scene.add<af::PointsObject>(i == 0 ? "Bezier points (even)" : "Bezier points (odd)");
    segmentPoints_[i]->color = kSegmentColors[i];
    segmentPoints_[i]->size = 8.0f;
    segmentPoints_[i]->depthBias = 4e-3f;
  }
  marks_ = scene.add<af::PointsObject>("knots on the curve");
  marks_->size = 12.0f;
  marks_->depthBias = 6e-3f;
  moving_ = scene.add<af::PointsObject>("moving point");
  moving_->color = kGreen;
  moving_->size = 20.0f;
  moving_->depthBias = 7e-3f;
}

void Curves::showCurve() {
  if (!controls_) return;
  controls_->setPoints(model_.points);
  curveLine_->clear();
  fence_->clear();
  for (std::size_t i = 0; i < 2; ++i) segmentLines_[i]->clear();
  std::array<std::vector<af::Vec3>, 2> segmentPoints;
  std::vector<af::Vec3> marks;
  if (evaluator_) {
    const curve::Evaluator& curve = *evaluator_;
    curveLine_->addPolyline(curve.sample(resolution_ + 1));

    if (showFence_) {
      // A tooth at every step: against the normal, as long as the curvature
      // is large (the reference's measure: 20 times the curvature, 2 at most,
      // times 100 and the length factor).
      std::vector<af::Vec3> teeth;
      for (int i = 1; i < fenceResolution_; ++i) {
        const curve::Frame frame = curve.frame(double(i) / fenceResolution_);
        const double length = fenceLength_ * std::min(20 * frame.curvature, 2.0) * kFenceScale;
        teeth.push_back(frame.point);
        teeth.push_back(frame.point - length * frame.normal);
      }
      fence_->addSegments(teeth);
    }
    if (showSegments_) {
      const std::vector<curve::BezierSegment> segments = curve.bezierSegments();
      for (std::size_t s = 0; s < segments.size(); ++s) {
        segmentLines_[s % 2]->addPolyline(segments[s].points);
        segmentPoints[s % 2].insert(segmentPoints[s % 2].end(), segments[s].points.begin(), segments[s].points.end());
      }
    }
    if (showMarks_)
      for (double t : curve.marks()) marks.push_back(curve.point(t));
    marks_->color = curve.marksAreFootpoints() || model_.type == curve::Type::CatmullRom ? kFootpointColor : kKnotColor;
  }
  for (std::size_t i = 0; i < 2; ++i) segmentPoints_[i]->setPoints(std::move(segmentPoints[i]));
  marks_->setPoints(std::move(marks));
  showAtParameter();
}

void Curves::showAtParameter() {
  if (!moving_) return;
  frame_->clear();
  circle_->clear();
  std::vector<af::Vec3> moving;
  if (evaluator_) {
    const curve::Frame frame = evaluator_->frame(t_);
    if (showPoint_) moving.push_back(frame.point);
    if (showFrame_) {
      // (In the plane the binormal points at the viewer: left out.)
      const af::Vec3 axes[] = {frame.tangent, frame.normal, frame.binormal};
      std::vector<af::Vec3> strokes;
      for (int i = 0; i < (mode3d_ ? 3 : 2); ++i) {
        if (!(axes[i].norm() > 0.5)) continue;
        // An arrow: its shaft, and a head of strokes back from the tip — in
        // the plane of the frame, and in space across it as well.
        const af::Vec3 tip = frame.point + kArrowLength * axes[i];
        strokes.insert(strokes.end(), {frame.point, tip});
        for (int j = 0; j < 3; ++j) {
          if (j == i || !(axes[j].norm() > 0.5) || (!mode3d_ && j == 2)) continue;
          for (double side : {-1.0, 1.0})
            strokes.insert(strokes.end(), {tip, tip - 0.09 * kArrowLength * axes[i] + side * 0.035 * kArrowLength * axes[j]});
        }
      }
      frame_->addSegments(strokes);
    }
    if (showCircle_ && frame.curvature > 1e-9 && frame.normal.norm() > 0.5) {
      const double radius = 1 / frame.curvature;
      const af::Vec3 centre = frame.point + radius * frame.normal;
      constexpr int kSides = 180;
      std::vector<af::Vec3> ring;
      for (int i = 0; i < kSides; ++i) {
        const double angle = 2 * 3.14159265358979323846 * i / kSides;
        ring.push_back(centre + radius * (-std::cos(angle) * frame.normal + std::sin(angle) * frame.tangent));
      }
      circle_->addPolyline(ring, true);
    }
  }
  moving_->setPoints(std::move(moving));
  requestRedraw();
}

void Curves::applyLook() {
  grid_->visible = gridAxes_->visible = showGrid_;
  fence_->visible = showFence_;
  circle_->visible = showCircle_;
  frame_->visible = showFrame_;
  marks_->visible = showMarks_;
  moving_->visible = showPoint_;
  for (std::size_t i = 0; i < 2; ++i) segmentLines_[i]->visible = segmentPoints_[i]->visible = showSegments_;
  curveLine_->color = curveColor_;
  curveLine_->width = 2 * thickness_;
  controls_->pointColor = pointColor_;
  controls_->pointSize = 2 * pointRadius_;
  // The polygon through the points of an interpolating curve is no control
  // polygon: fainter.
  controls_->polygonColor = curve::isInterpolating(model_.type) ? kFaintPolygonColor : kPolygonColor;
  controls_->flat = !mode3d_;
  editor.pickRadius = std::max(8.0f, pointRadius_);
  // The point whose weight is set: the one touched last.
  if (!curve::isRational(model_.type)) {
    controls_->marked.reset();
  } else if (editor.selectedObject() == controls_ && editor.selectedHandle() < model_.points.size()) {
    controls_->marked = editor.selectedHandle();
  } else if (controls_->marked && *controls_->marked >= model_.points.size()) {
    controls_->marked.reset();
  }
}

}  // namespace curves
