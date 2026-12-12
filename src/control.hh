// ControlObject — the points of the curve as a scene object: the control
// polygon and the points themselves, which are the handles the user drags.
//
// It holds a copy of the points; the applet copies a moved point back into
// its model (App::onEdit) and evaluates the curve anew.
#pragma once

#include <af/af.hh>

#include <optional>
#include <vector>

class ControlObject : public af::Object {
public:
  ControlObject() : af::Object("control points") {}

  af::Vec3 pointColor{0.94, 0.0, 0.0};
  af::Vec3 polygonColor{0.67, 0.0, 0.0};
  float pointSize = 24.0f;     // diameter in pixels
  float polygonWidth = 1.0f;   // in pixels
  // A curve in the plane: a point moved keeps z = 0.
  bool flat = true;
  // The point that is marked (the one a weight is being set for), if any.
  std::optional<std::size_t> marked;

  const std::vector<af::Vec3>& points() const { return points_; }
  void setPoints(std::vector<af::Vec3> points) {
    points_ = std::move(points);
    dirty_ = true;
    touch();
  }

  af::Box3 bounds() const override {
    af::Box3 box;
    for (const af::Vec3& p : points_) box.extend(p);
    return box;
  }

  std::span<const af::Vec3> handles(const af::Style& style) const override {
    if (style.handles) return points_;
    return {};
  }

  void moveHandle(std::size_t index, const af::Vec3& position) override {
    if (index >= points_.size() || !position.allFinite()) return;
    points_[index] = position;
    if (flat) points_[index].z() = 0;
    dirty_ = true;
    touch();
  }

  void draw(const af::DrawContext& context) override {
    if (!context.style.handles) return;
    if (dirty_) {
      polygon_.setPolyline(points_);
      dots_.set(points_);
      dirty_ = false;
    }
    if (marked && *marked < points_.size()) {
      const af::Vec3 one[] = {points_[*marked]};
      ring_.set(one);
    }
    af::Renderer& renderer = context.renderer;
    renderer.drawLines(polygon_, polygonColor, polygonWidth, kPolygonBias, context.style);
    // The marked point has a dark rim.
    if (marked && *marked < points_.size())
      renderer.drawPoints(ring_, af::Vec3(0.1, 0.1, 0.1), pointSize + 8.0f, kPointBias - 2e-4f, context.style);
    renderer.drawPoints(dots_, pointColor, pointSize, kPointBias, context.style);
  }

  // How far the layers of a flat drawing are brought towards the viewer
  // (Renderer::drawLines): the points lie over the curve, which lies over
  // the polygon.
  static constexpr float kPolygonBias = 2e-3f, kCurveBias = 3e-3f, kPointBias = 5e-3f;

private:
  std::vector<af::Vec3> points_;
  af::LineBuffers polygon_;
  af::PointBuffers dots_, ring_;
  bool dirty_ = true;
};
