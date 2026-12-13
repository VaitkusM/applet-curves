# applet-curves

Free-form curves in the browser: Bézier, B-spline, NURBS, proximity and
interpolating curves, with their blending functions, knots and curvature.
Drag the control points and watch what happens.

**Open it:** <https://vaitkusm.github.io/applet-curves/>

It follows the *Curves* applet of István Kovács (Budapest University of
Technology and Economics), <https://math.bme.hu/~kovacsi/cagd-applets/> — its
curve kinds with the same formulas, its displays, controls, keys and file
format — and adds rational curves, interpolating splines, knots that are not
clamped and Bézier segments. It is built on
[applet-framework](https://github.com/VaitkusM/applet-framework), of which it
is the 2D example.

## Curves

| Kind | What it is | Controls |
|---|---|---|
| Bézier | degree *n* = number of points − 1 | *Degree (n)*: raising keeps the curve, lowering does not in general |
| B-spline | degree *p*, knots | *Degree (p)*, *Clamped knots*, the knots in the strip |
| P-Bézier | a curve between the control polygon and the Bézier curve | *Proximity* (0: polygon, 1: Bézier), footpoints in the strip |
| P-B-spline | the same over a B-spline basis | *Proximity*, *Degree (p)*, footpoints or knots in the strip |
| Rational Bézier | Bézier with a weight per point | click a point, then *Weight of point i* |
| NURBS | B-spline with a weight per point | as B-spline, and the weights |
| Interpolating spline | through the points: degree 2*k* − 1, 2*k* − 2 continuous derivatives (*k* = 2: the cubic spline) | *Order (k)*, *Knots*, *Parameters* |
| Catmull-Rom | through the points: pieces of degree 2*k* + 1, *k* continuous derivatives (*k* = 1: the classic cubic) | *Order (k)*, *Ends*, *Parameters* |

- **Proximity curves** (Kovács & Várady: *P-curves and surfaces*, CAD 2017;
  *P-Bézier and P-Bspline curves*, CAGD 2018) are evaluated exactly as in the
  reference applet (its `evalPBezierNonUniformMultidegree` and
  `evalPBsplineNonUniformHigherDegree`). Each point has a *footpoint*, a
  parameter where it acts; *Weighting functions* plots the functions the
  blending functions are built from.
- **Knots that are not clamped** (B-spline, NURBS): all knots are single, and
  the curve runs over the middle part of the knot vector only — shaded
  outside in the plot — and does not reach its end control points.
- **Interpolating splines**: *Knots* chooses where the knots are — *Natural*
  (at the parameters of the points; the derivatives *k* … 2*k* − 2 vanish at
  the ends; the default), *Averaged* (de Boor: each the mean of 2*k* − 1
  consecutive parameters), *Not-a-knot* (at the parameters, but for the
  *k* − 1 next to each end) or *Uniform* (equally spaced, which may not fit
  unevenly spaced points: the applet then says so and shows no curve).
  *Parameters* are uniform, chordal or centripetal (the default). With too
  few points for the degree, the degree is lowered, and the applet says so.
- **Catmull-Rom splines** blend the polynomials of degree *k* + 1 through
  *k* + 2 consecutive points with B-splines of degree *k* over the parameters
  of the points (Catmull & Rom 1974; Barry & Goldman 1988). *Ends*: near an
  end the polynomials use the first (last) *k* + 2 points, or points
  continued by reflection in the end point.

## What it shows

- **Blending functions and knots**: one function per point, in its colour;
  under it a strip with the knots (blue) or footpoints (orange), which can be
  dragged, and — with *Moving point at t* — the parameter *t* (green). For an
  interpolating curve the functions are its cardinal functions, and the strip
  shows the parameters of the points.
- **Advanced**: the parameter *t*; knots or footpoints marked on the curve;
  the moving point at *t*; the curvature fence (comb); the Frenet frame and
  the osculating circle at *t*; the Bézier segments of a spline with their
  control polygons, in two colours by turns; *3D*; *Insert control point* at
  *t* — a knot (B-spline, NURBS: the curve stays as it is), a footpoint with
  a control point (proximity curves) or a point of the curve (interpolating
  curves). The function of a point just added is drawn in black.
- **Options**: sizes and colours, the resolution of the curve and the fence,
  the grid, *Reset view*, *Save curve*, pictures of the curve and of the
  functions.
- **3D** turns the view into a perspective one: drag to rotate, click a point
  to get three arrows to move it by. Back in the plane the curve is flattened.

| Key | Action |
|---|---|
| `D` or `+`, `A` or `-` | degree up / down (proximity curves: the proximity by 0.05; interpolating curves: the order *k*) |
| `→` or `F`, `←` or `B` | the parameter *t* up / down by 0.01 |
| `G` | grid on / off |
| `P`, `S` | save a picture of the curve, of the blending functions |
| `Ctrl+O` | open a file |

Mouse: drag a control point to move it; drag elsewhere (or with the right
button) to pan; the wheel zooms at the pointer.

## Files

*Save curve* writes `curve.txt`, which *File > Open*, a drop onto the page,
`?file=URL` and *File > Recent* read again. The format is that of the
reference applet — its files are read — with a few more keywords:

```
TYPE B-spline          Bézier | B-spline | P-Bezier | P-Bspline | Rational-Bezier |
                       NURBS | Interpolating-spline | Catmull-Rom
P 3                    degree of a B-spline kind
CLAMPED 1              B-spline, NURBS: clamped knots or not
KNOT 0                 one knot per line (P-Bezier: one footpoint per line)
D 0.5, PD 6, PKNOT u   proximity kinds: proximity, degree of the basis, footpoints
K 2                    order k of an interpolating or Catmull-Rom spline
PARAM chordal          uniform | chordal | centripetal
KNOTS natural          natural | averaging | not-a-knot | uniform
ENDS shifted           shifted | reflected
CP -400 0 0 [w]        one point per line, with its weight if it has one
```

## Differences from the reference applet

- The control points, the curve and the markers keep their size on screen
  when zooming (there they scale with the picture). The fence and the frame
  are in its units.
- Curvature, frame and osculating circle are computed from exact derivatives
  where the curve has them (there always by differences), and the frame of a
  proximity curve is that of the curve itself (there that of the B-spline
  curve with the same points). In 3D the fence and the circle of every kind
  follow the Frenet frame.
- The first and last footpoint stay at 0 and 1, and footpoints and knots keep
  a small distance from their neighbours.
- A change of kind keeps the knots where they fit the new kind (B-spline ↔
  NURBS ↔ P-B-spline).
- Left out: its hidden fitting panel (approximating mode, parameter and
  proximity correction) and its experimental kinds; its interpolating mode
  is replaced by the two interpolating kinds.

## Scripting

Like every applet of the framework it can be driven from JavaScript, Python
and Julia; see the framework's
[scripting guide](https://github.com/VaitkusM/applet-framework/blob/main/docs/scripting.md).
Its own commands: `curve.info`, `curve.set`, `curve.show`, `curve.points`,
`curve.insert`, `curve.knot`, `curve.footpoint`, `curve.weight`, `curve.eval`,
`curve.sample`, `curve.segments`, `curve.text`, `curve.open`, `curve.view` and
`curve.recent`.

The quickest way to try them is the Python console of the applet itself: add
`?python` to its address
(<https://vaitkusm.github.io/applet-curves/?python>), where `app` is the
applet:

```python
app.help()                # how a command is called, and the list of commands
app.help("curve.set")     # one command: its arguments, what it returns, an example

app.call("curve.set", {"type": "catmull-rom", "catmullRomOrder": 2, "parameterization": "chordal"})
app.call("curve.eval", {"t": 0.25})["curvature"]       # the result of a command is a dict
app.call("curve.points", {"points": [[0, 0], [1, 2], [3, 2], [4, 0]]})
_, arrays = app.call("curve.sample", {"count": 200}, return_arrays=True)
arrays["points"]                                        # 200 x 3
```

In the browser's developer console the same commands are

```js
af.help('curve.set');
af.call('curve.set', {type: 'catmull-rom', catmullRomOrder: 2, parameterization: 'chordal'});
af.call('curve.eval', {t: 0.25}).result.curvature;
```

## Building

```sh
git clone --recurse-submodules https://github.com/VaitkusM/applet-curves
cd applet-curves
cmake --preset native && cmake --build --preset native && ctest --preset native
./build/native/applet-curves

source extern/applet-framework/tools/env.sh      # after tools/setup-emsdk.sh, once
cmake --preset web && cmake --build --preset web && ctest --preset web
python3 -m http.server -d build/web/dist/applet-curves
```

`curvecore/` holds the curves themselves — model, kinds, evaluation, file
format — without any graphics, with its tests; `src/` is the applet.

## Licence

MIT (see `LICENSE`). The proximity curve formulas are ported from the
reference applet by István Kovács, whose page carries no licence notice; the
curves are described in the two papers cited above. The applet contains
applet-framework and its components (Dear ImGui, GLFW, Eigen, nlohmann/json,
stb), under their own licences: see the framework's
[third-party notes](https://github.com/VaitkusM/applet-framework/blob/main/docs/third-party.md).
