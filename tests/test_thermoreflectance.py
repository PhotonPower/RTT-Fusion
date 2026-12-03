"""Thermoreflectance at `rtt.mirror` (#177): the input `temperature` (a temperature map, K) and
the parameter `thermoreflectance` C_TR (1/K) change the reflectance, R = R₀ (1 + C_TR ΔT).

Reference cases (independent of the code under test):

- TR1 uniform ΔT on the test mirror of the Michelson, reference arm muted: every ray of the test
  arm reflects once at the mirror, so the camera image is the cold one times 1 + C_TR ΔT (exact:
  the image is linear in the arriving power) – along whole paths, node-wise and as fields (H).
- TR2 a known profile, a Gaussian ΔT(x, y) off the centre in x and y: test mirror and camera of the
  Michelson both stand at rotation (−90°, 0, 0) and the collimated beam runs along their normals,
  so the pixel (u, v) sees the mirror point (x, y) = (u, v) (1:1, read off the poses of the
  system). (hot − cold)/(cold · C_TR) returns ΔT(u, v) where the camera is lit (start rays
  behind the tilted splitter are lost, W43, so the beam is cut on one side). The ray image
  interpolates the amplitude linearly over triangles of rays. In a triangle with circumradius R
  and circumcentre c, Taylor about the point x with Σ λᵢ (vᵢ − x) = 0 gives
  |f(x) − Σ λᵢ f(vᵢ)| ≤ ½ M Σ λᵢ |vᵢ − x|² = ½ M (R² − |x − c|²) ≤ ½ M R², M = max|∂²f|. With
  the hexapolar grid of 30 rings over the 2.5 mm beam (R ≤ 0.060 mm inside r = 2.2 mm) and
  M = 4 ΔT₀/w² for exp(−2r²/w²): 7.1e-3 ΔT₀ (the interpolated amplitude √(1 + C_TR ΔT) carries
  this bound times C_TR/2, which the recovery turns back into ΔT up to C_TR ΔT₀ = 2e-3
  relative) – tolerance 1e-2 ΔT₀ (measured 6.1e-3).
- TR3 cross-talk: in the Michelson four reference positions (phase steps π/2: the mirror moves by
  λ/(8 n) with n the index of the system's air, from Raytatouille's compiled media) give the
  interferogram's phase φ = atan2(I₄ − I₂, I₁ − I₃) and its contrast V = √((I₁ − I₃)² +
  (I₄ − I₂)²)/(2 Ī). A pure reflectance change scales the test arm's real amplitude: φ stays
  (with a sinusoidal height map of #173 on the same mirror the phase is that of the height map
  alone), and V = 2 √(I₁ I₂)/(I₁ + I₂) with the intensities I₁, I₂ of each arm alone (each arm
  computed with the other muted).
- TR4 without a link, or with C_TR = 0, the image is the plain one bit for bit; a map with holes
  or with 1 + C_TR ΔT < 0 is refused.
- TR5 a second source (#176): the temperature on the test mirror of one system changes only the
  camera of that system, although both systems hold a surface "M2".
- TR7 the phase of the reflection (stage 2): C_φ turns r into r e^(iC_φ ΔT). With the reference
  arm lengthened by m λ/(8 n) (m = 0…3) the interference term is B cos(Θ − m π/2), Θ the phase of
  the test arm against the reference arm, so the measured φ = atan2(I₄ − I₂, I₁ − I₃) = −Θ: a
  uniform ΔT shifts it by exactly −C_φ ΔT and leaves the contrast at 1 and each arm's image as
  it was (a uniform phase).
- TR8 the same phase at another wavelength (0.5 µm instead of 0.6328 µm, the steps λ/(8 n) at
  that wavelength): −C_φ ΔT again – unlike a height, whose phase goes as 1/λ.
- TR9 a Gaussian ΔT(x, y): the phase map returns −C_φ ΔT(u, v) (pixel (u, v) on mirror point
  (u, v) as TR2). The ray image interpolates the optical path linearly over triangles of rays:
  the TR2 bound ½ M R² with M = 4 C_φ ΔT₀/w², 7.1e-3 C_φ ΔT₀ – tolerance 1e-2 C_φ ΔT₀; node-wise
  as along whole paths.
"""

from __future__ import annotations

import json
import math
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from rtt_fusion.graph import (
    Graph,
    Link,
    Node,
    add_raytatouille,
    builtin_registry,
    graph_from_raytatouille,
    model_from_raytatouille,
    unroll,
    validate,
)
from rtt_fusion.graph.backend_rtt import EVALUATORS
from rtt_fusion.graph.execute import WITH_FIELDS, Context, ExecutionError, Executor
from rtt_fusion.graph.heightmap import HeightMap
from rtt_fusion.graph.imaging import Image
from rtt_fusion.graph.model import Category, NodeType, ParamSpec, data_out
from rtt_fusion.graph.thermoreflectance import TemperatureMap

rt = pytest.importorskip("raytatouille")

SYSTEM = Path(__file__).parent / "data" / "michelson.rtt.json"
LAMBDA_MM = 0.6328e-3
HALF = 3.0  # mm, half width of the test maps (beyond the beam radius 2.5 mm)
N = 241

MAP_TYPES = (
    NodeType(
        "test.temperature",
        Category.DATA,
        (data_out("temperature", "temperature_map", "temperature"),),
        (
            ParamSpec("kind", "text", "flat"),
            ParamSpec("value", "number", 0.0),
            ParamSpec("x0", "number", 0.0),
            ParamSpec("y0", "number", 0.0),
            ParamSpec("width", "number", 1.0),
        ),
    ),
    NodeType(
        "test.height",
        Category.DATA,
        (data_out("height", "height_map", "height"),),
        (ParamSpec("amplitude", "number", 0.0),),
    ),
)


def _grid() -> tuple[Any, Any]:
    c = (np.arange(N) + 0.5) * 2 * HALF / N - HALF
    x, y = np.meshgrid(c, c)
    return x, y


def gaussian(x: Any, y: Any, value: float, x0: float, y0: float, width: float) -> Any:
    """ΔT = value · exp(−2 r²/w²) about (x0, y0) (w the 1/e² radius)."""
    return value * np.exp(-2 * ((x - x0) ** 2 + (y - y0) ** 2) / width**2)


def _temperature(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> Any:
    xx, yy = _grid()
    p = node.params
    value = float(p["value"])
    kind = p.get("kind", "flat")
    if kind == "gauss":
        values = gaussian(xx, yy, value, float(p["x0"]), float(p["y0"]), float(p["width"]))
    elif kind == "holes":
        values = np.where(xx > 0, np.nan, value)
    else:
        values = np.full_like(xx, value)
    return TemperatureMap(values, (-HALF, HALF, -HALF, HALF))


def _height(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> HeightMap:
    xx, _ = _grid()  # a sine of period 2 mm along x (the case of test_surface_height.py)
    return HeightMap(float(node.params["amplitude"]) * np.sin(math.pi * xx), (-HALF, HALF) * 2)


def _setup() -> tuple[Any, dict[str, Any]]:
    reg = builtin_registry()
    for t in MAP_TYPES:
        reg.add(t)
    ev = dict(EVALUATORS)
    ev["test.temperature"] = _temperature
    ev["test.height"] = _height
    return reg, ev


def image(
    temperature: dict[str, Any] | None = None,
    coefficient: float = 0.0,
    *,
    height: float | None = None,
    reference: float = 0.0,
    mute: str | None = None,
    mode: str = "paths",
    fields: bool = False,
    phase: float = 0.0,
    wavelength_um: float | None = None,
) -> Image:
    """The camera image of the Michelson; `temperature`: parameters of the map on the test
    mirror; `mute`: the mirror whose arm is left out; `phase`: C_φ (rad/K)."""
    d = json.loads(SYSTEM.read_text(encoding="utf-8"))
    if wavelength_um is not None:
        d["wavelengths"] = [{"um": wavelength_um, "reference": True}]
    shared: dict[str, Any] = {"rings": 30, "pixels": [64, 48], "rtt_execution": mode}
    if fields:  # W18's beam: 1 mm, Gaussian – a field the propagation resolves quickly
        d["aperture"] = {"type": "epd", "value": 1.0}
        shared.update({"rings": 20, "pixels": [32, 32], "gaussian_waist": 0.5})
    g: Graph = graph_from_raytatouille(d)
    if fields:
        g.nodes["camera"].params["half_size"] = [0.3, 0.3]
        for link in g.links_to("camera"):
            g.set_transport(link, "H")
    reg, ev = _setup()
    g.nodes["reference_mirror"].params["drive"] = reference
    g.nodes["test_mirror"].params["thermoreflectance"] = coefficient
    g.nodes["test_mirror"].params["thermoreflectance_phase"] = phase
    if mute is not None:
        g.nodes[mute].muted = True
    if temperature is not None:
        g.add(Node("tmap", "test.temperature", params=dict(temperature)))
        g.connect(("tmap", "temperature"), ("test_mirror", "temperature"))
    if height is not None:
        g.add(Node("hmap", "test.height", params={"amplitude": height}))
        g.connect(("hmap", "height"), ("test_mirror", "height"))
    assert not [x for x in validate(g, reg) if x.severity == "error"]
    shared["system"] = rt.System.from_json(json.dumps(d))
    ex = Executor(g, reg, ev, shared, available=WITH_FIELDS)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        im: Image = ex.evaluate("camera", "image")
    return im


def pixel_centres(im: Image) -> tuple[Any, Any]:
    ny, nx = im.values.shape
    u0, u1, v0, v1 = im.extent
    u = u0 + (np.arange(nx) + 0.5) * (u1 - u0) / nx
    v = v0 + (np.arange(ny) + 0.5) * (v1 - v0) / ny
    uu, vv = np.meshgrid(u, v)
    return uu, vv


# ------------------------------------------------------------------------------------ TR1


@pytest.mark.parametrize("mode", ["paths", "nodes"])
def test_tr1_uniform_temperature_scales_the_image(mode: str) -> None:
    c, dt = -2.5e-4, 40.0  # 1 + C_TR ΔT = 0.99
    cold = image(mute="reference_mirror", mode=mode)
    hot = image({"value": dt}, c, mute="reference_mirror", mode=mode)
    lit = cold.values > 1e-3 * cold.values.max()
    assert lit.sum() > 500
    ratio = hot.values[lit] / cold.values[lit]
    assert np.abs(ratio - (1 + c * dt)).max() < 1e-12
    assert hot.power == pytest.approx((1 + c * dt) * cold.power, rel=1e-12)


def test_tr1_uniform_temperature_scales_the_field_image() -> None:
    pytest.importorskip("fieldtracing")
    c, dt = 2e-3, 50.0  # 1 + C_TR ΔT = 1.1
    cold = image(mute="reference_mirror", fields=True)
    hot = image({"value": dt}, c, mute="reference_mirror", fields=True)
    lit = cold.values > 1e-2 * cold.values.max()
    assert lit.sum() > 100
    assert np.abs(hot.values[lit] / cold.values[lit] - (1 + c * dt)).max() < 1e-9


# ------------------------------------------------------------------------------------ TR2


def test_tr2_a_gaussian_profile_is_returned() -> None:
    c = 1e-4
    spot = {"kind": "gauss", "value": 20.0, "x0": 0.8, "y0": -0.5, "width": 1.0}
    cold = image(mute="reference_mirror")
    hot = image(spot, c, mute="reference_mirror")
    uu, vv = pixel_centres(cold)
    # inside the beam (radius 2.5 mm) off its rim, and off the side cut by the splitter (W43)
    inside = (np.hypot(uu, vv) < 2.2) & (cold.values > 0.5 * cold.values.max())
    assert inside.sum() > 800
    recovered = (hot.values - cold.values)[inside] / (cold.values[inside] * c)
    expected = gaussian(uu, vv, 20.0, 0.8, -0.5, 1.0)[inside]
    assert np.abs(recovered - expected).max() < 1e-2 * 20.0
    # the frame: the same spot mirrored in x or y does not fit
    for mx, my in ((-1, 1), (1, -1)):
        wrong = gaussian(uu, vv, 20.0, 0.8 * mx, -0.5 * my, 1.0)[inside]
        assert np.abs(recovered - wrong).max() > 0.3 * 20.0


def test_tr2_node_wise_is_whole_path() -> None:
    """Node-wise as along whole paths, also with a height map on the same mirror (node-wise the
    mirror passes its data inputs over when it passes the light on). With the height map the
    rays leave the mirror tilted by up to its slope π A ≈ 9.4e-5 rad; node-wise the ray image is
    vectorial (W43), so the interference term differs by the order of that angle squared, 1e-8
    (measured 4.3e-9 of the peak) – tolerance 1e-7."""
    spot = {"kind": "gauss", "value": 20.0, "x0": 0.8, "y0": -0.5, "width": 1.0}
    for height, tolerance in ((None, 1e-9), (30e-6, 1e-7)):
        paths = image(spot, 1e-3, height=height)
        nodes = image(spot, 1e-3, height=height, mode="nodes")
        assert np.abs(paths.values - nodes.values).max() < tolerance * paths.values.max()


# ------------------------------------------------------------------------------------ TR3


def _air(wavelength_um: float | None = None) -> float:
    """The index of the Michelson's medium (Raytatouille's default air) at its wavelength."""
    d = json.loads(SYSTEM.read_text(encoding="utf-8"))
    if wavelength_um is not None:
        d["wavelengths"] = [{"um": wavelength_um, "reference": True}]
    compiled = rt.compile(rt.System.from_json(json.dumps(d)), rt.MaterialLibrary())
    return float(np.real(compiled.media[0].index[0]))


def _steps(**kw: Any) -> list[Any]:
    """Four images with the reference arm lengthened by λ/(8 n) each (phase steps of π/2)."""
    wavelength_um = kw.get("wavelength_um")
    lam = LAMBDA_MM if wavelength_um is None else wavelength_um * 1e-3
    step = lam / (8 * _air(wavelength_um))
    return [image(reference=step * i, **kw).values for i in range(4)]


def _phase_contrast(frames: list[Any]) -> tuple[Any, Any]:
    i1, i2, i3, i4 = frames
    mean = (i1 + i2 + i3 + i4) / 4
    phase = np.arctan2(i4 - i2, i1 - i3)
    contrast = np.hypot(i1 - i3, i4 - i2) / (2 * np.where(mean > 0, mean, 1.0))
    return phase, contrast


def test_tr3_reflectance_changes_the_contrast_not_the_phase() -> None:
    c, dt = -1e-2, 50.0  # g = 1 + C_TR ΔT = 0.5: large, to resolve the contrast
    hot = {"value": dt}
    phase_cold, contrast_cold = _phase_contrast(_steps())
    phase_hot, contrast_hot = _phase_contrast(_steps(temperature=hot, coefficient=c))
    # the arms alone: the reference arm (test mirror muted) and the hot test arm
    i_ref = image(mute="test_mirror").values
    i_test = image(hot, c, mute="reference_mirror").values
    lit = i_ref > 1e-2 * i_ref.max()
    assert lit.sum() > 500
    expected = 2 * np.sqrt(i_ref * i_test)[lit] / (i_ref + i_test)[lit]
    assert expected.mean() == pytest.approx(2 * math.sqrt(0.5) / 1.5, rel=1e-9)
    assert np.abs(contrast_hot[lit] - expected).max() < 1e-9
    assert np.abs(contrast_cold[lit] - 1.0).max() < 1e-9
    dphi = np.angle(np.exp(1j * (phase_hot - phase_cold)))[lit]
    assert np.abs(dphi).max() < 1e-9


def test_tr3_with_a_height_map_the_phase_is_the_height_alone() -> None:
    """Height (#173) and temperature on one mirror: the phase is that of the height map alone,
    the contrast follows the temperature (a Gaussian spot)."""
    amplitude = 30e-6  # mm
    spot = {"kind": "gauss", "value": 20.0, "x0": 0.8, "y0": -0.5, "width": 1.0}
    phase_h, contrast_h = _phase_contrast(_steps(height=amplitude))
    phase_ht, contrast_ht = _phase_contrast(
        _steps(height=amplitude, temperature=spot, coefficient=1e-2)
    )
    i_ref = image(mute="test_mirror").values
    lit = i_ref > 1e-2 * i_ref.max()
    dphi = np.angle(np.exp(1j * (phase_ht - phase_h)))[lit]
    assert np.abs(dphi).max() < 1e-9
    assert np.abs(contrast_ht - contrast_h)[lit].max() > 1e-3  # the hot spot lowers it


# ------------------------------------------------------------------------------------ TR4


def test_tr4_without_a_link_or_coefficient_nothing_changes() -> None:
    plain = image()
    no_coefficient = image({"value": 40.0}, 0.0)
    no_link = image(None, 1e-3)
    assert np.array_equal(no_coefficient.values, plain.values)
    assert np.array_equal(no_link.values, plain.values)


def test_tr4_bad_maps_are_refused() -> None:
    with pytest.raises(ExecutionError, match="NaN"):
        image({"kind": "holes", "value": 1.0}, 1e-3)
    with pytest.raises(ExecutionError, match="negative"):
        image({"value": 200.0}, -1e-2)


def test_tr4_the_input_takes_temperature_maps_only() -> None:
    d = json.loads(SYSTEM.read_text(encoding="utf-8"))
    g = graph_from_raytatouille(d)
    reg, _ = _setup()
    g.add(Node("hmap", "test.height"))
    g.connect(("hmap", "height"), ("test_mirror", "temperature"))
    assert "graph.data_type_mismatch" in {x.code for x in validate(g, reg)}


# ------------------------------------------------------------------------------------ TR5


@pytest.mark.parametrize("hot", ["test_mirror", "h_test_mirror"])
def test_tr5_only_the_system_of_the_hot_mirror_changes(hot: str) -> None:
    d = json.loads(SYSTEM.read_text(encoding="utf-8"))
    c, dt = 2e-3, 50.0

    def both(linked: bool) -> dict[str, Image]:
        m = add_raytatouille(model_from_raytatouille(d), d, "h_")
        reg, ev = _setup()
        if linked:
            m.add(Node("tmap", "test.temperature", params={"value": dt}))
            m.links.append(Link(("tmap", "temperature"), (hot, "temperature")))
            m.nodes[hot].params["thermoreflectance"] = c
        ex = Executor(unroll(m, reg), reg, ev, {"rings": 10, "pixels": [32, 24]})
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return {cam: ex.evaluate(cam, "image") for cam in ("camera", "h_camera")}

    cold, warm = both(False), both(True)
    changed = "camera" if hot == "test_mirror" else "h_camera"
    other = "h_camera" if changed == "camera" else "camera"
    assert np.array_equal(warm[other].values, cold[other].values)
    assert not np.allclose(warm[changed].values, cold[changed].values)
    # the two-arm image of the hot system: the cold arms with the test arm's power times g
    assert warm[changed].power != pytest.approx(cold[changed].power, rel=1e-3)


# ------------------------------------------------------------------------------------ TR7–TR9

#: the four-step phase against the closed form: the optical paths (some 200 mm) carry rounding of
#: order 1e-14 mm, 1e-10 rad (measured up to 8e-10 rad)
PHASE_TOLERANCE = 5e-9


def _lit() -> Any:
    i_ref = image(mute="test_mirror").values
    lit = i_ref > 1e-2 * i_ref.max()
    assert lit.sum() > 500
    return lit


@pytest.mark.parametrize("mode", ["paths", "nodes"])
def test_tr7_the_phase_of_the_reflection_shifts_the_fringes(mode: str) -> None:
    c_phi, dt = 0.02, 30.0  # 0.6 rad
    hot = {"value": dt}
    phase_cold, _ = _phase_contrast(_steps(mode=mode))
    phase_hot, contrast_hot = _phase_contrast(_steps(temperature=hot, phase=c_phi, mode=mode))
    lit = _lit()
    dphi = np.angle(np.exp(1j * (phase_hot - phase_cold)))[lit]
    assert np.abs(dphi + c_phi * dt).max() < PHASE_TOLERANCE
    assert np.abs(contrast_hot[lit] - 1.0).max() < 1e-9
    # each arm alone: a uniform phase leaves the image as it was
    cold = image(mute="reference_mirror", mode=mode).values
    shifted = image(hot, 0.0, phase=c_phi, mute="reference_mirror", mode=mode).values
    assert np.abs(shifted - cold).max() < 1e-12 * cold.max()


def test_tr7_with_reflectance_and_phase_together() -> None:
    """C_TR and C_φ together: the contrast of TR3 and the phase of TR7."""
    c, c_phi, dt = -1e-2, 0.02, 50.0  # g = 0.5, 1 rad
    hot = {"value": dt}
    phase_cold, _ = _phase_contrast(_steps())
    phase_hot, contrast_hot = _phase_contrast(_steps(temperature=hot, coefficient=c, phase=c_phi))
    lit = _lit()
    dphi = np.angle(np.exp(1j * (phase_hot - phase_cold)))[lit]
    assert np.abs(dphi + c_phi * dt).max() < PHASE_TOLERANCE
    assert np.abs(contrast_hot[lit] - 2 * math.sqrt(0.5) / 1.5).max() < 1e-9


def test_tr8_the_phase_is_the_same_at_another_wavelength() -> None:
    c_phi, dt, lam = 0.02, 30.0, 0.5
    hot = {"value": dt}
    phase_cold, _ = _phase_contrast(_steps(wavelength_um=lam))
    phase_hot, _ = _phase_contrast(_steps(temperature=hot, phase=c_phi, wavelength_um=lam))
    i_ref = image(mute="test_mirror", wavelength_um=lam).values
    lit = i_ref > 1e-2 * i_ref.max()
    dphi = np.angle(np.exp(1j * (phase_hot - phase_cold)))[lit]
    assert np.abs(dphi + c_phi * dt).max() < PHASE_TOLERANCE


def test_tr9_a_gaussian_phase_profile_is_returned() -> None:
    c_phi, peak = 0.02, 20.0  # 0.4 rad at the peak
    spot = {"kind": "gauss", "value": peak, "x0": 0.8, "y0": -0.5, "width": 1.0}
    phase_cold, _ = _phase_contrast(_steps())
    phase_hot, _ = _phase_contrast(_steps(temperature=spot, phase=c_phi))
    cold = image(mute="reference_mirror")
    uu, vv = pixel_centres(cold)
    inside = (np.hypot(uu, vv) < 2.2) & (cold.values > 0.5 * cold.values.max())
    assert inside.sum() > 800
    recovered = -np.angle(np.exp(1j * (phase_hot - phase_cold)))[inside] / c_phi
    expected = gaussian(uu, vv, peak, 0.8, -0.5, 1.0)[inside]
    assert np.abs(recovered - expected).max() < 1e-2 * peak
    nodes = image(spot, 0.0, phase=c_phi, mode="nodes")
    paths = image(spot, 0.0, phase=c_phi)
    assert np.abs(paths.values - nodes.values).max() < 1e-9 * paths.values.max()


def test_tr4_without_a_phase_coefficient_nothing_changes() -> None:
    plain = image()
    assert np.array_equal(image({"value": 40.0}, 0.0, phase=0.0).values, plain.values)
    assert np.array_equal(image(None, 0.0, phase=0.02).values, plain.values)


def test_tr7_the_phase_of_the_reflection_in_the_field_image() -> None:
    pytest.importorskip("fieldtracing")
    c_phi, dt = 0.02, 30.0
    phase_cold, contrast_cold = _phase_contrast(_steps(fields=True))
    phase_hot, _ = _phase_contrast(_steps(temperature={"value": dt}, phase=c_phi, fields=True))
    lit = contrast_cold > 0.5
    assert lit.sum() > 100
    dphi = np.angle(np.exp(1j * (phase_hot - phase_cold)))[lit]
    assert np.abs(dphi + c_phi * dt).max() < PHASE_TOLERANCE
