"""A layered sample in the measuring arm (#175 L2): a transparent layer on a substrate as the
surfaces of one Raytatouille element, its inputs `interfaces` (height maps of the surfaces, top
down) and `index_path` (the single-pass path by the change of the layer's index).

The sample replaces the test mirror of the Michelson (`tests/data/michelson.rtt.json`, vacuum as
the medium, so a mirror moved by z lengthens its arm's path by exactly 2 z): a `lens` element with
the surfaces S1 (top of the layer), S2 (layer/substrate) and S3 (the substrate's bottom), the
paths "top" (reflection at S1) and "layer" (refract at S1, reflect at S2, refract at S1).

Reference cases (independent of the code under test):

- L2a uniform maps on the interfaces equal the surfaces moved: all of them by h equal the sample's
  drive −h (heights towards the light, the local z of the surfaces along the incident light),
  the top alone S1 placed at −h, the bottom alone S2 at d − h – the same camera image.
- L2b two correlograms: a BK7 layer, d = 4 µm (n·d = 6.1 µm, the envelope's 1/e half-width
  0.88 µm), white light (Gaussian spectrum in k, 13 wavelengths); scanning the reference mirror
  gives two envelopes n_g·d apart, n_g = n − λ dn/dλ from the Sellmeier formula of N-BK7
  (SCHOTT data sheet), weighted over the spectrum – not n·d (95 nm less).
- L2c a uniform index path Δ shifts the phase of the lower reflection by 2 k Δ – the image equals
  the one with the reference arm shortened by 2 Δ (its mirror moved by −Δ; exactly: vacuum) –
  and leaves the top reflection
  bit for bit; through a transparent substrate (reflection at S3) also 2 Δ: a pass down and up.
  Along whole paths, node-wise and as fields (H).
- L2d the freely expanding, uniformly heated plate: top raised by α ΔT d, index path
  (dn/dT) ΔT d; the OPL of the layer reflection less that of the top reflection changes by
  2 d (n α + dn/dT) ΔT (derivation in docs/testfaelle.md), measured by four phase steps.
- L2e no link: nothing changes; a second source (#176) is unaffected; bad inputs are refused.
"""

from __future__ import annotations

import copy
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
D_MM = 0.1  # layer thickness
HALF = 3.0  # mm, half width of the test maps (beyond the beam radius 2.5 mm)

#: N-BK7, SCHOTT data sheet: Sellmeier B1..B3, C1..C3 (µm²), index relative to air
BK7_B = (1.03961212, 0.231792344, 1.01046945)
BK7_C = (6.00069867e-03, 2.00179144e-02, 103.560653)
BK7_AGF = (
    "NM N-BK7 2 517642.251 1.5168 64.17 0 1\n"
    "CD 1.03961212 6.00069867E-03 0.231792344 2.00179144E-02 1.01046945 103.560653 0 0\n"
    "LD 0.3 2.5\n"
)

MAPS = NodeType(
    "test.layer_maps",
    Category.DATA,
    (
        data_out("interfaces", "height_maps", "interfaces"),
        data_out("index_path", "height_map", "index path"),
        data_out("temperature", "temperature_map", "temperature"),
    ),
    (ParamSpec("heights", "numbers", []), ParamSpec("index", "number", 0.0)),
)


def _maps(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> Any:
    shape = (21, 21)
    extent = (-HALF, HALF, -HALF, HALF)
    if socket == "interfaces":
        return [HeightMap(np.full(shape, float(h)), extent) for h in node.params["heights"]]
    if socket == "temperature":
        return TemperatureMap(np.full(shape, 1.0), extent)
    return HeightMap(np.full(shape, float(node.params["index"])), extent)


def _event(surface: str, kind: str) -> dict[str, str]:
    return {"surface": surface, "kind": kind}


PATHS = {
    "top": [_event("S1", "reflect")],
    "layer": [_event("S1", "refract"), _event("S2", "reflect"), _event("S1", "refract")],
    # through a transparent substrate to its bottom and back
    "deep": [
        _event("S1", "refract"),
        _event("S2", "refract"),
        _event("S3", "reflect"),
        _event("S2", "refract"),
        _event("S1", "refract"),
    ],
}


def layered(
    paths: tuple[str, ...] = ("top", "layer"),
    *,
    layer: str = "CONST:1.5",
    substrate: str = "CONST:1.2,7.0",
    thickness: float = D_MM,
    top_z: float = 0.0,
    bottom_z: float | None = None,
) -> dict[str, Any]:
    """The Michelson with the layered sample in the test arm (vacuum)."""
    d: dict[str, Any] = json.loads(SYSTEM.read_text(encoding="utf-8"))
    d["environment"] = {"medium": "VACUUM"}
    bottom = thickness if bottom_z is None else bottom_z
    ap = {"type": "circular", "radius": 12.5}
    d["root"]["children"][2] = {
        "type": "lens",
        "name": "sample",
        "pose": {"position": [0.0, 50.0, 50.0], "rotation_deg": [-90.0, 0.0, 0.0]},
        "material": [layer, substrate],
        "surfaces": [
            {"id": "S1", "pose": {"position": [0.0, 0.0, top_z]}, "aperture": ap},
            {"id": "S2", "pose": {"position": [0.0, 0.0, bottom]}, "aperture": ap},
            {"id": "S3", "pose": {"position": [0.0, 0.0, thickness + 1.0]}, "aperture": ap},
        ],
    }
    reference = d["paths"][0]
    d["paths"] = [reference] + [
        {
            "name": name,
            "events": [
                _event("BS", "reflect"),
                *PATHS[name],
                _event("BS", "transmit"),
                _event("DET", "transmit"),
            ],
        }
        for name in paths
    ]
    return d


def _setup() -> tuple[Any, dict[str, Any]]:
    reg = builtin_registry()
    reg.add(MAPS)
    ev = dict(EVALUATORS)
    ev["test.layer_maps"] = _maps
    return reg, ev


def image(
    d: dict[str, Any],
    *,
    heights: list[float] | None = None,
    index: float | None = None,
    reference: float = 0.0,
    drive: float = 0.0,
    mode: str = "paths",
    fields: bool = False,
    pixels: tuple[int, int] = (32, 24),
    rings: int = 8,
    materials: Any = None,
    half_size: list[float] | None = None,
) -> Image:
    """The camera image; `heights`: uniform maps at the input interfaces (top down), `index`:
    a uniform map at the input index_path, `reference`/`drive`: the drives of the reference
    mirror and of the sample."""
    d = copy.deepcopy(d)
    shared: dict[str, Any] = {"rings": rings, "pixels": list(pixels), "rtt_execution": mode}
    if fields:  # a 1 mm Gaussian beam the propagation resolves quickly (as W18)
        d["aperture"] = {"type": "epd", "value": 1.0}
        shared.update({"rings": 20, "pixels": [32, 32], "gaussian_waist": 0.5})
    g: Graph = graph_from_raytatouille(d)
    if fields:
        g.nodes["camera"].params["half_size"] = [0.3, 0.3]
        for link in g.links_to("camera"):
            g.set_transport(link, "H")
    if half_size is not None:
        g.nodes["camera"].params["half_size"] = half_size
    reg, ev = _setup()
    g.nodes["reference_mirror"].params["drive"] = reference
    g.nodes["sample"].params["drive"] = drive
    g.add(Node("maps", "test.layer_maps", params={"heights": heights or [], "index": index or 0}))
    if heights is not None:
        g.connect(("maps", "interfaces"), ("sample", "interfaces"))
    if index is not None:
        g.connect(("maps", "index_path"), ("sample", "index_path"))
    assert not [x for x in validate(g, reg) if x.severity == "error"]
    shared["system"] = rt.System.from_json(json.dumps(d))
    if materials is not None:
        shared["materials"] = materials
    ex = Executor(g, reg, ev, shared, available=WITH_FIELDS)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        im: Image = ex.evaluate("camera", "image")
    return im


def _close(a: Image, b: Image, tolerance: float) -> float:
    """Largest difference of two images relative to the peak of the first."""
    scale = float(np.abs(a.values).max())
    assert scale > 0
    difference = float(np.abs(a.values - b.values).max()) / scale
    assert difference < tolerance, difference
    return difference


# ------------------------------------------------------------------------------------ L2a


def test_l2a_the_sample_is_one_section_with_the_layer_inputs() -> None:
    d = layered()
    g = graph_from_raytatouille(d)
    sample = g.nodes["sample"]
    assert sample.type_id == "rtt.section"
    assert sample.params["surfaces"] == ["S1", "S2", "S3"]
    reg, _ = _setup()
    g.add(Node("maps", "test.layer_maps"))
    g.connect(("maps", "interfaces"), ("sample", "interfaces"))
    g.connect(("maps", "index_path"), ("sample", "index_path"))
    assert not [x for x in validate(g, reg) if x.severity == "error"]
    wrong = graph_from_raytatouille(d)
    wrong.add(Node("maps", "test.layer_maps"))
    wrong.connect(("maps", "index_path"), ("sample", "interfaces"))  # one map, not a list
    wrong.connect(("maps", "temperature"), ("sample", "index_path"))
    codes = [x.code for x in validate(wrong, reg)]
    assert codes.count("graph.data_type_mismatch") == 2


@pytest.mark.parametrize("case", ["all", "top", "bottom"])
def test_l2a_uniform_interfaces_move_the_surfaces(case: str) -> None:
    h = LAMBDA_MM / 8  # off the fringe's symmetric points
    ref = LAMBDA_MM / 16
    d = layered()
    if case == "all":
        mapped = image(d, heights=[h, h, h], reference=ref)
        moved = image(d, drive=-h, reference=ref)
    elif case == "top":
        mapped = image(d, heights=[h], reference=ref)
        moved = image(layered(top_z=-h), reference=ref)
    else:
        mapped = image(d, heights=[0.0, h], reference=ref)
        moved = image(layered(bottom_z=D_MM - h), reference=ref)
    _close(moved, mapped, 1e-8)  # measured 5.1e-10 (all), 3.2e-11 (top), 0 (bottom)
    assert float(np.abs(moved.values - image(d, reference=ref).values).max()) > 0.05 * float(
        moved.values.max()
    )


# ------------------------------------------------------------------------------------ L2b


def bk7(wavelength_um: Any) -> Any:
    """Index of N-BK7 (relative to air) from its Sellmeier formula (SCHOTT data sheet)."""
    l2 = np.asarray(wavelength_um, dtype=float) ** 2
    return np.sqrt(1 + sum(b * l2 / (l2 - c) for b, c in zip(BK7_B, BK7_C, strict=True)))


def group_index(wavelength_um: Any) -> Any:
    """n_g = n − λ dn/dλ of N-BK7, dn/dλ by a central difference of the Sellmeier formula."""
    step = 1e-4
    slope = (bk7(wavelength_um + step) - bk7(wavelength_um - step)) / (2 * step)
    return bk7(wavelength_um) - wavelength_um * slope


def test_l2b_two_correlograms_a_group_index_apart() -> None:
    """White light: 13 wavelengths equally spaced in k = 2π/λ about λ₀ = 0.6 µm (Δk = 250/mm),
    Gaussian weights exp(−(k − k₀)²/(2σ²)) with σ = 800/mm (power per wavelength). Scanning the
    reference mirror by z changes its arm by 2 z, so a reflection whose phase is φ(k) gives the
    correlogram Σ w_k cos(φ(k) − 2 k z) about z = φ'(k)/2: z = 0 for the top, n_g(k)·d for the
    layer (φ = 2 k n(k) d). The envelope |Γ(z)| (analytic signal of the scan less its mean) has
    its centroid of |Γ|² at the w_k²-weighted mean of n_g d (Parseval). The sum over discrete k
    repeats after π/Δk = 12.6 µm, beyond both windows (±2 µm, steps of 64 nm). Measured: the top
    at −0.2 nm, the separation 2.0 nm above n_g d – Raytatouille's catalogue index is relative
    to air times n_air ≈ 1 + 2.7e-4 (1.7 nm); tolerance 10 nm."""
    d_layer = 0.004
    k0, dk, sigma = 2 * math.pi / 0.6e-3, 250.0, 800.0
    ks = k0 + dk * np.arange(-6, 7)
    weights = np.exp(-((ks - k0) ** 2) / (2 * sigma**2))
    wavelengths_um = 2 * math.pi / ks * 1e3
    d = layered(layer="SCHOTT:N-BK7", thickness=d_layer)
    d["wavelengths"] = [
        {"um": float(w), "weight": float(p), **({"reference": True} if i == 6 else {})}
        for i, (w, p) in enumerate(zip(wavelengths_um, weights, strict=True))
    ]
    lib = rt.MaterialLibrary()
    lib.add_catalog_text(BK7_AGF, "SCHOTT")
    expected_ng = float(np.sum(weights**2 * group_index(wavelengths_um)) / np.sum(weights**2))
    n0 = float(bk7(0.6))
    step = 0.064e-3  # mm, below λ/4 (Nyquist of the fringes of period λ/2)

    def scan(centre: float) -> tuple[Any, Any]:
        zs = centre + step * np.arange(-31, 32)
        values = [
            image(
                d, reference=float(z), materials=lib, pixels=(1, 1), rings=2, half_size=[0.1] * 2
            ).values[0, 0]
            for z in zs
        ]
        return zs, np.asarray(values)

    def centroid(zs: Any, values: Any) -> float:
        ac = values - values.mean()
        spectrum = np.fft.fft(ac)
        h = np.zeros(len(ac))
        h[0] = 1.0
        h[1 : (len(ac) + 1) // 2] = 2.0
        envelope2 = np.abs(np.fft.ifft(spectrum * h)) ** 2
        return float(np.sum(zs * envelope2) / np.sum(envelope2))

    z_top = centroid(*scan(0.0))
    z_layer = centroid(*scan(expected_ng * d_layer))
    separation = z_layer - z_top
    # Raytatouille takes a catalogue index relative to air times n_air (≈ 1 + 2.7e-4): +2 nm
    assert abs(z_top) < 5e-6
    assert separation == pytest.approx(expected_ng * d_layer, abs=10e-6)
    assert abs(separation - n0 * d_layer) > 80e-6  # the phase index would be 95 nm off


# ------------------------------------------------------------------------------------ L2c


@pytest.mark.parametrize("mode", ["paths", "nodes"])
def test_l2c_the_index_path_shifts_the_lower_reflection(mode: str) -> None:
    delta = 3 * LAMBDA_MM / 32  # mm, single pass
    ref = LAMBDA_MM / 16
    top = layered(("top",))
    assert np.array_equal(
        image(top, index=delta, reference=ref, mode=mode).values,
        image(top, reference=ref, mode=mode).values,
    )
    lower = layered(("layer",))
    shifted = image(lower, index=delta, reference=ref, mode=mode)
    # measured 4.6e-10, node-wise 7.3e-10
    _close(image(lower, reference=ref - delta, mode=mode), shifted, 1e-8)
    assert float(np.abs(shifted.values - image(lower, reference=ref, mode=mode).values).max()) > (
        0.05 * float(shifted.values.max())
    )


def test_l2c_through_a_transparent_substrate_two_passes() -> None:
    delta = 3 * LAMBDA_MM / 32
    deep = layered(("deep",), substrate="CONST:1.6")
    _close(image(deep, reference=-delta), image(deep, index=delta), 1e-8)  # measured 2.0e-10


def test_l2c_the_index_path_in_the_field_image() -> None:
    pytest.importorskip("fieldtracing")
    delta = 3 * LAMBDA_MM / 32
    lower = layered(("layer",))
    moved = image(lower, reference=-delta, fields=True)
    _close(moved, image(lower, index=delta, fields=True), 1e-8)  # measured 2.3e-10


# ------------------------------------------------------------------------------------ L2d


def _phase_steps(d: dict[str, Any], **kw: Any) -> float:
    """The interferogram's phase at the camera's centre from four reference positions (phase
    steps of π/2: the mirror moves by λ/8 in vacuum)."""
    frames = [
        image(d, reference=LAMBDA_MM / 8 * i, pixels=(1, 1), half_size=[0.1, 0.1], **kw).values[
            0, 0
        ]
        for i in range(4)
    ]
    return math.atan2(frames[3] - frames[1], frames[0] - frames[2])


def test_l2d_the_freely_expanding_plate() -> None:
    """An epoxy-like layer (n = 1.5, α = 6e-5/K, dn/dT = −1e-4/K) heated by ΔT = 10 K, free to
    expand from the substrate: the top rises by α ΔT d, the index path is (dn/dT) ΔT d. The OPL
    of the layer reflection less the top reflection changes by 2 d (n α + dn/dT) ΔT."""
    n, alpha, dndt, dt = 1.5, 6e-5, -1e-4, 10.0
    rise = alpha * dt * D_MM
    index = dndt * dt * D_MM
    k = 2 * math.pi / LAMBDA_MM
    change = {}
    for path in ("top", "layer"):
        d = layered((path,))
        cold = _phase_steps(d)
        hot = _phase_steps(d, heights=[rise, 0.0], index=index)
        change[path] = math.remainder(hot - cold, 2 * math.pi)
    expected = 2 * D_MM * (n * alpha + dndt) * dt  # mm, −20 nm
    # the phase turns by s·k·(change of the test arm's OPL), s = ±1 by the phase convention;
    # the risen top shortens the arm by 2 α ΔT d, which fixes s
    assert abs(change["top"] / k) == pytest.approx(2 * rise, rel=1e-6)
    s = -math.copysign(1.0, change["top"])
    measured = (change["layer"] - change["top"]) / k
    assert measured == pytest.approx(s * expected, abs=1e-9)  # mm; measured 6e-15


# ------------------------------------------------------------------------------------ L2e


def test_l2e_without_a_link_nothing_changes() -> None:
    d = layered()
    plain_graph = graph_from_raytatouille(d)
    reg, ev = _setup()
    shared = {"system": rt.System.from_json(json.dumps(d)), "rings": 8, "pixels": [32, 24]}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        plain = Executor(plain_graph, reg, ev, dict(shared)).evaluate("camera", "image")
    unlinked = image(d)  # the map block is there, not linked
    assert np.array_equal(unlinked.values, plain.values)
    _close(plain, image(d, heights=[0.0, 0.0], index=0.0), 1e-12)


@pytest.mark.parametrize("linked", ["sample", "h_sample"])
def test_l2e_a_second_source_is_unaffected(linked: str) -> None:
    d = layered()

    def both(link: bool) -> dict[str, Image]:
        m = add_raytatouille(model_from_raytatouille(d), d, "h_")
        reg, ev = _setup()
        if link:
            m.add(Node("maps", "test.layer_maps", params={"heights": [2e-4], "index": 1e-4}))
            m.links.append(Link(("maps", "interfaces"), (linked, "interfaces")))
            m.links.append(Link(("maps", "index_path"), (linked, "index_path")))
        ex = Executor(unroll(m, reg), reg, ev, {"rings": 6, "pixels": [16, 12]})
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return {cam: ex.evaluate(cam, "image") for cam in ("camera", "h_camera")}

    plain, changed = both(False), both(True)
    hit = "camera" if linked == "sample" else "h_camera"
    other = "h_camera" if hit == "camera" else "camera"
    assert np.array_equal(changed[other].values, plain[other].values)
    assert not np.allclose(changed[hit].values, plain[hit].values)


def test_l2e_bad_inputs_are_refused() -> None:
    d = layered()
    with pytest.raises(ExecutionError, match="3 surfaces"):
        image(d, heights=[0.0, 0.0, 0.0, 0.0])
    g = graph_from_raytatouille(d)
    reg, ev = _setup()
    g.add(Node("maps", "test.layer_maps", params={"index": 1e-4}))
    g.connect(("maps", "index_path"), ("sample", "index_path"))
    g.nodes["sample"].params["layer_bottom"] = "S1"
    ex = Executor(g, reg, ev, {"system": rt.System.from_json(json.dumps(d)), "rings": 4})
    with pytest.raises(ExecutionError, match="layer_bottom"):
        ex.evaluate("camera", "image")
