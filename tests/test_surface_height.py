"""The input `height` of `rtt.mirror` (#173): a height map laid onto the mirror's surface.

Reference cases (independent of the code under test):

- the grid term: a constant map is −h inside, 0 (or −h with "edge") outside, over the aperture;
  a map with holes (NaN) is refused;
- sign: a uniform height h on the test mirror of a Michelson equals the mirror moved by h towards
  the light (its drive by −h: the local z of a Raytatouille mirror points along the incident
  light) – the same camera image;
- analytic: a sinusoidal height h(x) = A sin(2πx/Λ) on the test mirror; four reference positions
  (phase steps of π/2) give the interferogram's phase, which changes by 2 k h(x) against the plane
  mirror (normal incidence);
- without a link nothing changes.
"""

from __future__ import annotations

import json
import math
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from rtt_fusion.graph import Graph, Node, builtin_registry, graph_from_raytatouille, validate
from rtt_fusion.graph import surface_height as sh
from rtt_fusion.graph.backend_rtt import EVALUATORS
from rtt_fusion.graph.execute import Context, ExecutionError, Executor
from rtt_fusion.graph.heightmap import HeightMap
from rtt_fusion.graph.model import Category, NodeType, ParamSpec, data_out

rt = pytest.importorskip("raytatouille")

SYSTEM = Path(__file__).parent / "data" / "michelson.rtt.json"
LAMBDA_MM = 0.6328e-3

MAP_TYPE = NodeType(
    "test.height",
    Category.DATA,
    (data_out("height", "height_map", "height"),),
    (ParamSpec("kind", "text", "flat"), ParamSpec("value", "number", 0.0)),
)


def _map(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> HeightMap:
    n = 401
    half = 3.0  # mm, beyond the beam (radius 2.5 mm)
    c = (np.arange(n) + 0.5) * 2 * half / n - half
    xx, _ = np.meshgrid(c, c)
    value = float(node.params["value"])
    if node.params["kind"] == "sine":  # value = amplitude, period 2 mm along x
        heights = value * np.sin(2 * math.pi * xx / 2.0)
    else:
        heights = np.full_like(xx, value)
    return HeightMap(heights, (-half, half, -half, half))


def image(
    height: tuple[str, float] | None = None, drive: float = 0.0, reference: float = 0.0
) -> Any:
    d = json.loads(SYSTEM.read_text(encoding="utf-8"))
    g: Graph = graph_from_raytatouille(d)
    reg = builtin_registry()
    reg.add(MAP_TYPE)
    ev = dict(EVALUATORS)
    ev["test.height"] = _map
    g.nodes["test_mirror"].params["drive"] = drive
    g.nodes["reference_mirror"].params["drive"] = reference
    g.add(Node("map", "test.height", params={"kind": "flat", "value": 0.0}))
    if height is not None:
        g.nodes["map"].params.update({"kind": height[0], "value": height[1]})
        g.connect(("map", "height"), ("test_mirror", "height"))
        assert not [x for x in validate(g, reg) if x.severity == "error"]
    shared = {"system": rt.System.from_json(json.dumps(d)), "rings": 30, "pixels": [64, 8]}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return Executor(g, reg, ev, shared).evaluate("camera", "image")


def test_the_grid_term_covers_the_aperture() -> None:
    h = np.full((5, 7), 2e-5)
    term = sh.grid_term(h, (-0.35, 0.35, -0.25, 0.25), (1.0, 1.0))
    assert term["type"] == "grid_sag" and term["nx"] * term["spacing_x"] >= 2.0
    sag = np.array(term["sag"]).reshape(term["ny"], term["nx"])
    centre = sag[term["ny"] // 2, term["nx"] // 2]
    assert centre == pytest.approx(-2e-5) and sag[0, 0] == 0.0
    edge = sh.grid_term(h, (-0.35, 0.35, -0.25, 0.25), (1.0, 1.0), outside="edge")
    assert np.allclose(edge["sag"], -2e-5)
    big = sh.grid_term(np.zeros((10, 10)), (-0.005, 0.005, -0.005, 0.005), (20.0, 20.0))
    assert big["nx"] <= sh.MAX_NODES and big["ny"] <= sh.MAX_NODES
    with pytest.raises(sh.HeightError, match="NaN"):
        sh.grid_term(np.array([[0.0, np.nan]]), (-1, 1, -1, 1), None)


def test_without_a_link_nothing_changes() -> None:
    plain = image()
    linked_flat = image(("flat", 0.0))
    assert np.abs(linked_flat.values - plain.values).max() < 1e-9 * plain.values.max()


def test_a_uniform_height_is_the_mirror_moved_towards_the_light() -> None:
    h = LAMBDA_MM / 8  # a quarter fringe; the reference off the symmetric working point
    ref = LAMBDA_MM / 16
    raised = image(("flat", h), reference=ref)
    moved = image(drive=-h, reference=ref)
    away = image(drive=h, reference=ref)
    scale = moved.values.max()
    assert np.abs(raised.values - moved.values).max() < 1e-6 * scale
    assert np.abs(raised.values - away.values).max() > 0.1 * scale


def test_a_sinusoidal_height_shifts_the_phase_by_2kh() -> None:
    amplitude = 30e-6  # mm
    k = 2 * math.pi / LAMBDA_MM
    steps = [LAMBDA_MM / 8 * i for i in range(4)]  # reference path 2δ: phase steps of π/2

    def phase(height: tuple[str, float] | None) -> Any:
        frames = [image(height, reference=s).values[4] for s in steps]
        return np.arctan2(frames[3] - frames[1], frames[0] - frames[2])

    flat = phase(None)
    sine = phase(("sine", amplitude))
    dphi = np.angle(np.exp(1j * (sine - flat)))
    u = np.linspace(-4.0, 4.0, 64, endpoint=False) + 4.0 / 64  # pixel centres (half width 4 mm)
    inside = np.abs(u) < 2.0
    expected = 2 * k * amplitude * np.sin(2 * math.pi * u / 2.0)
    err = min(np.abs(dphi - s * expected)[inside].max() for s in (1, -1))
    # the pixels (1/16 of the period) and the ray density smooth the sine by a few per cent
    assert np.abs(dphi[inside]).max() == pytest.approx(2 * k * amplitude, rel=0.05)
    assert err < 0.05 * 2 * k * amplitude


def test_a_map_with_holes_is_refused() -> None:
    d = json.loads(SYSTEM.read_text(encoding="utf-8"))
    g = graph_from_raytatouille(d)
    reg = builtin_registry()
    holes = NodeType("test.holes", Category.DATA, (data_out("height", "height_map", "height"),))
    reg.add(holes)
    ev = dict(EVALUATORS)
    ev["test.holes"] = lambda ctx, node, socket, inputs: HeightMap(
        np.array([[0.0, np.nan]]), (-1.0, 1.0, -1.0, 1.0)
    )
    g.add(Node("map", "test.holes"))
    g.connect(("map", "height"), ("test_mirror", "height"))
    ex = Executor(g, reg, ev, {"system": rt.System.from_json(json.dumps(d)), "rings": 5})
    with pytest.raises(ExecutionError, match="NaN"):
        ex.evaluate("camera", "image")
