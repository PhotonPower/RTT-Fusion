"""W105–W107: height maps (data type `height_map`, KL-interferometry concept gap V2).

References by definition: the display shows the heights ×1e6 (mm → nm) on the same grid and keeps
the blanks; port data carries a height map bit for bit (NaN included); the statistics of a known
map are its mean, rms and peak-to-valley; a view of another block keeps its unit in
`display.image`, and a view with curves goes through `display.plot` unchanged.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from rtt_fusion import portdata
from rtt_fusion.graph import Graph, Node, builtin_registry, display
from rtt_fusion.graph.display import Curve, View
from rtt_fusion.graph.execute import Context, ExecutionError
from rtt_fusion.graph.heightmap import HeightMap
from rtt_fusion.graph.imaging import Image
from rtt_fusion.graph.model import DATA_TYPES


def _map() -> HeightMap:
    h = np.array([[0.0, 1e-4, np.nan], [2e-4, -1e-4, 3e-4]])
    q = np.array([[1.0, 0.5, 0.0], [0.9, 0.8, 0.7]])
    return HeightMap(h, (-0.03, 0.03, -0.02, 0.02), quality=q, note="1 of 6 pixels without height")


def _view(type_id: str, value: object, title: str = "") -> View:
    g = Graph()
    g.add(Node("d", type_id, params={"title": title} if title else {}))
    v: View = display.EVALUATORS[type_id](Context(g), g.nodes["d"], "view", {"in": value})
    return v


def test_height_map_is_a_data_type_with_a_display() -> None:
    assert "height_map" in DATA_TYPES
    reg = builtin_registry()
    display.register(reg)
    t = reg.get("display.height_map")
    assert t is not None
    assert [s.name for s in t.sockets] == ["in", "view"]
    assert t.sockets[0].accepts == frozenset({"height_map"})


def test_display_shows_nanometres_and_keeps_blanks() -> None:
    hm = _map()
    v = _view("display.height_map", hm, "Topography")
    assert v.kind == "image" and v.title == "Topography" and v.unit == "nm"
    assert v.image is not None and v.image.extent == hm.extent
    assert np.array_equal(np.isnan(v.image.values), np.isnan(hm.heights))
    ok = ~np.isnan(hm.heights)
    assert np.array_equal(v.image.values[ok], hm.heights[ok] * 1e6)
    assert v.image.note == hm.note


def test_display_refuses_an_image() -> None:
    with pytest.raises(ExecutionError, match="height map is expected"):
        _view("display.height_map", Image(np.ones((2, 2)), (0, 1, 0, 1)))


def test_port_data_round_trip(tmp_path: object) -> None:
    hm = _map()
    back = portdata.read(portdata.write(hm, str(tmp_path)), str(tmp_path))
    assert isinstance(back, HeightMap)
    assert np.array_equal(back.heights, hm.heights, equal_nan=True)
    assert np.array_equal(back.quality, hm.quality)
    assert back.extent == hm.extent and back.note == hm.note


def test_statistics_and_centres() -> None:
    hm = _map()
    h = np.array([0.0, 1e-4, 2e-4, -1e-4, 3e-4])
    s = hm.statistics()
    assert s["mean"] == pytest.approx(h.mean(), abs=1e-18)
    assert s["rms"] == pytest.approx(math.sqrt(np.mean((h - h.mean()) ** 2)), rel=1e-12)
    assert s["pv"] == pytest.approx(4e-4, rel=1e-12)
    assert s["valid"] == pytest.approx(5 / 6)
    u, v = hm.centres()
    assert np.allclose(u, [-0.02, 0.0, 0.02]) and np.allclose(v, [-0.01, 0.01])
    empty = HeightMap(np.full((2, 2), np.nan), (0, 1, 0, 1)).statistics()
    assert math.isnan(empty["rms"]) and empty["valid"] == 0.0


def test_shape_is_checked() -> None:
    with pytest.raises(ValueError, match="2D"):
        HeightMap(np.zeros(4), (0, 1, 0, 1))
    with pytest.raises(ValueError, match="quality"):
        HeightMap(np.zeros((2, 2)), (0, 1, 0, 1), quality=np.zeros((3, 3)))


def test_views_of_other_blocks_keep_their_axes() -> None:
    contrast = View(
        "image",
        "contrast",
        image=Image(np.full((2, 2), 0.5), (0, 1, 0, 1)),
        unit="1",
        x_label="x (mm)",
        y_label="y (mm)",
    )
    v = _view("display.image", contrast)
    assert v.unit == "1" and v.x_label == "x (mm)" and v.title == "contrast"
    plain = View("image", "camera", image=Image(np.ones((2, 2)), (0, 1, 0, 1)))
    assert _view("display.image", plain).unit == "W/mm² (rel.)"  # as before
    curves = View(
        "curves",
        "correlogram",
        curves=[Curve("signal", [0.0, 1.0], [2.0, 3.0])],
        x_label="z (µm)",
        y_label="intensity",
    )
    p = _view("display.plot", curves, "Pixel (3, 4)")
    assert p.kind == "curves" and p.title == "Pixel (3, 4)" and p.x_label == "z (µm)"
    assert [(c.name, c.x, c.y) for c in p.curves] == [("signal", [0.0, 1.0], [2.0, 3.0])]
