"""#155: the weights of wavelengths and field points of a Raytatouille system
(`wavelengths[].weight`, `fields.points[].weight`) scale the power of the coherence groups of
`rtt.source`.

Expected values are analytic (power through a stop: π r² Σ w_λ·w_field; two-beam interference
with two wavelengths: I(Δ) ∝ Σ w_i (1 + cos(4πΔ/λ_i))) or follow from the definition (weights 1
or none: the same image bit for bit; weight 0: the group is not started).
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
    backend_rtt,
    graph_from_raytatouille,
    model_from_raytatouille,
    unroll,
    workflow,
)
from rtt_fusion.graph.execute import Executor
from rtt_fusion.graph.imaging import Image

rt = pytest.importorskip("raytatouille")

DATA = Path(__file__).parent / "data"
MODES = ("paths", "nodes")


def _stop_system(w_lambda: tuple[Any, Any], w_field: tuple[Any, Any]) -> dict[str, Any]:
    """Stop (radius 1 mm) -> detector, two wavelengths and two field points; a weight None is left
    out of the system."""

    def entry(base: dict[str, Any], w: Any) -> dict[str, Any]:
        return base if w is None else {**base, "weight": w}

    return {
        "schema_version": "0.9.0",  # readable by raytatouille 0.9 (CI) and newer
        "name": "weights",
        "units": {"length": "mm", "wavelength": "um"},
        "wavelengths": [
            entry({"um": 0.55, "reference": True}, w_lambda[0]),
            entry({"um": 0.60}, w_lambda[1]),
        ],
        "aperture": {"type": "epd", "value": 2.0},
        "fields": {
            "type": "angle_deg",
            "points": [entry({}, w_field[0]), entry({"y": 1.0}, w_field[1])],
        },
        "root": {
            "type": "assembly",
            "name": "s",
            "children": [
                {
                    "type": "stop",
                    "name": "stop",
                    "surfaces": [{"id": "STO", "aperture": {"type": "circular", "radius": 1.0}}],
                },
                {
                    "type": "detector",
                    "name": "img",
                    "pose": {"position": [0, 0, 10]},
                    "surfaces": [{"id": "IMG", "aperture": {"type": "circular", "radius": 3.0}}],
                },
            ],
        },
        "paths": [{"name": "main", "events": "auto"}],
    }


def _stop_image(system: dict[str, Any], mode: str) -> Image:
    reg, ev = workflow.registry()
    g = unroll(model_from_raytatouille(system), reg)
    ex = Executor(
        g,
        reg,
        {**backend_rtt.EVALUATORS, **ev},
        {"rings": 12, "pixels": [128, 128], "rtt_execution": mode},
        available=workflow.available(),
    )
    det = next(n for n in g.nodes if g.nodes[n].type_id == "rtt.detector")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        im: Image = ex.evaluate(det, "image")
    return im


# ---------------------------------------------------------------------------- W102


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize(
    ("w_lambda", "w_field"),
    [((1, 1), (1, 1)), ((1, 0.1), (1, 1)), ((1, 1), (1, 0.25)), ((0.5, 2), (0.3, 1))],
)
def test_w102_power_through_a_stop(
    mode: str, w_lambda: tuple[float, float], w_field: tuple[float, float]
) -> None:
    # every group passes the stop with π r² (irradiance 1 W/mm²), scaled by w_λ · w_field
    expected = math.pi * sum(a * b for a in w_lambda for b in w_field)
    im = _stop_image(_stop_system(w_lambda, w_field), mode)
    assert im.power == pytest.approx(expected, rel=5e-3)


@pytest.mark.parametrize("mode", MODES)
def test_w102_weight_zero_starts_no_rays(mode: str, monkeypatch: pytest.MonkeyPatch) -> None:
    started: list[tuple[int, int]] = []
    start = backend_rtt._start_rays

    def spy(ctx: Any, compiled: Any, path: str, rings: int, field: int, wl: int, *a: Any) -> Any:
        started.append((field, wl))
        return start(ctx, compiled, path, rings, field, wl, *a)

    monkeypatch.setattr(backend_rtt, "_start_rays", spy)
    im = _stop_image(_stop_system((1, 0), (1, 1)), mode)
    assert started and all(wl == 0 for _, wl in started)
    assert im.power == pytest.approx(2 * math.pi, rel=5e-3)


# ---------------------------------------------------------------------------- W103


def _michelson_power(delta_mm: float, weights: tuple[float, float], mode: str) -> float:
    """The Michelson of Raytatouille's references (ideal splitter and mirrors, untilted), the test
    mirror moved back by Δ, two wavelengths with `weights`: the power on the camera."""
    d: dict[str, Any] = json.loads((DATA / "michelson.rtt.json").read_text(encoding="utf-8"))
    d["wavelengths"] = [
        {"um": 0.6328, "reference": True, "weight": weights[0]},
        {"um": 0.5, "weight": weights[1]},
    ]
    mirror = next(c for c in d["root"]["children"] if c["name"] == "test mirror")
    mirror["pose"]["position"][1] = {"value": 50.0 + delta_mm, "variable": True}
    system = rt.System.from_json(json.dumps(d))
    from rtt_fusion.graph import builtin_registry

    g = graph_from_raytatouille(d)
    ex = Executor(
        g,
        builtin_registry(),
        dict(backend_rtt.EVALUATORS),
        {"system": system, "rtt_execution": mode, "rings": 12, "pixels": [64, 64]},
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        im: Image = ex.evaluate("camera", "image")
    return float(im.power)


@pytest.mark.parametrize("mode", MODES)
def test_w103_two_wavelength_beat(mode: str) -> None:
    # I(Δ) = Σ w_i (1 + cos(4πΔ/λ_i)), relative to Δ = 0: equal weights and (1; 0.25) differ
    weights = (1.0, 0.25)
    lambdas_mm = (0.6328e-3, 0.5e-3)

    def closed(delta: float) -> float:
        return sum(
            w * (1 + math.cos(4 * math.pi * delta / lam))
            for w, lam in zip(weights, lambdas_mm, strict=True)
        ) / (2 * sum(weights))

    p0 = _michelson_power(0.0, weights, mode)
    for delta in (0.6328e-3 / 4, 0.5e-3 / 4, 0.31e-3, 0.9e-3):
        assert _michelson_power(delta, weights, mode) / p0 == pytest.approx(closed(delta), abs=2e-3)


# ---------------------------------------------------------------------------- W104


@pytest.mark.parametrize("mode", MODES)
def test_w104_weights_one_or_none_change_nothing(mode: str) -> None:
    plain = _stop_image(_stop_system((None, None), (None, None)), mode)
    ones = _stop_image(_stop_system((1, 1.0), (1.0, 1)), mode)
    assert np.array_equal(plain.values, ones.values)
    assert plain.power == ones.power
