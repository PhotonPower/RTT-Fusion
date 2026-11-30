"""Meta blocks (R20): sweep, replicates, optimisation around the acyclic graph.

References, independent of the code under test – the two-beam interference of W5 on the axis of
the analytic Michelson: I(δ) = 2 I_Arm (1 + cos 2k₀δ), I_Arm = 1/4, δ the extra length of arm B:
- W24 sweep over δ: the centre follows I(δ) at every value; the source is computed once (cache:
  only the blocks behind the changed mirror run again).
- W25 replicates over δ equally spaced over one period λ/2: the mean image is 2 I_Arm on the axis
  (the cosine averages out); optimisation of δ within [λ/4, 3λ/4] for the maximum: δ = λ/2.
- W108 a sweep around a sweep: arm A longer by two inner steps moves the inner curve by two
  positions; the outer measure is the mean of the inner ones.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

from rtt_fusion._types import FloatArray
from rtt_fusion.graph import Node, meta
from rtt_fusion.graph.execute import ExecutionError, Executor
from rtt_fusion.graph.meta import MetaResult

sys.path.insert(0, str(Path(__file__).parent))
from test_execute import I_ARM, WAVELENGTH_MM, michelson

X0 = 20.0  # position of mirror B along x (mm), see test_execute.michelson


def with_meta(type_id: str, **params: object) -> Executor:
    ex = michelson()
    meta.register(ex.registry)
    ex.evaluators.update(meta.EVALUATORS)
    ex.graph.add(
        Node(
            "m",
            type_id,
            params={
                "parameter": "mB.point[0]",
                "collect": "cam.image",
                "measure": "centre",
                **params,
            },
        )
    )
    return ex


def expected(delta: float) -> float:
    return float(2 * I_ARM * (1 + np.cos(2 * 2 * np.pi / WAVELENGTH_MM * delta)))


def test_w24_sweep_follows_two_beam_interference() -> None:
    deltas = np.linspace(0.0, WAVELENGTH_MM / 2, 9)
    ex = with_meta("meta.sweep", values=[X0 + d for d in deltas])
    out: MetaResult = ex.evaluate("m", "results")
    assert out.values == pytest.approx(list(X0 + deltas))
    assert out.measures == pytest.approx([expected(d) for d in deltas], abs=2e-3)
    assert ex.calls[("src", "out")] == 1  # upstream of the mirror: cached
    assert ex.calls[("mB", "out")] == len(deltas)
    assert ex.graph.nodes["mB"].params["point"] == [20.0, 0, 0]  # restored afterwards


def test_w25_replicates_average_and_optimum() -> None:
    n = 8
    deltas = [k * WAVELENGTH_MM / 2 / n for k in range(n)]  # one period of cos 2k₀δ
    ex = with_meta("meta.replicates", values=[X0 + d for d in deltas])
    out: MetaResult = ex.evaluate("m", "results")
    ny, nx = out.mean.values.shape
    centre = out.mean.values[ny // 2 - 1 : ny // 2 + 2, nx // 2 - 1 : nx // 2 + 2].mean()
    assert centre == pytest.approx(2 * I_ARM, abs=2e-3)
    ex = with_meta(
        "meta.optimise",
        bounds=[X0 + WAVELENGTH_MM / 4, X0 + 3 * WAVELENGTH_MM / 4],
        goal="maximum",
        tolerance=1e-7,
    )
    best: MetaResult = ex.evaluate("m", "results")
    assert best.best == pytest.approx(X0 + WAVELENGTH_MM / 2, abs=1e-3 * WAVELENGTH_MM)


def test_meta_errors() -> None:
    ex = with_meta("meta.sweep", values=[X0], parameter="nope.point[0]")
    with pytest.raises(ExecutionError, match="exec.param"):
        ex.evaluate("m", "results")
    ex = with_meta("meta.sweep", values=[X0], collect="m.results")
    with pytest.raises(ExecutionError, match="exec.cycle"):
        ex.evaluate("m", "results")


def test_w28_sweep_moves_a_raytatouille_mirror() -> None:
    """The `offset` of a Raytatouille block moves its element (R20b): a sweep of the test mirror
    of Raytatouille's Michelson along its normal gives two-beam interference with period λ/2 in
    the displacement and full contrast (equal arms)."""
    rt = pytest.importorskip("raytatouille")
    import json

    from scipy.optimize import curve_fit

    from rtt_fusion.graph import backend_rtt, builtin_registry, graph_from_raytatouille

    d = json.loads((Path(__file__).parent / "data" / "michelson.rtt.json").read_text("utf-8"))
    d["aperture"] = {"type": "epd", "value": 1.0}
    g = graph_from_raytatouille(d)
    reg = builtin_registry()
    ev = dict(backend_rtt.EVALUATORS)
    ev.update(meta.register(reg))
    lam = 0.6328e-3
    deltas = [k * lam / 2 / 8 for k in range(9)]
    g.add(
        Node(
            "m",
            "meta.sweep",
            params={
                "parameter": "test_mirror.offset[1]",  # the mirror's normal is y
                "collect": "camera.image",
                "measure": "centre",
                "values": deltas,
            },
        )
    )
    g.nodes["camera"].params["half_size"] = [0.2, 0.2]
    ex = Executor(
        g, reg, ev, {"system": rt.System.from_json(json.dumps(d)), "rings": 8, "pixels": [16, 16]}
    )
    out: MetaResult = ex.evaluate("m", "results")
    x = np.asarray(out.values)
    y = np.asarray(out.measures)

    def model(x: FloatArray, a: float, b: float, period: float, phase: float) -> FloatArray:
        return np.asarray(a + b * np.cos(2 * np.pi * x / period + phase), dtype=np.float64)

    p = curve_fit(model, x, y, p0=[y.mean(), (y.max() - y.min()) / 2, lam / 2, 0.0])[0]
    assert abs(p[2]) == pytest.approx(lam / 2, rel=1e-3)
    assert abs(p[1]) / p[0] == pytest.approx(1.0, abs=1e-2)  # contrast
    assert np.abs(model(x, *p) - y).max() < 1e-3 * y.max()
    assert g.nodes["test_mirror"].params.get("offset") in (None, [0.0, 0.0, 0.0])  # restored


def test_w35_phase_shifter_drives_a_mirror() -> None:
    """R22: the phase shifter linked to the mirror's drive input (and observing the camera)
    moves the mirror along its normal; the graph stays acyclic."""
    from rtt_fusion.graph import validate

    ex = michelson()
    meta.register(ex.registry)
    ex.evaluators.update(meta.EVALUATORS)
    deltas = [k * WAVELENGTH_MM / 16 for k in range(9)]  # over λ/2
    ex.graph.add(Node("ps", "meta.sweep", params={"measure": "centre", "values": deltas}))
    ex.graph.connect(("ps", "drive"), ("mB", "drive"))
    ex.graph.connect(("cam", "image"), ("ps", "observe"))
    assert not [d for d in validate(ex.graph, ex.registry) if d.severity == "error"]
    out: MetaResult = ex.evaluate("ps", "results")
    assert out.parameter == "mB.drive"
    assert out.measures == pytest.approx([expected(d) for d in deltas], abs=2e-3)
    assert ex.graph.nodes["mB"].params.get("drive") in (None, 0.0)  # restored


def test_w36_phase_shifter_on_a_raytatouille_mirror() -> None:
    """The drive of an imported mirror moves its element along the surface normal: in
    Raytatouille's Michelson the same interference as the offset sweep of W28 (period λ/2 in
    the displacement, full contrast), and the same values as an offset along the normal."""
    rt = pytest.importorskip("raytatouille")
    import json

    from scipy.optimize import curve_fit

    from rtt_fusion.graph import backend_rtt, builtin_registry, graph_from_raytatouille

    d = json.loads((Path(__file__).parent / "data" / "michelson.rtt.json").read_text("utf-8"))
    d["aperture"] = {"type": "epd", "value": 1.0}
    lam = 0.6328e-3
    deltas = [k * lam / 2 / 8 for k in range(9)]

    def sweep(link: bool) -> MetaResult:
        g = graph_from_raytatouille(d)
        reg = builtin_registry()
        ev = dict(backend_rtt.EVALUATORS)
        ev.update(meta.register(reg))
        g.nodes["camera"].params["half_size"] = [0.2, 0.2]
        if link:
            g.add(Node("ps", "meta.sweep", params={"measure": "centre", "values": deltas}))
            g.connect(("ps", "drive"), ("test_mirror", "drive"))
            g.connect(("camera", "image"), ("ps", "observe"))
        else:  # the test mirror's normal is ±y in its parent frame
            g.add(
                Node(
                    "ps",
                    "meta.sweep",
                    params={
                        "parameter": "test_mirror.offset[1]",
                        "collect": "camera.image",
                        "measure": "centre",
                        "values": deltas,
                    },
                )
            )
        ex = Executor(
            g,
            reg,
            ev,
            {"system": rt.System.from_json(json.dumps(d)), "rings": 8, "pixels": [16, 16]},
        )
        result: MetaResult = ex.evaluate("ps", "results")
        return result

    driven = sweep(True)
    x = np.asarray(driven.values)
    y = np.asarray(driven.measures)

    def model(x: FloatArray, a: float, b: float, period: float, phase: float) -> FloatArray:
        return np.asarray(a + b * np.cos(2 * np.pi * x / period + phase), dtype=np.float64)

    p = curve_fit(model, x, y, p0=[y.mean(), (y.max() - y.min()) / 2, lam / 2, 0.0])[0]
    assert abs(p[2]) == pytest.approx(lam / 2, rel=1e-3)
    assert abs(p[1]) / p[0] == pytest.approx(1.0, abs=1e-2)
    # the same as an offset along the normal: the test mirror's normal is +y in its parent frame
    shifted = np.asarray(sweep(False).measures)
    assert np.allclose(y, shifted, rtol=0, atol=1e-9 * y.max())


def test_w108_sweep_around_a_sweep() -> None:
    """W108: a tolerance swept around a scan (KLI-U): arm A longer by two steps of the inner scan
    of mirror B moves the inner correlogram by exactly two positions; the outer measure of each
    inner result is the mean of its measures."""
    ex = michelson()
    meta.register(ex.registry)
    ex.evaluators.update(meta.EVALUATORS)
    step = WAVELENGTH_MM / 16
    inner = [X0 + k * step for k in range(-24, 25)]
    ex.graph.add(
        Node(
            "scan",
            "meta.sweep",
            params={
                "parameter": "mB.point[0]",
                "collect": "cam.image",
                "measure": "centre",
                "values": inner,
            },
        )
    )
    ex.graph.add(
        Node(
            "tol",
            "meta.sweep",
            params={
                "parameter": "mA.point[2]",
                "collect": "scan.results",
                "values": [20.0, 20.0 + 2 * step],
            },
        )
    )
    out = ex.evaluate("tol", "results")
    assert isinstance(out, MetaResult) and out.values == [20.0, 20.0 + 2 * step]
    plain, longer = out.results
    assert isinstance(plain, MetaResult) and isinstance(longer, MetaResult)
    assert out.measures == pytest.approx(
        [np.mean(plain.measures), np.mean(longer.measures)], rel=1e-12
    )
    a, b = np.asarray(plain.measures), np.asarray(longer.measures)
    assert np.allclose(b[2:], a[:-2], rtol=0, atol=1e-9 * a.max())
    assert not np.allclose(a, b)
