"""Block `material.curing` (issue #178, stage S2): dose → conversion → shrinkage of a
light-curing polymer, pointwise over an irradiance image.

Reference values are the model's closed form, evaluated here independently of the block (scalar
`math.exp` per pixel, units converted from first principles): D = E t with 1 W/mm² = 10³ mW per
10⁻² cm², p = p_max (1 − e^(−(D − D₀)/D_c)) above D₀ and 0 below, s = s_max p/p_max. The model is
an assumption (a form model), so the cases check that the block computes it – reciprocity,
pointwise mapping, limits – and that its shrinkage drives `hpfem.thermoelastic` like the
uniform shrinkage parameter (R-S1 of `test_hpfem_thermoelastic.py`).
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

from rtt_fusion.adapters import hpfem_thermoelastic as ad
from rtt_fusion.graph import Graph, Node, builtin_registry, curing, display, optics
from rtt_fusion.graph.execute import Context, ExecutionError, Executor
from rtt_fusion.graph.imaging import Image

D_C = 150.0  # mJ/cm²
D_0 = 20.0  # mJ/cm²
P_MAX = 0.8
S_MAX = 0.012
EXTENT = (-0.5, 0.5, -0.4, 0.4)


def mw_cm2(w_mm2: float) -> float:
    """W/mm² → mW/cm²: 1 W = 10³ mW, 1 mm² = 10⁻² cm²."""
    return w_mm2 * 1e3 / 1e-2


def closed_form(
    e_w_mm2: float, t_s: float, d_c: float = D_C, d_0: float = D_0
) -> tuple[float, float]:
    """(p, s) of an irradiance and an exposure."""
    dose = mw_cm2(e_w_mm2) * t_s  # mJ/cm²
    p = P_MAX * (1.0 - math.exp(-(dose - d_0) / d_c)) if dose > d_0 else 0.0
    return p, S_MAX * p / P_MAX


def params(**kw: Any) -> dict[str, Any]:
    p: dict[str, Any] = {
        "exposure_s": 2.0,
        "characteristic_dose_mj_cm2": D_C,
        "threshold_dose_mj_cm2": D_0,
        "max_conversion": P_MAX,
        "final_shrinkage": S_MAX,
    }
    return p | kw


def run(image: Any, socket: str, **kw: Any) -> Any:
    node = Node("cure", "material.curing", params=params(**kw))
    g = Graph()
    g.add(node)
    return curing.curing(Context(g), node, socket, {"irradiance": [image]})


def uniform(e: float, shape: tuple[int, int] = (8, 10)) -> Image:
    return Image(np.full(shape, e), EXTENT)


def test_reciprocity_same_dose_same_result() -> None:
    # 100 mW/cm² for 3 s and 10 mW/cm² for 30 s and 1 W/cm² for 0.3 s: 300 mJ/cm² each
    runs = [(1e-3, 3.0), (1e-4, 30.0), (1e-2, 0.3)]
    p = [run(uniform(e), "conversion", exposure_s=t).values for e, t in runs]
    s = [run(uniform(e), "shrinkage", exposure_s=t).values for e, t in runs]
    expected_p, expected_s = closed_form(1e-3, 3.0)
    for k in range(3):
        assert np.allclose(p[k], p[0], rtol=1e-12, atol=0)
        assert np.allclose(s[k], s[0], rtol=1e-12, atol=0)
    assert p[0][0, 0] == pytest.approx(expected_p, rel=1e-12)
    assert s[0][0, 0] == pytest.approx(expected_s, rel=1e-12)
    assert 0 < expected_p < P_MAX


def test_intensity_exponent_breaks_reciprocity() -> None:
    # a = 0.5, E_ref = 100 mW/cm²: effective dose E_ref (E/E_ref)^a t
    a, e_ref = 0.5, 100.0
    weak = run(uniform(1e-4), "conversion", exposure_s=30.0, intensity_exponent=a)
    strong = run(uniform(1e-2), "conversion", exposure_s=0.3, intensity_exponent=a)
    for e, t, got in ((1e-4, 30.0, weak), (1e-2, 0.3, strong)):
        dose = e_ref * (mw_cm2(e) / e_ref) ** a * t
        assert got.values[0, 0] == pytest.approx(
            P_MAX * (1 - math.exp(-(dose - D_0) / D_C)), rel=1e-12
        )
    assert weak.values[0, 0] > strong.values[0, 0]  # the same E t: the weak light cures more
    at_ref = run(uniform(1e-3), "conversion", exposure_s=3.0, intensity_exponent=a)
    assert at_ref.values[0, 0] == pytest.approx(closed_form(1e-3, 3.0)[0], rel=1e-12)


def test_irradiance_map_pointwise() -> None:
    ny, nx = 6, 9
    jj, ii = np.mgrid[0:ny, 0:nx]
    # a spot with a dark corner: doses from 0 over the threshold to far above D_c
    e = 2e-3 * np.exp(-((ii - 6.0) ** 2 + (jj - 2.0) ** 2) / 6.0)
    e[0, 0] = 0.0
    image = Image(e, EXTENT, note="a sampling note")
    conversion = run(image, "conversion")
    shrinkage = run(image, "shrinkage")
    volumetric = run(image, "shrinkage", final_shrinkage=3 * S_MAX, shrinkage_kind="volumetric")
    for out in (conversion, shrinkage):
        assert out.extent == EXTENT and out.unit == "1" and out.note == "a sampling note"
        assert out.values.shape == (ny, nx)
    below = 0
    for j in range(ny):
        for i in range(nx):
            p, s = closed_form(float(e[j, i]), 2.0)
            below += p == 0.0
            assert conversion.values[j, i] == pytest.approx(p, rel=1e-12, abs=1e-15)
            assert shrinkage.values[j, i] == pytest.approx(s, rel=1e-12, abs=1e-15)
            assert volumetric.values[j, i] == pytest.approx(s, rel=1e-12, abs=1e-15)
    assert 0 < below < ny * nx  # the map crosses the threshold
    report = run(image, "report")
    doses = [mw_cm2(float(x)) * 2.0 for x in e.ravel()]
    assert report["dose_mj_cm2"]["max"] == pytest.approx(max(doses), rel=1e-12)
    assert report["dose_mj_cm2"]["min"] == 0.0
    assert report["dose_mj_cm2"]["mean"] == pytest.approx(sum(doses) / len(doses), rel=1e-12)
    assert report["below_threshold_share"] == pytest.approx(below / (ny * nx))
    assert report["conversion"]["max"] == pytest.approx(float(conversion.values.max()))
    assert report["shrinkage"]["mean"] == pytest.approx(float(shrinkage.values.mean()))
    assert report["final_shrinkage"] == S_MAX and report["reciprocal"] is True
    # exposure for 95 % of p_max at the peak: D₀ + D_c ln 20 = E_peak t
    t95 = (D_0 + D_C * math.log(20.0)) / mw_cm2(float(e.max()))
    assert report["exposure_95_s"] == pytest.approx(t95, rel=1e-12)
    peak = run(uniform(float(e.max())), "conversion", exposure_s=t95)
    assert peak.values[0, 0] == pytest.approx(0.95 * P_MAX, rel=1e-12)


def test_limits() -> None:
    for image, t in ((uniform(0.0), 5.0), (uniform(1e-2), 0.0)):  # no dose
        assert np.all(run(image, "conversion", exposure_s=t).values == 0.0)
        assert np.all(run(image, "shrinkage", exposure_s=t).values == 0.0)
    # at the threshold dose (20 mJ/cm² = 2e-4 W/mm² · 1 s) still nothing
    assert np.all(run(uniform(2e-4), "conversion", exposure_s=1.0).values == 0.0)
    # 10⁴ D_c: the end state
    big = uniform(D_C * 1e4 / mw_cm2(1.0))  # W/mm² that give 10⁴ D_c in 1 s
    assert np.allclose(run(big, "conversion", exposure_s=1.0).values, P_MAX, rtol=1e-12)
    assert np.allclose(run(big, "shrinkage", exposure_s=1.0).values, S_MAX, rtol=1e-12)
    # negative irradiance (numerical noise of a field) counts as none
    assert np.all(run(uniform(-1e-9), "conversion").values == 0.0)


def test_errors() -> None:
    with pytest.raises(ExecutionError, match="not an irradiance"):
        run(Image(np.ones((2, 2)), EXTENT, unit="1"), "conversion")
    with pytest.raises(ExecutionError, match="not finite"):
        run(Image(np.full((2, 2), np.nan), EXTENT), "conversion")
    with pytest.raises(ExecutionError, match="no output"):
        run(uniform(1e-3), "height")
    for bad in (
        {"characteristic_dose_mj_cm2": 0.0},
        {"max_conversion": 1.5},
        {"max_conversion": 0.0},
        {"exposure_s": -1.0},
        {"threshold_dose_mj_cm2": -1.0},
        {"shrinkage_kind": "areal"},
        {"intensity_exponent": 0.0},
        {"intensity_exponent": 0.5, "reference_irradiance_mw_cm2": 0.0},
        {"final_shrinkage": "x"},
    ):
        with pytest.raises(ExecutionError, match="exec.param|:"):
            run(uniform(1e-3), "conversion", **bad)
    node = Node("cure", "material.curing", params=params())
    g = Graph()
    g.add(node)
    with pytest.raises(ExecutionError, match="no irradiance"):
        curing.curing(Context(g), node, "conversion", {})


def _graph(e: float) -> tuple[Graph, Any, dict[str, Any]]:
    """Source → detector (a uniform irradiance e over the window) → material.curing."""
    reg = builtin_registry()
    ev = optics.register(reg)
    ev.update(curing.register(reg))
    ev.update(display.register(reg))
    g = Graph()
    g.add(
        Node(
            "src",
            "optics.collimated_source",
            params={"radius": 1.0, "rings": 10, "irradiance": e, "wavelengths_um": [0.405]},
        )
    )
    g.add(
        Node(
            "det",
            "optics.detector",
            params={
                "point": [0, 0, 5],
                "normal": [0, 0, -1],
                "half_size": [0.32, 0.32],
                "pixels": [16, 16],
            },
        )
    )
    g.add(Node("cure", "material.curing", params=params()))
    g.connect(("src", "out"), ("det", "in"))
    g.connect(("det", "image"), ("cure", "irradiance"))
    return g, reg, ev


def test_in_the_graph() -> None:
    e = 1.5e-3  # W/mm²
    g, reg, ev = _graph(e)
    g.add(Node("show", "display.image"))
    g.connect(("cure", "conversion"), ("show", "in"))
    ex = Executor(g, reg, ev)
    assert np.allclose(ex.evaluate("det", "image").values, e, rtol=1e-6)
    view = ex.evaluate("show", "view")
    assert view.unit == "1"
    assert np.allclose(view.image.values, closed_form(e, 2.0)[0], rtol=1e-6)


@pytest.mark.skipif(not ad.available(), reason="hp-FEM without the boundary heat flux (0.7)")
def test_shrinkage_drives_thermoelastic_like_the_parameter() -> None:
    from rtt_fusion.graph import hpfem_thermoelastic as te

    e = 1.5e-3
    _, s = closed_form(e, 2.0)
    film = {"name": "resin", "thickness": 0.01, "conductivity": 0.2, "expansion": 60e-6}
    film |= {"youngs_modulus": 3e9, "poisson_ratio": 0.35, "heat_capacity": 1.8e6}
    base = {"spot_power": 0.0, "spot_radius": 0.05, "points": 21, "domain_radius": 1.0}
    g, reg, ev = _graph(e)
    ev.update(te.register(reg))
    g.add(Node("te", "hpfem.thermoelastic", params={**base, "stack": [film, te.SILICON]}))
    g.connect(("cure", "shrinkage"), ("te", "shrinkage"))
    g.add(
        Node(
            "ref",
            "hpfem.thermoelastic",
            params={**base, "stack": [dict(film, shrinkage=s), te.SILICON]},
        )
    )
    ex = Executor(g, reg, ev)
    chained = ex.evaluate("te", "report")["centre_displacement_nm"]
    by_parameter = ex.evaluate("ref", "report")["centre_displacement_nm"]
    assert chained == pytest.approx(by_parameter, rel=1e-9)
    # R-S1: uniaxial strain of the film, −s d (1 + ν)/(1 − ν), to the film-edge error on Si
    assert chained == pytest.approx(-s * 0.01 * 1.35 / 0.65 * 1e6, rel=1.2e-2)
    assert chained < 0
