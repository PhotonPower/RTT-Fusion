"""Block `hpfem.thermoelastic` and its adapter (concept #165, stage TM1): a laser-heated sample,
steady and axisymmetric, with hp-FEM's boundary heat flux and axisymmetric heat conduction
(hp-FEM #166, #167).

Reference cases (independent of the adapter):

- R-T1 a uniform flux q_s on a disc of radius a on a homogeneous half space: centre temperature
  rise q_s a / κ (Carslaw & Jaeger, the disc source on a semi-infinite solid); the domain is cut
  at 200 a with the heat sink there, an error of order a/(2R).
- R-T2 the surface of a half space heated at a point: u_z(r) = −α (1 + ν) P / (2π κ) · ln r +
  const outside the spot – checked is the slope over ln r (P the absorbed power).
- a film of the substrate's own material changes nothing; the absorbed power is A · P.

Needs hp-FEM with the boundary heat flux and the axisymmetric heat conduction (skips otherwise).
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

from rtt_fusion.adapters import hpfem_thermoelastic as ad

if not ad.available():
    pytest.skip(
        "hp-FEM without boundary heat flux / axisymmetric heat (0.7)", allow_module_level=True
    )

from rtt_fusion.graph import Graph, Node
from rtt_fusion.graph.display import View
from rtt_fusion.graph.execute import Context, ExecutionError
from rtt_fusion.graph.heightmap import HeightMap
from rtt_fusion.graph.hpfem_thermoelastic import SILICON, TYPE, thermoelastic
from rtt_fusion.graph.imaging import Image

SI = ad.Layer.of(SILICON)


def test_r_t1_disc_on_a_half_space() -> None:
    a, q = 0.05, 1.0  # mm, W/mm²
    r = np.linspace(0.0, a, 101)
    sol = ad.solve([SI], r, np.full_like(r, q), 1.0, domain_radius_mm=200 * a, spot_mm=a)
    expected = q * 1e6 * a * 1e-3 / SI.conductivity  # K
    assert sol.temperature_k[0] == pytest.approx(expected, rel=5e-3)
    assert sol.absorbed_w == pytest.approx(q * math.pi * a * a, rel=1e-9)


def test_r_t2_surface_of_a_half_space_heated_at_a_point() -> None:
    radius = 0.01  # a small Gaussian spot: a point source seen from 5–20 spot radii
    r = np.linspace(0.0, 3 * radius, 301)
    sol = ad.solve([SI], r, ad.gaussian(0.01, radius, r), 0.65, domain_radius_mm=2000 * radius)
    r1, r2 = 5 * 0.05, 20 * 0.05
    u1, u2 = np.interp([r1, r2], sol.r_mm, sol.uz_mm)
    slope = (u2 - u1) * 1e-3 / math.log(r2 / r1)  # m per unit of ln r
    expected = (
        -SI.expansion * (1 + SI.poisson_ratio) * sol.absorbed_w / (2 * math.pi * SI.conductivity)
    )
    assert slope == pytest.approx(expected, rel=1e-2)
    assert sol.uz_mm[0] > 0  # the heated surface bulges towards the light
    assert sol.absorbed_w == pytest.approx(0.65 * 0.01, rel=1e-3)


def test_a_film_of_the_substrate_material_changes_nothing() -> None:
    r = np.linspace(0.0, 0.15, 151)
    e = ad.gaussian(0.01, 0.05, r)
    alone = ad.solve([SI], r, e, 0.65, 5.0, spot_mm=0.075)
    film = ad.Layer(
        "film", 0.002, SI.conductivity, SI.expansion, SI.youngs_modulus, SI.poisson_ratio
    )
    stacked = ad.solve([film, SI], r, e, 0.65, 5.0, spot_mm=0.075)
    assert stacked.temperature_k[0] == pytest.approx(alone.temperature_k[0], rel=2e-3)
    assert stacked.uz_mm[0] == pytest.approx(alone.uz_mm[0], rel=2e-3)


def _evaluate(
    node: Node,
    socket: str,
    inputs: dict[str, Any] | None = None,
    shared: dict[str, Any] | None = None,
) -> Any:
    g = Graph()
    g.add(node)
    return thermoelastic(
        Context(g, shared={} if shared is None else shared), node, socket, inputs or {}
    )


def test_block_with_a_gaussian_spot_and_with_its_image() -> None:
    node = Node("te", TYPE.type_id, params={"spot_power": 0.01, "spot_radius": 0.05, "points": 41})
    shared: dict[str, Any] = {}
    height = _evaluate(node, "height", shared=shared)
    assert isinstance(height, HeightMap) and height.heights.shape == (41, 41)
    centre = height.heights[20, 20]
    assert centre > 0 and height.heights[0, 0] < centre
    temperature = _evaluate(node, "temperature", shared=shared)
    assert isinstance(temperature, View) and temperature.unit == "K"
    report = _evaluate(node, "report", shared=shared)
    assert report["absorbed_power_w"] == pytest.approx(0.65 * 0.01, rel=1e-3)
    assert len(shared["hpfem_thermoelastic"]) == 1  # one solution for all outputs
    profile = _evaluate(node, "profile", shared=shared)
    assert [c.name for c in profile.curves] == ["u_z (nm)", "ΔT (K)"]
    # the same spot as the image of a detector: the same surface (the profile from the rings)
    n, size = 121, 0.3
    c = (np.arange(n) + 0.5) * size / n - size / 2
    uu, vv = np.meshgrid(c, c)
    image = Image(
        ad.gaussian(0.01, 0.05, np.hypot(uu, vv)), (-size / 2, size / 2, -size / 2, size / 2)
    )
    from_image = _evaluate(Node("te2", TYPE.type_id, params={}), "report", {"heating": [image]})
    assert from_image["absorbed_power_w"] == pytest.approx(report["absorbed_power_w"], rel=2e-2)
    assert from_image["centre_displacement_nm"] == pytest.approx(
        report["centre_displacement_nm"], rel=2e-2
    )


def test_block_errors() -> None:
    with pytest.raises(ExecutionError, match="TM2"):
        _evaluate(Node("te", TYPE.type_id, params={"frequency": 10.0}), "height")
    with pytest.raises(ExecutionError, match="substrate"):
        _evaluate(
            Node("te", TYPE.type_id, params={"stack": [dict(SILICON, thickness=1.0)]}), "height"
        )
