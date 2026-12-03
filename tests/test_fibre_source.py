"""The end of a multimode fibre as an extended source (#205, from #176): the irradiance from ray
hits at the detector.

Reference cases (independent of the code under test):

- E1 a fibre end imaged 1:1 by an ideal lens (Raytatouille's ideal lens maps every ray of an
  object point to its image point, for every ray, ADR 0031): the image is the core, a top hat of
  radius a. All light arrives, so its power is the source's, π (one field point, one wavelength:
  the power of a coherence group of a uniform pupil); inside it is π/(π a²) = 1/a². Ray sampling
  noise: the mean over the inner pixels to 1 %, the power inside a ± 2 pixels (the edge cuts
  pixels) to 1 % of the area fraction.
- E2 free space at the distance z, the core small against z·NA: with the direction cosines
  (l, m) uniform over the disk of radius NA, dP = P dl dm/(π NA²); a ray at sin θ = s lands at
  r = z s/√(1 − s²), so E(r) = P/(π NA²) · s ds/(r dr) = P cos⁴θ/(π NA² z²), tan θ = r/z, and
  nothing beyond r = z NA/√(1 − NA²) (plus the core radius). The core blurs E(r) by its radius
  a: a relative change of order (a/(z NA))², here 2.5e-3.
- E3 the fibre's image at the input `heating` of `hpfem.thermoelastic`: the absorbed power is
  A · P.
- a fibre source refuses node-wise computing, fields (H), an object at infinity and bad
  settings; without `fibre_core_radius` nothing changes.
"""

from __future__ import annotations

import copy
import math
import warnings
from typing import Any

import numpy as np
import pytest

from rtt_fusion.graph import (
    Link,
    Model,
    Node,
    backend_rtt,
    model_from_raytatouille,
    unroll,
    workflow,
)
from rtt_fusion.graph.execute import ExecutionError, Executor
from rtt_fusion.graph.extended_source import Fibre, FibreError, concentric_disk
from rtt_fusion.graph.imaging import Image

rt = pytest.importorskip("raytatouille")

A_MM, NA = 0.0525, 0.1  # core radius, numerical aperture


def system(detector_z: float, half: float, lens: bool) -> dict[str, Any]:
    """A fibre end 20 mm in front of the origin (vacuum); a stop at the origin, an ideal lens
    there (f = 10 mm, 1:1) if `lens`, the detector at `detector_z` (without a lens the stop
    5 mm in front of it)."""
    stop_z = -0.001 if lens else detector_z - 5.0
    children: list[dict[str, Any]] = [
        {
            "type": "stop",
            "name": "stop",
            "pose": {"position": [0.0, 0.0, stop_z]},
            "surfaces": [{"id": "STO", "aperture": {"type": "circular", "radius": 8.0}}],
        }
    ]
    if lens:
        children.append(
            {
                "type": "thin_element",
                "name": "lens",
                "surfaces": [
                    {
                        "id": "L",
                        "aperture": {"type": "circular", "radius": 8.0},
                        "interaction": {
                            "type": "ideal_lens",
                            "focal_length": 10.0,
                            "object_distance": 20.0,
                        },
                    }
                ],
            }
        )
    children.append(
        {
            "type": "detector",
            "name": "img",
            "pose": {"position": [0.0, 0.0, detector_z]},
            "surfaces": [
                {
                    "id": "IMG",
                    "aperture": {"type": "rectangular", "half_width_x": half, "half_width_y": half},
                }
            ],
        }
    )
    return {
        "schema_version": "0.9.0",
        "name": "fibre",
        "units": {"length": "mm", "wavelength": "um"},
        "environment": {"medium": "VACUUM"},
        "object": {"at_infinity": False, "distance": 20.0},
        "wavelengths": [{"um": 0.808, "reference": True}],
        "aperture": {"type": "object_na", "value": NA, "reading": "real"},
        "fields": {"type": "object_height", "points": [{}]},
        "root": {"type": "assembly", "name": "fibre", "children": children},
        "paths": [{"name": "main", "events": "auto"}],
    }


def fibre_model(d: dict[str, Any], core: float = A_MM, rays: int = 2**17) -> Model:
    m = model_from_raytatouille(d)
    m.nodes["source"].params.update({"fibre_core_radius": core, "fibre_na": NA, "fibre_rays": rays})
    return m


def run(m: Model, pixels: int, shared: dict[str, Any] | None = None) -> Image:
    reg, ev = workflow.registry()
    ex = Executor(
        unroll(m, reg),
        reg,
        {**backend_rtt.EVALUATORS, **ev},
        {"pixels": [pixels, pixels], "rtt_execution": "paths", **(shared or {})},
        available=workflow.available(),
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        im: Image = ex.evaluate("img", "image")
    return im


def radii(im: Image) -> Any:
    ny, nx = im.values.shape
    u0, u1, v0, v1 = im.extent
    u = u0 + (np.arange(nx) + 0.5) * (u1 - u0) / nx
    v = v0 + (np.arange(ny) + 0.5) * (v1 - v0) / ny
    uu, vv = np.meshgrid(u, v)
    return np.hypot(uu, vv)


# ------------------------------------------------------------------------------------- E1


def test_e1_the_core_imaged_one_to_one_is_a_top_hat() -> None:
    im = run(fibre_model(system(20.0, 0.1, lens=True)), 64)
    pixel = 0.2 / 64
    assert im.power == pytest.approx(math.pi, rel=1e-12)
    assert im.ray_power == pytest.approx(math.pi, rel=1e-12)
    r = radii(im)
    inner = r < A_MM - 2 * pixel
    assert inner.sum() > 500
    assert im.values[inner].mean() == pytest.approx(1 / A_MM**2, rel=1e-2)
    assert np.all(im.values[r > A_MM + 2 * pixel] == 0.0)
    area = im.pixel_area
    inside = float(im.values[inner].sum() * area) / math.pi
    assert inside == pytest.approx(inner.sum() * area / (math.pi * A_MM**2), rel=1e-2)
    assert im.note == ""  # enough rays per lit pixel


# ------------------------------------------------------------------------------------- E2


def test_e2_free_space_falls_as_cos4() -> None:
    z = 10.0
    edge = z * NA / math.sqrt(1 - NA**2)
    im = run(fibre_model(system(z - 20.0, 1.2, lens=False), core=0.005), 96)
    assert im.power == pytest.approx(math.pi, rel=1e-12)
    r = radii(im)
    theta = np.arctan(r / z)
    expected = math.pi * np.cos(theta) ** 4 / (math.pi * NA**2 * z**2)
    inner = r < 0.8 * edge
    ratio = im.values[inner] / expected[inner]
    assert abs(ratio.mean() - 1) < 5e-3
    # the fall-off: the mean of rings at 0.2 and 0.7 of the edge
    for lo, hi in ((0.15, 0.25), (0.65, 0.75)):
        ring = (r > lo * edge) & (r < hi * edge)
        assert (im.values[ring] / expected[ring]).mean() == pytest.approx(1.0, abs=1e-2)
    assert np.all(im.values[r > edge + 0.005 + 2 * 2.4 / 96] == 0.0)


# ------------------------------------------------------------------------------------- E3


def test_e3_the_fibre_heats_the_sample() -> None:
    from rtt_fusion.adapters import hpfem_thermoelastic as ad

    if not ad.available():
        pytest.skip("hp-FEM without boundary heat flux / axisymmetric heat (0.7)")
    m = fibre_model(system(20.0, 0.1, lens=True), rays=2**15)
    m.add(Node("te", "hpfem.thermoelastic", params={"absorptance": 0.65, "points": 31}))
    m.links.append(Link(("img", "image"), ("te", "heating")))
    reg, ev = workflow.registry()
    ex = Executor(
        unroll(m, reg),
        reg,
        {**backend_rtt.EVALUATORS, **ev},
        {"pixels": [48, 48], "rtt_execution": "paths"},
        available=workflow.available(),
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        image: Image = ex.evaluate("img", "image")
        report = ex.evaluate("te", "report")
    assert report["absorbed_power_w"] == pytest.approx(0.65 * image.power, rel=2e-2)


# --------------------------------------------------------------------------- checks, settings


def test_without_a_core_radius_nothing_changes() -> None:
    d = system(20.0, 0.1, lens=True)
    m = model_from_raytatouille(d)
    plain = run(m, 32, {"rings": 6})
    m.nodes["source"].params["fibre_na"] = 0.3  # inert without a core radius
    assert np.array_equal(run(m, 32, {"rings": 6}).values, plain.values)


def test_a_fibre_source_refuses_what_it_cannot_do() -> None:
    d = system(20.0, 0.1, lens=True)
    with pytest.raises(ExecutionError, match="whole paths only"):
        run(fibre_model(system(-10.0, 1.2, lens=False), rays=1000), 32, {"rtt_execution": "nodes"})
    infinite = copy.deepcopy(d)
    infinite["object"] = {"at_infinity": True}
    infinite["aperture"] = {"type": "epd", "value": 1.0}
    infinite["fields"] = {"points": [{}]}
    with pytest.raises(ExecutionError, match="finite object"):
        run(fibre_model(infinite, rays=1000), 32)
    m = fibre_model(d, rays=1000)
    m.nodes["source"].params["fibre_na"] = 0.0
    with pytest.raises(ExecutionError, match="fibre_na"):
        run(m, 32)


def test_few_rays_leave_a_note() -> None:
    im = run(fibre_model(system(20.0, 0.1, lens=True), rays=2000), 64)
    assert "rays per lit pixel" in im.note
    assert im.power == pytest.approx(math.pi, rel=1e-12)


def test_the_settings_and_the_disk_map() -> None:
    assert Fibre.of({}) is None
    assert Fibre.of({"fibre_core_radius": 0.05, "fibre_na": 0.22}) == Fibre(0.05, 0.22)
    for bad in ({"fibre_na": 1.2}, {"fibre_na": 0.2, "fibre_rays": 10}):
        with pytest.raises(FibreError):
            Fibre.of({"fibre_core_radius": 0.05, **bad})
    u, v = np.meshgrid(np.linspace(0, 1, 201), np.linspace(0, 1, 201))
    x, y = concentric_disk(u.ravel(), v.ravel())
    assert np.max(np.hypot(x, y)) <= 1 + 1e-12
    # area preserving: a quarter of the square (u, v < 0.5) maps to a quarter of the disk
    rng = np.random.default_rng(1)
    pu, pv = rng.random(200_000), rng.random(200_000)
    px, py = concentric_disk(pu, pv)
    assert np.mean(np.hypot(px, py) < 0.5) == pytest.approx(0.25, abs=5e-3)
