"""A second light source in one workflow (#176, design a): a further Raytatouille system imported
with `add_raytatouille` – the heating laser of a dilatometer beside the camera's illumination.

Expected values are independent of the merged model:

- each detector of a model with two systems gives the image of its system computed alone (a
  model from that system only), bit for bit up to rounding; the order of the imports does not
  matter;
- surface ids, element names and tree locations repeat between the two test systems; an offset,
  a pose offset or a drive of a block of one system moves only that system (the image of the
  other stays the image of its system alone, the moved one equals its system alone with the same
  move);
- light of two sources adds incoherently: the two systems' bundles on one plane give the sum of
  the intensities (twice one beam), not the coherent sum (four times) they would give under one
  coherence key;
- a source gives each coherence group the power π, 1 per unit area of the normalised pupil
  (`imaging.coherent_image`: I₀ dA_source/dA_detector with I₀ = 1); a collimated beam over a
  stop of radius a has the irradiance 1/a²;
- the heating chain: a Gaussian beam (amplitude exp(−ρ²/w²) over the normalised pupil radius ρ of
  a pupil of radius a) has the 1/e² radius R = w·a, the power π w²/2 · (1 − e^{−2/w²}) and the
  peak irradiance 1/a²; its image as the input `heating` of `hpfem.thermoelastic` gives the
  absorbed power A·P and the height of the block's own Gaussian spot of that power and radius
  (`spot_power`/`spot_radius`, its test "Gaussian spot as an image = as parameters");
- each source may carry its own Gaussian waist (`gaussian_waist` of its `rtt.source`): it shapes
  that system's beam exactly as the run's shared waist would, and leaves the other system as it
  is (a uniform camera beside a Gaussian heating laser);
- a grating replacing the sample of the second system (a "mirror table", J = −I) gives the image
  of that system with its mirror alone (W22 in the second system).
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
    Link,
    Model,
    Node,
    add_raytatouille,
    backend_rtt,
    model_from_raytatouille,
    replace_block,
    unroll,
    validate_model,
    workflow,
)
from rtt_fusion.graph.execute import Executor
from rtt_fusion.graph.imaging import Image, coherent_image
from rtt_fusion.graph.importer import system_from_graph, system_from_model
from rtt_fusion.graph.light import Plane, RayBundle

rt = pytest.importorskip("raytatouille")

DATA = Path(__file__).parent / "data"
MODES = ("paths", "nodes")


def beam(name: str, um: float, radius: float, z_det: float, half: float) -> dict[str, Any]:
    """A collimated beam: stop (radius) -> detector at z_det; surface ids STO, IMG and element
    names "stop", "img" in every system (they repeat between the systems of a model)."""
    return {
        "schema_version": "0.9.0",
        "name": name,
        "units": {"length": "mm", "wavelength": "um"},
        "wavelengths": [{"um": um, "reference": True}],
        "aperture": {"type": "epd", "value": 2.0 * radius},
        "fields": {"type": "angle_deg", "points": [{}, {"y": 0.5}]},
        "root": {
            "type": "assembly",
            "name": name,
            "children": [
                {
                    "type": "stop",
                    "name": "stop",
                    "surfaces": [{"id": "STO", "aperture": {"type": "circular", "radius": radius}}],
                },
                {
                    "type": "detector",
                    "name": "img",
                    "pose": {"position": [0, 0, z_det]},
                    "surfaces": [
                        {
                            "id": "IMG",
                            "aperture": {
                                "type": "rectangular",
                                "half_width_x": half,
                                "half_width_y": half,
                            },
                        }
                    ],
                },
            ],
        },
        "paths": [{"name": "main", "events": "auto"}],
    }


CAMERA = beam("camera", 0.55, 1.0, 10.0, 1.5)
HEATING = beam("heating", 0.808, 0.5, 20.0, 1.0)


def run(
    m: Model, wanted: list[str], mode: str, shared: dict[str, Any] | None = None
) -> dict[str, Any]:
    reg, ev = workflow.registry()
    ex = Executor(
        unroll(m, reg),
        reg,
        {**backend_rtt.EVALUATORS, **ev},
        {"rings": 10, "pixels": [48, 48], "rtt_execution": mode, **(shared or {})},
        available=workflow.available(),
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return {w: ex.evaluate(w, "image") for w in wanted}


def two(first: dict[str, Any], second: dict[str, Any], prefix: str = "heat_") -> Model:
    return add_raytatouille(model_from_raytatouille(first), second, prefix)


def same(a: Image, b: Image) -> None:
    assert a.extent == pytest.approx(b.extent, abs=1e-12)
    assert np.abs(a.values - b.values).max() <= 1e-12 * max(float(b.values.max()), 1e-300)


# ------------------------------------------------------------------------------------- import


def test_the_import_prefixes_and_marks_the_second_system() -> None:
    reg, _ = workflow.registry()
    m = two(CAMERA, HEATING)
    assert sorted(m.nodes) == ["heat_img", "heat_source", "heat_stop", "img", "source", "stop"]
    assert [b.name for b in m.branches] == ["main", "heat_main"]
    assert all(m.nodes[n].params["rtt_source"] == "heat_source" for n in m.nodes if "heat_" in n)
    assert not any("rtt_source" in m.nodes[n].params for n in ("source", "stop", "img"))
    assert [d for d in validate_model(m, reg) if d.severity == "error"] == []
    assert not [d for d in validate_model(m, reg) if d.code == "graph.param_unknown"]
    # each system as it was imported
    assert system_from_model(m) == system_from_model(model_from_raytatouille(CAMERA))
    alone = system_from_model(model_from_raytatouille(HEATING))
    heat = system_from_model(m, "heat_source")
    assert heat["root"] == alone["root"]
    assert [p["name"] for p in heat["paths"]] == ["heat_main"]
    g = unroll(m, reg)
    assert system_from_graph(g, "heat_source")["root"] == alone["root"]  # type: ignore[index]
    with pytest.raises(ValueError, match="exist"):
        add_raytatouille(m, HEATING, "heat_")


# --------------------------------------------------------------------------- images and order


@pytest.mark.parametrize("mode", MODES)
def test_each_detector_images_its_own_system(mode: str) -> None:
    camera = run(model_from_raytatouille(CAMERA), ["img"], mode)["img"]
    heating = run(model_from_raytatouille(HEATING), ["img"], mode)["img"]
    both = run(two(CAMERA, HEATING), ["img", "heat_img"], mode)
    same(both["img"], camera)
    same(both["heat_img"], heating)
    # the power π per field point (two), whatever the stop's radius
    assert heating.power == pytest.approx(2 * math.pi, rel=2e-2)
    assert camera.power == pytest.approx(2 * math.pi * 1.0, rel=2e-2)
    swapped = run(two(HEATING, CAMERA, "cam_"), ["img", "cam_img"], mode)
    same(swapped["img"], heating)
    same(swapped["cam_img"], camera)


# ------------------------------------------------------------------------- moves do not leak


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize(
    "move",
    [
        {"offset": [0.3, 0.0, 0.0]},  # surface offsets (by surface id: IMG in both)
        {"pose_offset": [0.0, 0.2, 0.0, 0.0, 0.0, 0.0]},  # rigid (by location: in both)
        {"drive": 0.4},  # along the surface normal (cache of the normals by surface id)
    ],
)
def test_a_move_in_one_system_stays_there(mode: str, move: dict[str, Any]) -> None:
    camera = run(model_from_raytatouille(CAMERA), ["img"], mode)["img"]
    moved_alone = model_from_raytatouille(HEATING)
    moved_alone.nodes["img"].params.update(move)
    heating_moved = run(moved_alone, ["img"], mode)["img"]
    m = two(CAMERA, HEATING)
    m.nodes["heat_img"].params.update(move)
    both = run(m, ["img", "heat_img"], mode)
    same(both["img"], camera)
    same(both["heat_img"], heating_moved)
    if "drive" not in move:  # a lateral move shifts the heating image (field 0 on the axis)
        assert (
            np.abs(
                heating_moved.values
                - run(model_from_raytatouille(HEATING), ["img"], mode)["img"].values
            ).max()
            > 0.1
        )


# ---------------------------------------------------------------------------------- coherence


def test_light_of_two_sources_adds_incoherently() -> None:
    """A detector belongs to one system; light of two sources on one plane (the two systems'
    bundles after their stops, the same beam at the same wavelength) adds as intensities."""
    one = beam("a", 0.55, 1.0, 10.0, 1.5)
    one["fields"] = {"points": [{}]}
    m = two(one, one)
    reg, ev = workflow.registry()
    ex = Executor(
        unroll(m, reg),
        reg,
        {**backend_rtt.EVALUATORS, **ev},
        {"rings": 10, "pixels": [48, 48], "rtt_execution": "nodes"},
        available=workflow.available(),
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        first: list[RayBundle] = ex.evaluate("stop", "to_img")
        second: list[RayBundle] = ex.evaluate("heat_stop", "to_heat_img")
    assert {b.key.source for b in first} == {"source"}  # the keys of one source as before
    assert {b.key.source for b in second} == {"heat_source"}
    plane = Plane(np.zeros(3), np.array([0.0, 0, 1]), np.array([1.0, 0, 0]), np.array([0.0, 1, 0]))
    alone = coherent_image(first, plane, 0.8, 0.8, 16, 16)
    together = coherent_image(first + second, plane, 0.8, 0.8, 16, 16)
    assert together.values == pytest.approx(2 * alone.values, rel=1e-9, abs=1e-12)
    # under one key the same bundles would interfere: four times one beam
    rekeyed = [b.evolve(key=a.key) for a, b in zip(first, second, strict=True)]
    coherent = coherent_image(first + rekeyed, plane, 0.8, 0.8, 16, 16)
    assert coherent.values == pytest.approx(4 * alone.values, rel=1e-9, abs=1e-12)


# ------------------------------------------------------------------------------ heating chain

A_MM, WAIST = 0.1, 0.5  # pupil radius and Gaussian waist relative to it: R = 0.05 mm
R_MM = WAIST * A_MM
P_W = math.pi * WAIST**2 / 2 * (1 - math.exp(-2 / WAIST**2))


def heating_model() -> Model:
    heat = beam("heating laser", 0.808, A_MM, 5.0, 0.15)
    heat["fields"] = {"points": [{}]}
    return two(CAMERA, heat)


def test_heating_image_is_the_gaussian_beam() -> None:
    m = heating_model()
    im = run(
        m, ["heat_img"], "paths", {"gaussian_waist": WAIST, "pixels": [121, 121], "rings": 30}
    )["heat_img"]
    assert im.power == pytest.approx(P_W, rel=5e-3)
    assert float(im.values.max()) == pytest.approx(1 / A_MM**2, rel=2e-2)
    ny, nx = im.values.shape
    u = im.extent[0] + (np.arange(nx) + 0.5) * (im.extent[1] - im.extent[0]) / nx
    v = im.extent[2] + (np.arange(ny) + 0.5) * (im.extent[3] - im.extent[2]) / ny
    uu, vv = np.meshgrid(u, v)
    r2 = float((im.values * (uu**2 + vv**2)).sum() / im.values.sum())
    assert math.sqrt(2 * r2) == pytest.approx(R_MM, rel=2e-2)  # <r²> = R²/2 for a Gaussian


@pytest.mark.parametrize("mode", MODES)
def test_each_source_has_its_own_gaussian_beam(mode: str) -> None:
    """The heating laser's own `gaussian_waist` shapes its beam only: its image equals the one
    with the run's shared waist, the camera stays uniform (the shared waist would shape both)."""
    own = heating_model()
    own.nodes["heat_source"].params["gaussian_waist"] = WAIST
    with_own = run(own, ["img", "heat_img"], mode)
    with_shared = run(heating_model(), ["img", "heat_img"], mode, {"gaussian_waist": WAIST})
    plain = run(heating_model(), ["img"], mode)["img"]
    same(with_own["heat_img"], with_shared["heat_img"])
    same(with_own["img"], plain)
    assert np.abs(with_shared["img"].values - plain.values).max() > 0.1 * plain.values.max()
    # the source's own waist beats the shared one
    both = run(own, ["heat_img"], mode, {"gaussian_waist": 2.0})["heat_img"]
    same(both, with_shared["heat_img"])


def test_heating_image_drives_the_thermoelastic_block() -> None:
    from rtt_fusion.adapters import hpfem_thermoelastic as ad

    if not ad.available():
        pytest.skip("hp-FEM without boundary heat flux / axisymmetric heat (0.7)")
    m = heating_model()
    m.add(Node("te", "hpfem.thermoelastic", params={"absorptance": 0.65}))
    m.add(Node("spot", "hpfem.thermoelastic", params={"spot_power": P_W, "spot_radius": R_MM}))
    m.links.append(Link(("heat_img", "image"), ("te", "heating")))
    reg, ev = workflow.registry()
    ex = Executor(
        unroll(m, reg),
        reg,
        {**backend_rtt.EVALUATORS, **ev},
        {"rings": 30, "pixels": [121, 121], "rtt_execution": "paths", "gaussian_waist": WAIST},
        available=workflow.available(),
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        image: Image = ex.evaluate("heat_img", "image")
        chain = ex.evaluate("te", "report")
        spot = ex.evaluate("spot", "report")
    assert chain["absorbed_power_w"] == pytest.approx(0.65 * image.power, rel=2e-2)
    assert chain["absorbed_power_w"] == pytest.approx(spot["absorbed_power_w"], rel=2e-2)
    assert chain["centre_displacement_nm"] == pytest.approx(
        spot["centre_displacement_nm"], rel=2e-2
    )
    assert chain["peak_temperature_k"] == pytest.approx(spot["peak_temperature_k"], rel=2e-2)


# ------------------------------------------------------------------- a grating in the second


def test_a_grating_replacing_a_block_of_the_second_system(tmp_path: Path) -> None:
    from test_grating_rtt import PERIOD_UM, write_table

    linnik = json.loads((DATA / "linnik_mini.rtt.json").read_text(encoding="utf-8"))
    table = write_table(tmp_path / "mirror.json", {0: -1.0}, PERIOD_UM)
    shared = {"pixels": [64, 8]}
    alone = run(model_from_raytatouille(copy.deepcopy(linnik)), ["camera"], "paths", shared)
    camera = run(model_from_raytatouille(CAMERA), ["img"], "paths", shared)["img"]
    reg, _ = workflow.registry()
    for mode in MODES:
        m = two(CAMERA, linnik)
        replace_block(
            m, reg, "heat_sample", Node("heat_sample", "fg.grating", params={"table": table})
        )
        assert m.nodes["heat_sample"].params["rtt_source"] == "heat_source"
        assert not [d for d in validate_model(m, reg) if d.code == "graph.param_unknown"]
        both = run(m, ["img", "heat_camera"], mode, shared)
        same(both["img"], camera)
        diff = np.abs(both["heat_camera"].values - alone["camera"].values).max()
        assert diff < 1e-9 * alone["camera"].values.max()


def test_an_unmarked_block_belongs_to_the_system_of_its_branches() -> None:
    """A library part added to the second system carries no `rtt_source`: its branches decide;
    on branches of both systems or on none it counts to the first."""
    from rtt_fusion.graph.importer import node_sources

    m = two(CAMERA, HEATING)
    m.add(Node("part", "rtt.part.stop"))
    m.add(Node("loose", "rtt.part.stop"))
    branches = [
        (b.name, [(s.node, s.port_in, s.port_out, s.channel) for s in b.steps]) for b in m.branches
    ]
    branches[1][1].insert(2, ("part", "front", "back", ""))
    sources = node_sources(list(m.nodes.values()), branches)
    assert sources["part"] == "heat_source"
    assert sources["loose"] is None and sources["stop"] is None
    assert sources["heat_stop"] == "heat_source"
    branches[0][1].insert(2, ("part", "front", "back", ""))
    assert node_sources(list(m.nodes.values()), branches)["part"] is None
