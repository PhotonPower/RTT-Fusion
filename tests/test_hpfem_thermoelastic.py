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
- R-T3 the thermal wave of a modulated heating under a spot much wider than the diffusion length
  μ = √(2κ/(ρc ω)): at its centre θ = q/(κσ), σ = (1 − i)/μ – amplitude q μ/(κ√2), phase lag 45°.
- R-T4 a film on the substrate, modulated: amplitude and phase at the centre against the 1D
  solution of the layered half space (a 3 × 3 system; the reflection of the effusivities).
- R-S1 (#178) a film with a uniform free shrinkage s on a stiffer substrate, much wider than
  thick: at the centre the film is in uniaxial strain (in-plane strain 0, σ_zz = 0), from Hooke's
  law ε_zz = −s (1 + ν)/(1 − ν), so the surface sinks by s t (1 + ν)/(1 − ν). The free edge of the
  film pulls on the substrate with the line force σ t, σ = E_f s/(1 − ν_f); a ring of tangential
  line force on a half space (Cerruti) moves the centre by (1 + ν_s)(1 − 2ν_s) σ t/E_s at most,
  independent of the radius: a relative error ≤ 0.5 E_f/E_s.
- R-L1 (#175) a transparent film on silicon under a modulated spot much wider than the diffusion
  length: at the centre the temperature is the 1D wave of the layered half space,
  θ = A e^(−σz) + B e^(σz) in the film, and the film is in uniaxial strain, ε_zz = α θ (1 + ν)/
  (1 − ν) (Hooke's law); so the thickness change is α (1 + ν)/(1 − ν) ∫θ dz and Δ(OPL) =
  [dn/dT + n α (1 + ν)/(1 − ν)] ∫θ dz, ∫θ dz = [A (1 − e^(−σd)) + B (e^(σd) − 1)]/σ. Error terms:
  the thermal FE error (R-T4: 2e-3, 0.2°) and the lateral strain ε_rr of the substrate under the
  film, which changes ε_zz by −2ν/(1 − ν) ε_rr; bounding ε_rr by the free expansion of the
  substrate's top, (1 + ν_s) α_s |θ(d)|, gives a relative error ≤ 2ν (1 + ν_s) α_s |θ(d)| /
  ((1 + ν) α |θ̄|), θ̄ the film's mean.
- R-L2 a shrinking transparent film (R-S1) without heating: Δ(OPL) = n Δt.
- BP1 (#179 B1) a thin adhesive layer (t, ν) with free shrinkage s bonded between a stiff part
  (radius a) and a stiff substrate: away from its edge in uniaxial strain (R-S1), the stroke
  −s t (1 + ν)/(1 − ν); the free edge relaxes a band about t wide, so the error falls as t/a.
- BP2 one α everywhere, a uniform ΔT, the bottom sliding: free expansion without stress,
  u = α ΔT (r, z − z_bottom) – linear, so the FE space holds it exactly.
- BP3 part and adhesive as wide as the domain are the layered stack (the same problem).
- R-V1 (#187) a filled gap (thickness g, much wider than the layer is thick) inside a layer under a
  uniform spot: at the centre the heat flows through it as through a plane resistance, the extra
  temperature rise against the layer without the gap is q g (1/κ_fill − 1/κ_layer) (1D).
- R-V2 a filling with κ → 0 is the empty void (the same mesh without the void's cells).
- R-V3 a filling with the layer's own κ and ρc does not change the temperature (steady and
  modulated) – only the soft mechanics stays.
- R-V4 the surface does not depend on the softness of the filling (`SOFT_FILLING` 1e-6 → 1e-8).
- BP4 the input `shrinkage` of the bonded part is the adhesive's profile: a uniform map equals
  the adhesive's parameter; linear elasticity: the strokes of a disc and of its complement add up
  to the stroke of the whole map (superposition).

Needs hp-FEM with the boundary heat flux and the axisymmetric heat conduction (skips otherwise).
"""

from __future__ import annotations

import dataclasses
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
from rtt_fusion.graph.hpfem_thermoelastic import (
    EPOXY_LAYER,
    GLASS_PART,
    SILICON,
    TYPE,
    thermoelastic,
)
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


def test_temperature_map_is_the_temperature_on_the_grid_of_height() -> None:
    """#177: `temperature_map` (data type `temperature_map`, for the thermoreflectance of
    `rtt.mirror`) holds the values of the displayed `temperature` on the grid of `height`; in
    `hpfem.bonded_part` as well. One solution for all outputs."""
    from rtt_fusion.graph.hpfem_thermoelastic import BONDED_TYPE
    from rtt_fusion.graph.thermoreflectance import TemperatureMap

    for t in (TYPE, BONDED_TYPE):
        assert any(
            s.name == "temperature_map" and s.accepts == frozenset({"temperature_map"})
            for s in t.sockets
        )
    node = Node("te", TYPE.type_id, params={"spot_power": 0.01, "spot_radius": 0.05, "points": 41})
    shared: dict[str, Any] = {}
    tmap = _evaluate(node, "temperature_map", shared=shared)
    view = _evaluate(node, "temperature", shared=shared)
    height = _evaluate(node, "height", shared=shared)
    assert isinstance(tmap, TemperatureMap) and view.image is not None
    assert np.array_equal(tmap.values, view.image.values)
    assert tmap.extent == height.extent and tmap.values.shape == height.heights.shape
    assert tmap.values[20, 20] == tmap.values.max() > 0
    assert len(shared["hpfem_thermoelastic"]) == 1
    bonded = _bonded_block()
    shared = {}
    btmap = _evaluate_bonded(bonded, "temperature_map", shared)
    bview = _evaluate_bonded(bonded, "temperature", shared)
    assert isinstance(btmap, TemperatureMap)
    assert np.array_equal(btmap.values, bview.image.values)
    assert len(shared["hpfem_bonded_part"]) == 1


def _layered_1d(film: ad.Layer, sub: ad.Layer, frequency: float, q_w_m2: float) -> complex:
    """θ at the surface of a film on a half space heated by q at the surface, 1D (SI)."""
    a, b, _, _ = _film_wave(film, sub, frequency, q_w_m2)
    return a + b


def _film_wave(
    film: ad.Layer, sub: ad.Layer, frequency: float, q_w_m2: float
) -> tuple[complex, complex, complex, complex]:
    """(A, B, C, σ) of the 1D wave: θ = A e^(−σz) + B e^(σz) in the film (z the depth, SI),
    C e^(−σ_s (z − d)) in the substrate."""
    omega = 2 * math.pi * frequency
    k1, k2 = film.conductivity, sub.conductivity
    s1 = (1 - 1j) / math.sqrt(2 * k1 / (film.heat_capacity * omega))
    s2 = (1 - 1j) / math.sqrt(2 * k2 / (sub.heat_capacity * omega))
    d = film.thickness_mm * 1e-3
    a = np.array(
        [
            [k1 * s1, -k1 * s1, 0.0],
            [np.exp(-s1 * d), np.exp(s1 * d), -1.0],
            [-k1 * s1 * np.exp(-s1 * d), k1 * s1 * np.exp(s1 * d), k2 * s2],
        ],
        dtype=complex,
    )
    abc = np.linalg.solve(a, np.array([q_w_m2, 0.0, 0.0], dtype=complex))
    return complex(abc[0]), complex(abc[1]), complex(abc[2]), complex(s1)


modulated = pytest.mark.skipif(
    not ad.modulated_available(), reason="hp-FEM without time-harmonic heat conduction (0.8)"
)


@modulated
def test_r_t3_thermal_wave_under_a_wide_spot() -> None:
    f, q = 1000.0, 1.0  # Hz, W/mm²
    mu = SI.diffusion_length_mm(f)  # 0.17 mm
    a = 8 * mu
    r = np.linspace(0.0, a, 161)
    sol = ad.solve([SI], r, np.full_like(r, q), 1.0, a + 6 * mu, spot_mm=a, frequency_hz=f)
    expected = q * 1e6 * mu * 1e-3 / (SI.conductivity * math.sqrt(2))
    assert sol.temperature_phase_deg is not None and sol.uz_phase_deg is not None
    assert sol.temperature_k[0] == pytest.approx(expected, rel=1e-3)
    assert sol.temperature_phase_deg[0] == pytest.approx(45.0, abs=0.1)


@modulated
def test_r_t4_film_on_a_substrate_modulated() -> None:
    f, q = 1000.0, 1.0
    film = ad.Layer("film", 0.05, 10.0, 5e-6, 70e9, 0.3, 2.0e6)  # μ = 0.04 mm
    mu = SI.diffusion_length_mm(f)
    a = 8 * mu
    r = np.linspace(0.0, a, 161)
    sol = ad.solve([film, SI], r, np.full_like(r, q), 1.0, a + 6 * mu, spot_mm=a, frequency_hz=f)
    theta = _layered_1d(film, SI, f, q * 1e6)
    assert sol.temperature_phase_deg is not None
    assert sol.temperature_k[0] == pytest.approx(abs(theta), rel=2e-3)
    assert sol.temperature_phase_deg[0] == pytest.approx(math.degrees(np.angle(theta)), abs=0.2)


@modulated
def test_block_modulated() -> None:
    node = Node(
        "te",
        TYPE.type_id,
        params={"spot_power": 0.01, "spot_radius": 0.05, "points": 41, "frequency": 1000.0},
    )
    shared: dict[str, Any] = {}
    height = _evaluate(node, "height", shared=shared)
    phase = _evaluate(node, "height_phase", shared=shared)
    report = _evaluate(node, "report", shared=shared)
    assert height.heights[20, 20] > 0 and phase.unit == "°"
    assert "1000 Hz" in phase.title and np.isfinite(phase.image.values).all()
    assert report["frequency_hz"] == 1000.0
    assert report["diffusion_length_mm"]["Si"] == pytest.approx(SI.diffusion_length_mm(1000.0))
    steady = _evaluate(Node("st", TYPE.type_id, params={"points": 11}), "temperature_phase")
    assert not steady.image.values.any() and "steady" in steady.title
    with pytest.raises(ExecutionError, match="heat_capacity"):
        no_c = {k: v for k, v in SILICON.items() if k != "heat_capacity"}
        _evaluate(Node("te", TYPE.type_id, params={"frequency": 10.0, "stack": [no_c]}), "height")


@modulated
def test_a_wide_void_under_a_layer_is_an_insulated_plate() -> None:
    """A void much wider than μ below a layer of thickness d, under a wide modulated spot: at the
    centre the layer is a plate with an insulated back, θ = q coth(σd)/(κσ) (1D)."""
    f, q = 1000.0, 1.0
    mu = SI.diffusion_length_mm(f)
    a = 8 * mu
    r = np.linspace(0.0, a, 161)
    sigma = (1 - 1j) / (mu * 1e-3)
    for d in (0.5 * mu, mu):
        sol = ad.solve(
            [SI],
            r,
            np.full_like(r, q),
            1.0,
            a + 6 * mu,
            spot_mm=a,
            frequency_hz=f,
            void=ad.Defect(d, 2 * mu, a),
        )
        assert sol.temperature_phase_deg is not None
        exact = q * 1e6 / (SI.conductivity * sigma) / np.tanh(sigma * d * 1e-3)
        assert sol.temperature_k[0] == pytest.approx(abs(exact), rel=2e-3)
        assert sol.temperature_phase_deg[0] == pytest.approx(math.degrees(np.angle(exact)), abs=0.3)


@modulated
def test_a_void_deeper_than_the_thermal_wave_is_not_seen_in_the_temperature() -> None:
    f, q = 1000.0, 1.0
    mu = SI.diffusion_length_mm(f)
    a = 8 * mu
    r = np.linspace(0.0, a, 161)
    e = np.full_like(r, q)
    plain = ad.solve([SI], r, e, 1.0, a + 8 * mu, spot_mm=a, frequency_hz=f)
    deep = ad.solve(
        [SI], r, e, 1.0, a + 8 * mu, spot_mm=a, frequency_hz=f, void=ad.Defect(5 * mu, mu, 2 * mu)
    )
    assert deep.temperature_k[0] == pytest.approx(plain.temperature_k[0], rel=1e-3)


def test_block_with_a_void() -> None:
    """A shallow void under the spot holds the heat: the centre is warmer and bulges more."""
    shared: dict[str, Any] = {}
    base = {"spot_power": 0.01, "spot_radius": 0.05, "points": 21}
    plain = _evaluate(Node("p", TYPE.type_id, params=base), "report", shared=shared)
    void = {"depth": 0.02, "height": 0.02, "radius": 0.05}
    with_void = _evaluate(
        Node("v", TYPE.type_id, params={**base, "defects": [void]}), "report", shared=shared
    )
    assert with_void["peak_temperature_k"] > 1.2 * plain["peak_temperature_k"]
    assert with_void["centre_displacement_nm"] > plain["centre_displacement_nm"]
    assert with_void["void"] == {
        "depth_mm": 0.02,
        "height_mm": 0.02,
        "radius_mm": 0.05,
        "conductivity": 0.0,
        "heat_capacity": 0.0,
    }
    with pytest.raises(ExecutionError, match="one void"):
        _evaluate(Node("v", TYPE.type_id, params={**base, "defects": [void, void]}), "height")
    with pytest.raises(ExecutionError, match="on the axis"):
        _evaluate(
            Node("v", TYPE.type_id, params={**base, "defects": [dict(void, x=0.1)]}), "height"
        )


def _film(shrinkage: float, youngs_modulus: float = 3e9) -> ad.Layer:
    """A resin film 10 µm thick (E 3 GPa, ν 0.35)."""
    return ad.Layer("resin", 0.01, 0.2, 60e-6, youngs_modulus, 0.35, 1.8e6, shrinkage)


def test_r_s1_shrinking_film_on_a_stiff_substrate() -> None:
    s, film = 0.01, _film(0.01)
    expected = -s * film.thickness_mm * (1 + film.poisson_ratio) / (1 - film.poisson_ratio)
    r = np.linspace(0.0, 0.1, 11)
    errors = []
    for stiffer in (SI, ad.Layer("stiff", 0.0, 148.0, 2.6e-6, 1000 * 3e9, 0.28)):
        sol = ad.solve([film, stiffer], r, np.zeros_like(r), 1.0, 1.0, spot_mm=0.1)
        error = abs(sol.uz_mm[0] / expected - 1)
        assert error < 0.5 * film.youngs_modulus / stiffer.youngs_modulus
        errors.append(error)
    assert errors[1] < errors[0] / 10  # the edge's pull on the substrate: ∝ E_f/E_s


def test_shrinkage_and_heating_add_up() -> None:
    r = np.linspace(0.0, 0.15, 151)
    e = ad.gaussian(0.01, 0.05, r)
    args: dict[str, Any] = {"domain_radius_mm": 2.0, "spot_mm": 0.075}
    plain = ad.solve([dataclasses.replace(_film(0.0), shrinkage=0.0), SI], r, e, 0.65, **args)
    unset = ad.Layer("resin", 0.01, 0.2, 60e-6, 3e9, 0.35, 1.8e6)
    zero = ad.solve([unset, SI], r, e, 0.65, **args)
    assert np.abs(zero.uz_mm - plain.uz_mm).max() < 1e-12 * plain.uz_mm[0]  # s = 0: nothing
    alone = ad.solve([_film(0.002), SI], r, np.zeros_like(r), 0.65, **args)
    both = ad.solve([_film(0.002), SI], r, e, 0.65, **args)
    assert alone.uz_mm[0] < 0 < plain.uz_mm[0]
    assert np.allclose(both.uz_mm, plain.uz_mm + alone.uz_mm, rtol=0, atol=1e-9 * plain.uz_mm[0])
    assert np.abs(both.temperature_k - plain.temperature_k).max() < 1e-12 * plain.temperature_k[0]


def test_block_with_shrinkage() -> None:
    film = {"name": "resin", "thickness": 0.01, "conductivity": 0.2, "expansion": 60e-6}
    film |= {"youngs_modulus": 3e9, "poisson_ratio": 0.35, "heat_capacity": 1.8e6}
    base = {"spot_power": 0.0, "spot_radius": 0.05, "points": 21, "domain_radius": 1.0}
    stack = [dict(film, shrinkage=0.01), SILICON]
    shared: dict[str, Any] = {}
    by_layer = _evaluate(
        Node("a", TYPE.type_id, params={**base, "stack": stack}), "report", {}, shared
    )
    expected = -0.01 * 0.01 * 1.35 / 0.65 * 1e6  # nm
    assert by_layer["centre_displacement_nm"] == pytest.approx(expected, rel=1e-2)
    # the same s as a map of the top layer (its parameter then unused)
    ext = (-0.2, 0.2, -0.2, 0.2)
    flat = Image(np.full((20, 20), 0.01), ext)
    from_map = _evaluate(
        Node("b", TYPE.type_id, params={**base, "stack": [film, SILICON]}),
        "report",
        {"shrinkage": [flat]},
        shared,
    )
    assert from_map["centre_displacement_nm"] == pytest.approx(
        by_layer["centre_displacement_nm"], rel=1e-9
    )
    # a shrunk patch narrower than the image: the surface sinks in the patch only
    uu, vv = np.meshgrid(*(np.linspace(-0.19, 0.19, 20),) * 2)
    patch = Image(np.where(np.hypot(uu, vv) < 0.1, 0.01, 0.0), ext)
    height = _evaluate(
        Node("c", TYPE.type_id, params={**base, "stack": [film, SILICON]}),
        "height",
        {"shrinkage": [patch]},
        shared,
    )
    assert height.heights[10, 10] < 0.9 * expected * 1e-6 < 0
    assert abs(height.heights[0, 0]) < 0.1 * abs(expected) * 1e-6
    with pytest.raises(ExecutionError, match="static"):
        _evaluate(
            Node("d", TYPE.type_id, params={**base, "stack": stack, "frequency": 10.0}), "height"
        )
    with pytest.raises(ExecutionError, match="above the substrate"):
        _evaluate(Node("e", TYPE.type_id, params=base), "height", {"shrinkage": [flat]})


def _complex(amplitude: Any, phase_deg: Any) -> Any:
    return amplitude * np.exp(1j * np.radians(phase_deg))


@modulated
def test_r_l1_transparent_film_modulated() -> None:
    f, q = 1000.0, 1.0
    n, dn_dt = 1.55, 1e-4
    film = ad.Layer("resin", 0.005, 0.2, 60e-6, 3e9, 0.35, 1.8e6, 0.0, n, dn_dt)  # μ = 6 µm
    mu = SI.diffusion_length_mm(f)
    a = 8 * mu
    r = np.linspace(0.0, a, 161)
    sol = ad.solve([film, SI], r, np.full_like(r, q), 1.0, a + 6 * mu, spot_mm=a, frequency_hz=f)
    big_a, big_b, big_c, sigma = _film_wave(film, SI, f, q * 1e6)
    d = film.thickness_mm * 1e-3
    integral = (big_a * (1 - np.exp(-sigma * d)) + big_b * (np.exp(sigma * d) - 1)) / sigma * 1e3
    uniaxial = film.expansion * (1 + film.poisson_ratio) / (1 - film.poisson_ratio)
    nu, nu_s = film.poisson_ratio, SI.poisson_ratio
    lateral = (
        2
        * nu
        * (1 + nu_s)
        * SI.expansion
        * abs(big_c)
        / ((1 + nu) * film.expansion * abs(integral * 1e-3 / d))
    )  # 1.8e-3
    assert sol.interfaces_phase_deg is not None and sol.optical_path_phase_deg is not None
    assert sol.optical_path_mm is not None
    top, bottom = (_complex(sol.interfaces_mm[k], sol.interfaces_phase_deg[k])[0] for k in (0, 1))
    opl = _complex(sol.optical_path_mm, sol.optical_path_phase_deg)[0]
    for measured, expected, tol in (
        (top - bottom, uniaxial * integral, lateral + 2e-3),  # the thickness change
        (opl - n * (top - bottom), dn_dt * integral, 2e-3),  # the thermo-optic part
        (opl, (dn_dt + n * uniaxial) * integral, lateral + 2e-3),
    ):
        assert abs(measured) == pytest.approx(abs(expected), rel=tol)
        assert math.degrees(np.angle(measured / expected)) == pytest.approx(0.0, abs=0.3)
    assert sol.interfaces_mm[0][0] == sol.uz_mm[0]
    # the index part alone (#175 L2): the amplitude of (dn/dT) ∫ ΔT dz
    assert sol.index_path_mm is not None
    assert sol.index_path_mm[0] == pytest.approx(abs(dn_dt * integral), rel=2e-3)


def test_r_l2_shrinking_transparent_film() -> None:
    film = dataclasses.replace(_film(0.01), refractive_index=1.5, thermo_optic=-1e-4)
    stiff = ad.Layer("stiff", 0.0, 148.0, 2.6e-6, 1000 * 3e9, 0.28)
    r = np.linspace(0.0, 0.1, 11)
    sol = ad.solve([film, stiff], r, np.zeros_like(r), 1.0, 1.0, spot_mm=0.1)
    thickness = -0.01 * film.thickness_mm * (1 + film.poisson_ratio) / (1 - film.poisson_ratio)
    assert sol.optical_path_mm is not None and sol.optical_path_phase_deg is None
    assert sol.interfaces_mm.shape == (2, len(sol.r_mm))
    assert sol.optical_path_mm[0] == pytest.approx(1.5 * thickness, rel=5e-4)
    assert abs(sol.interfaces_mm[1][0]) < 5e-4 * abs(thickness)  # the substrate stays
    assert sol.index_path_mm is not None and not sol.index_path_mm.any()  # no heating


def test_block_with_a_transparent_layer() -> None:
    film = {"name": "resin", "thickness": 0.005, "conductivity": 0.2, "expansion": 60e-6}
    film |= {"youngs_modulus": 3e9, "poisson_ratio": 0.35, "heat_capacity": 1.8e6}
    clear = dict(film, refractive_index=1.55, thermo_optic=-1e-4)
    base = {"spot_power": 0.01, "spot_radius": 0.05, "points": 21}
    shared: dict[str, Any] = {}
    node = Node("t", TYPE.type_id, params={**base, "stack": [clear, SILICON]})
    height = _evaluate(node, "height", shared=shared)
    interfaces = _evaluate(node, "interfaces", shared=shared)
    assert len(interfaces) == 2 and all(isinstance(m, HeightMap) for m in interfaces)
    assert np.array_equal(interfaces[0].heights, height.heights)  # the top is the surface
    assert interfaces[1].heights[10, 10] < height.heights[10, 10]  # the hot film expands
    opl = _evaluate(node, "optical_path", shared=shared)
    report = _evaluate(node, "report", shared=shared)
    assert isinstance(opl, HeightMap)
    assert opl.heights[10, 10] * 1e6 == pytest.approx(report["optical_path_centre_nm"], rel=1e-6)
    # the index path (#175 L2): Δ(OPL) less the thickness change n (u_top − u_bottom)
    index = _evaluate(node, "index_path", shared=shared)
    thickness = interfaces[0].heights - interfaces[1].heights
    assert (
        np.abs(index.heights - (opl.heights - 1.55 * thickness)).max()
        < 1e-9 * np.abs(opl.heights).max()
    )
    assert index.heights[10, 10] < 0  # dn/dT < 0
    assert index.heights[10, 10] * 1e6 == pytest.approx(report["index_path_centre_nm"], rel=1e-6)
    assert len(report["interfaces_centre_nm"]) == 2
    profile = _evaluate(node, "profile", shared=shared)
    assert "Δ(OPL) (nm)" in [c.name for c in profile.curves]
    phases = _evaluate(node, "interfaces_phase", shared=shared)
    assert len(phases) == 2 and not phases[1].image.values.any() and "steady" in phases[1].title
    assert len(shared["hpfem_thermoelastic"]) == 1
    opaque = _evaluate(Node("o", TYPE.type_id, params={**base, "points": 5}), "optical_path")
    assert not opaque.heights.any() and "no transparent" in opaque.note
    opaque = _evaluate(Node("o", TYPE.type_id, params={**base, "points": 5}), "index_path")
    assert not opaque.heights.any() and "no transparent" in opaque.note
    for stack, match in (
        ([film, dict(SILICON, refractive_index=3.5)], "substrate"),
        ([film, clear, SILICON], "does not reach"),
        ([dict(film, thermo_optic=1e-4), SILICON], "needs a refractive_index"),
    ):
        with pytest.raises(ExecutionError, match=match):
            _evaluate(Node("e", TYPE.type_id, params={**base, "stack": stack}), "height")


@modulated
def test_block_with_a_transparent_layer_modulated() -> None:
    clear = {"name": "resin", "thickness": 0.005, "conductivity": 0.2, "expansion": 60e-6}
    clear |= {"youngs_modulus": 3e9, "poisson_ratio": 0.35, "heat_capacity": 1.8e6}
    clear |= {"refractive_index": 1.55, "thermo_optic": -1e-4}
    params = {"spot_power": 0.01, "spot_radius": 0.05, "points": 21, "frequency": 1000.0}
    node = Node("m", TYPE.type_id, params={**params, "stack": [clear, SILICON]})
    shared: dict[str, Any] = {}
    opl = _evaluate(node, "optical_path", shared=shared)
    phase = _evaluate(node, "optical_path_phase", shared=shared)
    phases = _evaluate(node, "interfaces_phase", shared=shared)
    height_phase = _evaluate(node, "height_phase", shared=shared)
    assert opl.heights[10, 10] > 0 and phase.unit == "°" and "1000 Hz" in phase.title
    assert np.isfinite(phase.image.values).all()
    assert np.array_equal(phases[0].image.values, height_phase.image.values)


def test_block_errors() -> None:
    with pytest.raises(ExecutionError, match="substrate"):
        _evaluate(
            Node("te", TYPE.type_id, params={"stack": [dict(SILICON, thickness=1.0)]}), "height"
        )


# --- BP1–BP4 (#179 B1): a part bonded on an adhesive layer (`radii`, block `hpfem.bonded_part`) ---


def _bonded_layers(
    a: float, t: float, shrinkage: float, stiffer: float
) -> tuple[ad.Layer, ad.Layer, ad.Layer]:
    """A part (radius a, height a/2) on a resin layer t thick with free shrinkage s on a
    substrate; part and substrate `stiffer` times the resin's E = 3 GPa."""
    part = ad.Layer("part", 0.5 * a, 1.0, 7e-6, stiffer * 3e9, 0.2)
    glue = ad.Layer("glue", t, 0.2, 60e-6, 3e9, 0.35, 1.8e6, shrinkage)
    sub = ad.Layer("sub", 0.0, 148.0, 2.6e-6, stiffer * 3e9, 0.28)
    return part, glue, sub


def test_bp1_shrinking_adhesive_under_a_stiff_part() -> None:
    """A thin adhesive layer bonded between a stiff part and a stiff substrate, free shrinkage s:
    away from its edge it is in uniaxial strain (R-S1), so the part sinks by s t (1 + ν)/(1 − ν);
    the free edge relaxes a band about t wide (area share 2t/a), the stroke converges to the
    limit with t/a."""
    t, s = 0.01, 0.01
    expected = -s * t * 1.35 / 0.65
    errors = []
    for ratio in (25, 50, 100):
        a = ratio * t
        layers = list(_bonded_layers(a, t, s, 1000.0))
        r = np.linspace(0.0, a, 11)
        sol = ad.solve(layers, r, np.zeros_like(r), 1.0, 10 * a, spot_mm=a, radii=[a, a, math.inf])
        error = sol.stroke_mm / expected - 1
        assert abs(error) < t / a  # measured 0.31 t/a
        assert sol.residual_rms_mm < 1e-3 * abs(expected)  # the stiff part stays flat
        assert sol.top_radius_mm == a and sol.stroke_phase_deg is None
        errors.append(error)
    assert errors[0] / errors[2] == pytest.approx(4.0, rel=0.1)  # first order in t/a


def test_bp2_uniform_temperature_change_with_one_expansion() -> None:
    """Part, adhesive and substrate of one α (E, ν differ), a uniform ΔT, the bottom sliding: the
    assembly expands free of stress, u = α ΔT (r, z − z_bottom) – a linear field the FE space holds,
    so exact to rounding. The stroke over the substrate's top is α ΔT (h + t)."""
    alpha, change, domain = 5e-6, 20.0, 5.0
    part = ad.Layer("part", 0.3, 1.1, alpha, 80e9, 0.2)
    glue = ad.Layer("glue", 0.01, 0.2, alpha, 3e9, 0.35)
    sub = ad.Layer("sub", 0.0, 148.0, alpha, 130e9, 0.28)
    r = np.linspace(0.0, 0.5, 11)
    sol = ad.solve(
        [part, glue, sub],
        r,
        np.zeros_like(r),
        1.0,
        domain,
        spot_mm=0.5,
        radii=[0.5, 0.6, math.inf],  # the adhesive wider than the part
        temperature_change_k=change,
        sliding_bottom=True,
    )
    scale = alpha * change * domain
    assert sol.stroke_mm == pytest.approx(scale, rel=1e-9)
    assert sol.residual_rms_mm < 1e-9 * scale and sol.residual_peak_mm < 1e-9 * scale
    depth = np.where(sol.r_mm <= 0.5, 0.0, np.where(sol.r_mm <= 0.6, 0.3, 0.31))
    assert np.abs(sol.uz_mm - alpha * change * (domain - depth)).max() < 1e-9 * scale
    substrate_edge = sol.interfaces_mm[-1][-1]
    assert sol.stroke_mm - substrate_edge == pytest.approx(alpha * change * 0.31, rel=1e-9)
    assert np.isnan(sol.interfaces_mm[0][-1]) and np.isnan(sol.interfaces_mm[1][-1])


def test_bp3_a_part_as_wide_as_the_domain_is_the_layered_stack() -> None:
    """Part and adhesive reaching to the side of the domain are the layered stack of
    `hpfem.thermoelastic` (the same boundary value problem on another mesh): heated by a spot,
    the adhesive shrinking."""
    part = ad.Layer("part", 0.05, 1.1, 7e-6, 80e9, 0.2)
    glue = ad.Layer("glue", 0.01, 0.2, 60e-6, 3e9, 0.35, 1.8e6, 0.002)
    r = np.linspace(0.0, 0.15, 151)
    e = ad.gaussian(0.01, 0.05, r)
    domain = 2.0
    stack = ad.solve([part, glue, SI], r, e, 0.65, domain, spot_mm=0.075)
    bonded = ad.solve(
        [part, glue, SI], r, e, 0.65, domain, spot_mm=0.075, radii=[domain, domain, math.inf]
    )
    assert bonded.absorbed_w == pytest.approx(stack.absorbed_w, rel=1e-4)
    assert bonded.temperature_k[0] == pytest.approx(stack.temperature_k[0], rel=1e-3)
    for k in range(3):  # the interfaces' centres, against the largest displacement
        scale = np.abs(stack.interfaces_mm).max()
        assert abs(bonded.interfaces_mm[k][0] - stack.interfaces_mm[k][0]) < 1e-3 * scale


def _bonded_block(**params: Any) -> Node:
    from rtt_fusion.graph.hpfem_thermoelastic import BONDED_TYPE

    return Node("b", BONDED_TYPE.type_id, params={"points": 21, **params})


def _evaluate_bonded(
    node: Node,
    socket: str,
    shared: dict[str, Any] | None = None,
    inputs: dict[str, Any] | None = None,
) -> Any:
    from rtt_fusion.graph.hpfem_thermoelastic import bonded_part

    g = Graph()
    g.add(node)
    ctx = Context(g, shared={} if shared is None else shared)
    return bonded_part(ctx, node, socket, inputs or {})


def test_block_bonded_part_heated() -> None:
    shared: dict[str, Any] = {}
    node = _bonded_block()  # a glass part 0.5 mm × 0.3 mm on 10 µm epoxy on silicon, 10 mW
    height = _evaluate_bonded(node, "height", shared)
    residual = _evaluate_bonded(node, "residual", shared)
    motion = _evaluate_bonded(node, "motion", shared)
    report = _evaluate_bonded(node, "report", shared)
    assert isinstance(height, HeightMap) and np.isfinite(height.heights).all()
    assert isinstance(residual, HeightMap)
    assert np.isnan(residual.heights[0, 0]) and np.isfinite(residual.heights[10, 10])
    assert motion["stroke_nm"] > 0 and motion["tilt_rad"] == [0.0, 0.0]  # the heated part rises
    assert height.heights[10, 10] * 1e6 > motion["stroke_nm"] > 0  # the centre bulges most
    assert motion["stroke_nm"] == report["stroke_nm"]
    assert report["absorbed_power_w"] == pytest.approx(0.65 * 0.01, rel=1e-3)
    assert [layer["radius_mm"] for layer in report["layers"]] == [0.5, 0.5, None]
    profile = _evaluate_bonded(node, "profile", shared)
    assert [c.name for c in profile.curves][-1] == "residual on the top (nm)"
    assert len(shared["hpfem_bonded_part"]) == 1


def test_block_bonded_part_temperature_change() -> None:
    """The block with one α everywhere and a uniform ΔT: the stroke over the substrate is
    α ΔT (h + t), whatever the domain (BP2 through the block)."""
    alpha = {"expansion": 5e-6}
    params = {
        "part": dict(GLASS_PART, **alpha),
        "adhesive": dict(EPOXY_LAYER, **alpha),
        "substrate": dict(SILICON, **alpha),
        "spot_power": 0.0,
        "temperature_change": -40.0,
    }
    motion = _evaluate_bonded(_bonded_block(**params), "motion")
    expected = 5e-6 * -40.0 * (0.3 + 0.01) * 1e6  # nm
    assert motion["stroke_over_substrate_nm"] == pytest.approx(expected, rel=1e-9)
    assert abs(motion["residual_rms_nm"]) < 1e-9 * abs(expected)


@modulated
def test_block_bonded_part_modulated() -> None:
    shared: dict[str, Any] = {}
    node = _bonded_block(frequency=10.0)
    motion = _evaluate_bonded(node, "motion", shared)
    phase = _evaluate_bonded(node, "height_phase", shared)
    assert motion["stroke_nm"] > 0 and 0 < motion["stroke_phase_deg"] < 180
    assert "10 Hz" in phase.title and np.isfinite(phase.image.values).all()


def test_block_bonded_part_errors() -> None:
    for params, match in (
        ({"part": dict(GLASS_PART, radius=0.0)}, "radius and height"),
        ({"adhesive": dict(EPOXY_LAYER, thickness=-0.01)}, "thickness"),
        ({"adhesive": dict(EPOXY_LAYER, shrinkage=0.01), "frequency": 10.0}, "static"),
        ({"temperature_change": 5.0, "frequency": 10.0}, "static"),
        ({"support": "glued"}, "support"),
        ({"part": dict(GLASS_PART, refractive_index=1.5)}, "transparent"),
    ):
        with pytest.raises(ExecutionError, match=match):
            _evaluate_bonded(_bonded_block(**params), "height")


def test_bp4_the_shrinkage_input_of_the_bonded_part() -> None:
    """BP4: a map of the adhesive's shrinkage (e.g. `material.curing`'s output)."""
    base = {"spot_power": 0.0, "points": 21}
    shared: dict[str, Any] = {}
    s = 0.01
    by_param = _evaluate_bonded(
        _bonded_block(**base, adhesive=dict(EPOXY_LAYER, shrinkage=s)), "motion", shared
    )
    assert by_param["stroke_nm"] < 0  # the adhesive shrinks, the part sinks
    ext = (-1.0, 1.0, -1.0, 1.0)
    flat = Image(np.full((40, 40), s), ext, unit="1")

    def stroke(image: Image) -> float:
        node = _bonded_block(**base)
        motion = _evaluate_bonded(node, "motion", shared, {"shrinkage": [image]})
        return float(motion["stroke_nm"])

    assert stroke(flat) == pytest.approx(by_param["stroke_nm"], rel=1e-9)
    c = (np.arange(40) + 0.5) * 2.0 / 40 - 1.0
    uu, vv = np.meshgrid(c, c)
    disc = np.where(np.hypot(uu, vv) < 0.25, s, 0.0)  # half the part's radius (0.5 mm)
    inner, outer = stroke(Image(disc, ext)), stroke(Image(s - disc, ext))
    assert inner + outer == pytest.approx(by_param["stroke_nm"], rel=1e-9)
    assert inner < 0 and outer < 0 and abs(outer) > abs(inner)  # the larger area moves more
    for image, match in (
        (Image(np.full((40, 40), s), ext, unit="DN"), "holds DN"),
        ("not an image", "image of the adhesive"),
    ):
        with pytest.raises(ExecutionError, match=match):
            _evaluate_bonded(_bonded_block(**base), "height", shared, {"shrinkage": [image]})
    with pytest.raises(ExecutionError, match="give it a thickness"):
        _evaluate_bonded(
            _bonded_block(**base, adhesive=dict(EPOXY_LAYER, thickness=0.0)),
            "height",
            shared,
            {"shrinkage": [flat]},
        )
    with pytest.raises(ExecutionError, match="static"):
        _evaluate_bonded(
            _bonded_block(**base, frequency=10.0), "height", shared, {"shrinkage": [flat]}
        )


def test_the_shrinkage_input_refuses_a_camera_signal() -> None:
    film = {"name": "resin", "thickness": 0.01, "conductivity": 0.2, "expansion": 60e-6}
    film |= {"youngs_modulus": 3e9, "poisson_ratio": 0.35}
    node = Node(
        "u", TYPE.type_id, params={"spot_power": 0.0, "points": 21, "stack": [film, SILICON]}
    )
    signal = Image(np.full((20, 20), 0.01), (-0.2, 0.2, -0.2, 0.2), unit="e⁻")
    with pytest.raises(ExecutionError, match="not a dimensionless shrinkage"):
        _evaluate(node, "height", {"shrinkage": [signal]})


EPOXY = ad.Layer("epoxy", 0.1, 0.2, 6e-5, 3e9, 0.35, 1.8e6)
ALUMINIUM = ad.Layer("Al", 0.0, 237.0, 23e-6, 70e9, 0.33, 2.4e6)
AIR = 0.026  # W/(m K), docs/quellen.md "air"
AIR_HEAT_CAPACITY = 1.2e3  # J/(m³ K)


def _dilatometer(void: ad.Defect | None, frequency_hz: float = 0.0) -> ad.Solution:
    """Epoxy 0.1 mm on aluminium under a Gaussian spot (1/e² radius 0.139 mm, 0.6 mW absorbed)."""
    w = 0.139
    r = np.linspace(0.0, 3 * w, 61)
    return ad.solve(
        [EPOXY, ALUMINIUM],
        r,
        ad.gaussian(0.6e-3, w, r),
        1.0,
        5.0,
        spot_mm=w,
        frequency_hz=frequency_hz,
        void=void,
    )


LUNKER = {"depth_mm": 0.02, "height_mm": 0.02, "radius_mm": 0.05}


def test_r_v1_a_filled_gap_is_a_plane_thermal_resistance() -> None:
    a, q, g = 2.0, 1e-5, 0.01  # spot radius mm, W/mm² (10 W/m²), gap mm
    r = np.linspace(0.0, a, 81)
    e = np.full_like(r, q)
    plain = ad.solve([EPOXY, ALUMINIUM], r, e, 1.0, 20.0, spot_mm=a)
    gap = ad.solve(
        [EPOXY, ALUMINIUM], r, e, 1.0, 20.0, spot_mm=a, void=ad.Defect(0.045, g, 1.5, AIR)
    )
    exact = q * 1e6 * g * 1e-3 * (1 / AIR - 1 / EPOXY.conductivity)
    assert gap.temperature_k[0] - plain.temperature_k[0] == pytest.approx(exact, rel=2e-3)


def test_r_v2_a_filling_without_conductivity_is_the_empty_void() -> None:
    empty = _dilatometer(ad.Defect(**LUNKER))
    tiny = _dilatometer(ad.Defect(**LUNKER, conductivity=1e-7))
    assert tiny.temperature_k[0] == pytest.approx(empty.temperature_k[0], rel=1e-4)
    assert tiny.uz_mm[0] == pytest.approx(empty.uz_mm[0], rel=1e-4)


def test_r_v3_a_filling_of_the_layer_does_not_change_the_heat() -> None:
    same = ad.Defect(**LUNKER, conductivity=EPOXY.conductivity, heat_capacity=EPOXY.heat_capacity)
    assert _dilatometer(same).temperature_k[0] == pytest.approx(
        _dilatometer(None).temperature_k[0], rel=1e-4
    )
    if not ad.modulated_available():
        return
    wave, plain = _dilatometer(same, 1000.0), _dilatometer(None, 1000.0)
    assert wave.temperature_k[0] == pytest.approx(plain.temperature_k[0], rel=1e-4)
    assert wave.temperature_phase_deg is not None and plain.temperature_phase_deg is not None
    assert wave.temperature_phase_deg[0] == pytest.approx(plain.temperature_phase_deg[0], abs=0.01)


def test_r_v4_the_surface_does_not_depend_on_the_softness_of_the_filling(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    air = ad.Defect(**LUNKER, conductivity=AIR)
    soft = _dilatometer(air).uz_mm[0]
    monkeypatch.setattr(ad, "SOFT_FILLING", 1e-8)
    assert _dilatometer(air).uz_mm[0] == pytest.approx(soft, rel=1e-4)


def test_air_in_a_void_takes_part_of_the_heat_but_less_of_the_bulge() -> None:
    """#187: air lowers the extra heating of the void more than its extra bulge."""
    plain, empty = _dilatometer(None), _dilatometer(ad.Defect(**LUNKER))
    air = _dilatometer(ad.Defect(**LUNKER, conductivity=AIR))
    heat = (air.temperature_k[0] - plain.temperature_k[0]) / (
        empty.temperature_k[0] - plain.temperature_k[0]
    )
    bulge = (air.uz_mm[0] - plain.uz_mm[0]) / (empty.uz_mm[0] - plain.uz_mm[0])
    assert 0 < heat < bulge < 1


def test_block_with_a_filled_void() -> None:
    shared: dict[str, Any] = {}
    base = {"spot_power": 0.01, "spot_radius": 0.05, "points": 21}
    void = {"depth": 0.02, "height": 0.02, "radius": 0.05}
    empty = _evaluate(
        Node("v", TYPE.type_id, params={**base, "defects": [void]}), "report", shared=shared
    )
    air = _evaluate(
        Node("a", TYPE.type_id, params={**base, "defects": [dict(void, conductivity=AIR)]}),
        "report",
        shared=shared,
    )
    assert air["peak_temperature_k"] < empty["peak_temperature_k"]
    assert air["void"]["conductivity"] == AIR
    with pytest.raises(ExecutionError, match=">= 0"):
        _evaluate(
            Node("n", TYPE.type_id, params={**base, "defects": [dict(void, conductivity=-1)]}),
            "height",
        )
    if ad.modulated_available():
        wave = {**base, "frequency": 100.0, "defects": [dict(void, conductivity=AIR)]}
        with pytest.raises(ExecutionError, match="heat_capacity"):
            _evaluate(Node("m", TYPE.type_id, params=wave), "height")
