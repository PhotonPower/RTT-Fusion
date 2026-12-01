"""Adapter for hp-FEM's heat conduction and elasticity: the thermoelastic deformation of a sample
heated by a laser (concept #165, stages TM1 and TM2: steady or modulated, axisymmetric, a stack of
layers).

The heating laser's irradiance on the sample (W/mm², from a detector of the heating path or a
Gaussian spot) is absorbed at the surface: a heat flux q_s = A · E into the body (hp-FEM #166,
`Thermal.flux_load`). The temperature rise solves the axisymmetric heat equation on the meridian
(hp-FEM #167) with T = 0 on the far boundary (side r = R and bottom z = −R, the heat sink), and
goes as the thermal strain α ΔT into the axisymmetric elasticity with the bottom clamped. The
surface displacement u_z (towards the light: the body lies at z < 0) and the temperature rise
come back on the surface radii.

Modulated heating (TM2, hp-FEM #168): the irradiance is the amplitude of a heating at f; hp-FEM
solves for the complex amplitude θ of T = T̄ + Re(θ e^(−iωt)) (needs ρc per layer) and the
quasi-static elasticity takes it as a complex temperature. Out come amplitude and phase lag
arg θ (degrees; positive: the response follows the heating later). The mesh resolves the
diffusion length μ = √(2κ/(ρc ω)) of every layer.

Units: hp-FEM computes SI (metres, W/m², K, Pa); every conversion happens here (AGENTS.md rule
3): lengths mm ↔ m, irradiance W/mm² ↔ W/m². Powers of the axisymmetric problem are per radian
(×2π for the body).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np

from rtt_fusion._types import FloatArray

ADAPTER_VERSION = "0.1.0"
M_PER_MM = 1e-3
W_PER_M2_PER_W_PER_MM2 = 1e6

#: facet tags of the meridian
TOP, SIDE, BOTTOM, AXIS = 1, 2, 3, 4


def _hp() -> Any:
    import hpfem

    return hpfem


def available() -> bool:
    """True with an hp-FEM that has the boundary flux and the axisymmetric heat conduction."""
    try:
        hp = _hp()
    except ImportError:
        return False
    setup = hp.ThermalSetup()
    return hasattr(setup, "heat_flux") and hasattr(setup, "axisymmetric")


def modulated_available() -> bool:
    """True with an hp-FEM that has the time-harmonic heat conduction (0.8)."""
    try:
        hp = _hp()
    except ImportError:
        return False
    return hasattr(hp.ThermalSetup(), "angular_frequency")


@dataclass(frozen=True)
class Layer:
    """A layer of the sample, from the top down; the last one with thickness 0 is the substrate
    (it reaches to the depth of the domain)."""

    name: str
    thickness_mm: float
    conductivity: float  # κ [W/(m K)]
    expansion: float  # α [1/K]
    youngs_modulus: float  # E [Pa]
    poisson_ratio: float  # ν
    heat_capacity: float = 0.0  # ρc [J/(m³ K)] (modulated heating)

    def diffusion_length_mm(self, frequency_hz: float) -> float:
        """μ = √(2κ/(ρc ω)) in mm (inf for steady heating or without ρc)."""
        if frequency_hz <= 0 or self.heat_capacity <= 0:
            return math.inf
        omega = 2 * math.pi * frequency_hz
        return math.sqrt(2 * self.conductivity / (self.heat_capacity * omega)) / M_PER_MM

    @staticmethod
    def of(d: dict[str, Any]) -> Layer:
        return Layer(
            str(d.get("name", "")),
            float(d.get("thickness", 0.0)),
            float(d["conductivity"]),
            float(d["expansion"]),
            float(d["youngs_modulus"]),
            float(d["poisson_ratio"]),
            float(d.get("heat_capacity", 0.0)),
        )


@dataclass
class Solution:
    """The surface of the heated sample on the radii `r_mm`."""

    r_mm: FloatArray
    uz_mm: FloatArray  # displacement towards the light (modulated: its amplitude)
    temperature_k: FloatArray  # temperature rise (modulated: its amplitude)
    absorbed_w: float  # absorbed power of the body (2π × per radian; modulated: the amplitude)
    domain_radius_mm: float
    dofs: int
    frequency_hz: float = 0.0
    uz_phase_deg: FloatArray | None = None  # phase lag of u_z (modulated)
    temperature_phase_deg: FloatArray | None = None  # phase lag of the temperature (modulated)


def gaussian(power_w: float, radius_mm: float, r_mm: FloatArray) -> FloatArray:
    """Irradiance (W/mm²) of a Gaussian spot of `power_w` and 1/e² radius `radius_mm`."""
    out: FloatArray = 2 * power_w / (math.pi * radius_mm**2) * np.exp(-2 * (r_mm / radius_mm) ** 2)
    return out


def radial_profile(
    values: FloatArray, extent: tuple[float, float, float, float]
) -> tuple[FloatArray, FloatArray, tuple[float, float]]:
    """(radii mm, irradiance W/mm², centre (u, v) mm) of an image: the azimuthal mean about the
    power centroid, in rings one pixel wide."""
    ny, nx = values.shape
    u0, u1, v0, v1 = extent
    du, dv = (u1 - u0) / nx, (v1 - v0) / ny
    u = u0 + (np.arange(nx) + 0.5) * du
    v = v0 + (np.arange(ny) + 0.5) * dv
    uu, vv = np.meshgrid(u, v)
    w = np.clip(np.asarray(values, dtype=float), 0.0, None)
    total = float(w.sum())
    if total <= 0:
        raise ValueError("the heating image carries no power")
    cu, cv = float((w * uu).sum() / total), float((w * vv).sum() / total)
    r = np.hypot(uu - cu, vv - cv)
    step = min(du, dv)
    ring = np.floor(r / step).astype(int)
    count = np.bincount(ring.ravel())
    sums = np.bincount(ring.ravel(), weights=w.ravel())
    keep = count > 0
    radii = (np.arange(len(count)) + 0.5) * step
    return (
        np.concatenate([[0.0], radii[keep]]),
        np.concatenate([[sums[keep][0] / count[keep][0]], sums[keep] / count[keep]]),
        (cu, cv),
    )


def _graded(
    start: float, end: float, first: float, growth: float = 1.35, largest: float = math.inf
) -> list[float]:
    """Nodes from `start` to `end` (end > start) with the first step `first`, growing up to
    `largest`."""
    nodes = [start]
    step = min(first, largest)
    while nodes[-1] < end - 1e-12 * (end - start):
        nodes.append(min(nodes[-1] + step, end))
        step = min(step * growth, largest)
    return nodes


def _meridian(
    layers: list[Layer],
    spot_mm: float,
    domain_mm: float,
    cells_per_spot: int,
    frequency_hz: float = 0.0,
) -> tuple[list[float], list[float], list[int]]:
    """Nodes in r and z (mm, z ≤ 0 increasing) and the layer index of every z interval. For
    modulated heating no cell is taller than a third of its layer's diffusion length, nor wider
    than a third of the substrate's (the field varies laterally on that scale)."""
    largest = layers[-1].diffusion_length_mm(frequency_hz) / 3
    h = min(spot_mm / cells_per_spot, largest)
    n_spot = max(cells_per_spot, math.ceil(spot_mm / h))
    r = [spot_mm * i / n_spot for i in range(n_spot + 1)]
    r += _graded(r[-1], domain_mm, h, largest=largest)[1:]
    z = [0.0]
    owner: list[int] = []
    for k, layer in enumerate(layers):
        if layer.thickness_mm > 0:
            tallest = min(h, layer.diffusion_length_mm(frequency_hz) / 3)
            n = max(2, math.ceil(layer.thickness_mm / tallest))
            for _ in range(n):
                z.append(z[-1] - layer.thickness_mm / n)
                owner.append(k)
        else:  # the substrate to the depth of the domain
            down = _graded(-z[-1], domain_mm, min(h, domain_mm / 4), largest=largest)[1:]
            for d in down:
                z.append(-d)
                owner.append(k)
            break
    else:
        raise ValueError("the last layer is the substrate: give it thickness 0")
    zs = z[::-1]
    return r, zs, owner[::-1]


def solve(
    layers: list[Layer],
    r_mm: FloatArray,
    irradiance: FloatArray,
    absorptance: float,
    domain_radius_mm: float,
    order: int = 3,
    cells_per_spot: int = 12,
    spot_mm: float | None = None,
    frequency_hz: float = 0.0,
) -> Solution:
    """Temperature rise and surface displacement of the axisymmetric sample heated by the
    irradiance profile `irradiance(r_mm)` (W/mm², zero beyond the last radius); with
    `frequency_hz` > 0 the irradiance is the amplitude of a modulated heating and amplitudes and
    phase lags come back."""
    hp = _hp()
    r_mm = np.asarray(r_mm, dtype=float)
    irradiance = np.asarray(irradiance, dtype=float)
    if not layers:
        raise ValueError("the sample needs at least the substrate")
    if spot_mm is None:  # the radius that holds 99.9 % of the power
        ring = irradiance * np.gradient(r_mm) * r_mm
        cum = np.cumsum(ring)
        spot_mm = float(r_mm[min(int(np.searchsorted(cum, 0.999 * cum[-1])), len(r_mm) - 1)])
    spot_mm = max(spot_mm, 1e-6)
    modulated = frequency_hz > 0
    if modulated and any(layer.heat_capacity <= 0 for layer in layers):
        raise ValueError("modulated heating needs the heat capacity ρc of every layer")
    r_nodes, z_nodes, owner = _meridian(
        layers, spot_mm, domain_radius_mm, cells_per_spot, frequency_hz if modulated else 0.0
    )
    nr = len(r_nodes)
    vertices = np.array([[ri, zj] for zj in z_nodes for ri in r_nodes]) * M_PER_MM
    cells: list[list[int]] = []
    tags: list[int] = []
    for j in range(len(z_nodes) - 1):
        for i in range(nr - 1):
            a = j * nr + i
            cells += [[a, a + 1, a + nr + 1], [a, a + nr + 1, a + nr]]
            tags += [owner[j] + 1, owner[j] + 1]
    mesh = hp.Mesh2D(vertices, np.array(cells), tags)
    top_z, bottom_z, side_r = 0.0, z_nodes[0] * M_PER_MM, r_nodes[-1] * M_PER_MM
    tol = 1e-12 * domain_radius_mm * M_PER_MM
    for f in mesh.boundary_facets:
        a, b = mesh.facet_vertices(int(f))
        pa, pb = vertices[a], vertices[b]
        if abs(pa[0]) < tol and abs(pb[0]) < tol:
            mesh.set_facet_tag(int(f), AXIS)
        elif abs(pa[1] - top_z) < tol and abs(pb[1] - top_z) < tol:
            mesh.set_facet_tag(int(f), TOP)
        elif abs(pa[1] - bottom_z) < tol and abs(pb[1] - bottom_z) < tol:
            mesh.set_facet_tag(int(f), BOTTOM)
        elif abs(pa[0] - side_r) < tol and abs(pb[0] - side_r) < tol:
            mesh.set_facet_tag(int(f), SIDE)
    h1 = hp.DofMap2D(mesh, int(order))

    # heat: the absorbed irradiance as a flux into the body, the far boundary the heat sink
    setup = hp.ThermalSetup()
    setup.axisymmetric = True
    setup.axis_tag = AXIS
    setup.background_conductivity = layers[-1].conductivity
    setup.conductivity = {k + 1: layer.conductivity for k, layer in enumerate(layers)}
    setup.fixed_temperature = [(SIDE, 0.0), (BOTTOM, 0.0)]
    if modulated:
        setup.angular_frequency = 2 * math.pi * frequency_hz
        setup.background_heat_capacity = layers[-1].heat_capacity
        setup.heat_capacity = {k + 1: layer.heat_capacity for k, layer in enumerate(layers)}
    thermal = hp.Thermal2D(h1, setup)
    # zero beyond the last radius: a step right after it, then zero to beyond the domain
    edge = r_mm[-1] * (1 + 1e-9) + 1e-12
    far = max(edge, domain_radius_mm) * 1.001 + 1e-9
    axis = np.concatenate([r_mm, [edge, far]]) * M_PER_MM
    flux = np.concatenate([irradiance, [0.0, 0.0]]) * absorptance * W_PER_M2_PER_W_PER_MM2
    if axis[0] > 0:
        axis = np.concatenate([[0.0], axis])
        flux = np.concatenate([[flux[0]], flux])
    load = thermal.flux_load(TOP, hp.GridField2D([list(axis), [0.0]], flux))
    absorbed = float(np.real(load[: mesh.num_vertices]).sum()) * 2 * math.pi
    t = thermal.solve_load(load)

    # elasticity: the thermal strain, the bottom clamped, the surface free
    es = hp.ElasticitySetup2D()
    sub = layers[-1]
    es.background = hp.ElasticMaterial(sub.youngs_modulus, sub.poisson_ratio)
    es.materials = {
        k + 1: hp.ElasticMaterial(layer.youngs_modulus, layer.poisson_ratio)
        for k, layer in enumerate(layers)
    }
    es.background_expansion = sub.expansion
    es.thermal_expansion = {k + 1: layer.expansion for k, layer in enumerate(layers)}
    es.temperature = t
    es.reference_temperature = 0.0
    es.axisymmetric = True
    es.axis_tag = AXIS
    es.displacements = [hp.DisplacementCondition2D(BOTTOM, [True, True])]
    elasticity = hp.Elasticity2D(h1, es)
    u = elasticity.solve()

    surface = np.array([[ri * M_PER_MM, 0.0] for ri in r_nodes])
    shift = np.asarray(elasticity.displacements_at(u, surface))
    locator = hp.PointLocator2D(mesh)
    temperature = np.array([complex(hp.evaluate_h1(h1, t, locator, list(p))) for p in surface])
    uz = np.asarray(shift[:, 1], dtype=complex) / M_PER_MM
    if not modulated:
        return Solution(
            r_mm=np.asarray(r_nodes),
            uz_mm=np.real(uz),
            temperature_k=np.real(temperature),
            absorbed_w=absorbed,
            domain_radius_mm=domain_radius_mm,
            dofs=int(h1.num_dofs),
        )
    return Solution(
        r_mm=np.asarray(r_nodes),
        uz_mm=np.abs(uz),
        temperature_k=np.abs(temperature),
        absorbed_w=absorbed,
        domain_radius_mm=domain_radius_mm,
        dofs=int(h1.num_dofs),
        frequency_hz=frequency_hz,
        uz_phase_deg=np.degrees(np.angle(uz)),
        temperature_phase_deg=np.degrees(np.angle(temperature)),
    )


def on_grid(
    r_mm: FloatArray, values: FloatArray, u: FloatArray, v: FloatArray, centre: tuple[float, float]
) -> FloatArray:
    """A radial profile on the grid u × v (mm) about `centre` (linear in r)."""
    uu, vv = np.meshgrid(u, v)
    out: FloatArray = np.interp(np.hypot(uu - centre[0], vv - centre[1]), r_mm, values)
    return out
