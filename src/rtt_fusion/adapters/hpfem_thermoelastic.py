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

A void (a shrinkage cavity, "Lunker"; TM2) is a cylinder on the axis below the surface: its cells
are left out of the mesh, so its walls are adiabatic and free of traction (`Defect`).

Shrinkage (#178 S1, a curing resin, glue or lacquer): every layer may carry a linear free
shrinkage s (dimensionless; s > 0 shrinks, s < 0 swells), the isotropic eigenstrain −s I of
hp-FEM's `ElasticitySetup.shrinkage` (in the axisymmetric form the hoop part too); the top layer
may instead take a profile s(r). It adds to the thermal strain α ΔT. A shrinking film on a stiff
substrate lowers the surface: u_z = −s t (1 + ν)/(1 − ν) under a wide film (uniaxial strain).

Transparent layers (#175 L1): out come u_z of every interface (the top of every layer, the last
the substrate's top; the first is the surface) and, for the layers with a refractive index n
(the leading layers from the top; dn/dT per layer), the change of the single-pass optical path
through them, Δ(OPL) = Σ ∫ [(dn/dT) ΔT + n ε_zz] dz (mm; > 0: a longer path), along the vertical
line of every radius: n ε_zz integrates to n times the layer's thickness change u_z(top) −
u_z(bottom), ΔT with Gauss–Legendre on every cell (the lines run on cell edges, so it is exact
for the FE temperature). It is the path inside the layers only, not the shift of their top
surface. Modulated heating: complex amplitudes, given as amplitude and phase lag like u_z.
Where a vertical line crosses a void, interfaces and Δ(OPL) are NaN.

Units: hp-FEM computes SI (metres, W/m², K, Pa); every conversion happens here (AGENTS.md rule
3): lengths mm ↔ m, irradiance W/mm² ↔ W/m². Powers of the axisymmetric problem are per radian
(×2π for the body).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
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
    shrinkage: float = 0.0  # linear free shrinkage s (eigenstrain −s I; > 0 shrinks)
    refractive_index: float = 0.0  # n of a transparent layer (0: opaque)
    thermo_optic: float = 0.0  # dn/dT [1/K] of a transparent layer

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
            float(d.get("shrinkage", 0.0) or 0.0),
            float(d.get("refractive_index", 0.0) or 0.0),
            float(d.get("thermo_optic", 0.0) or 0.0),
        )


def transparent_layers(layers: list[Layer]) -> int:
    """The number of transparent layers: those with a refractive index, the leading ones from the
    top (the light has to reach them; the substrate reaches to the depth of the domain and ends
    the optical path)."""
    count = 0
    for k, layer in enumerate(layers):
        if layer.refractive_index < 0:
            raise ValueError(f"layer {k + 1}: a negative refractive index")
        if layer.thermo_optic and layer.refractive_index <= 0:
            raise ValueError(f"layer {k + 1}: thermo_optic needs a refractive_index")
        if layer.refractive_index > 0:
            if k == len(layers) - 1:
                raise ValueError(
                    "the substrate takes no refractive index (the optical path ends on it)"
                )
            if count < k:
                raise ValueError(
                    f"layer {k + 1} is transparent below an opaque one: the light does not reach it"
                )
            count += 1
    return count


@dataclass(frozen=True)
class Defect:
    """A void on the axis: a cylinder of `radius_mm` whose top lies `depth_mm` below the surface,
    `height_mm` tall (no heat and no stress cross its walls)."""

    depth_mm: float
    height_mm: float
    radius_mm: float

    @staticmethod
    def of(d: dict[str, Any]) -> Defect:
        out = Defect(float(d["depth"]), float(d["height"]), float(d["radius"]))
        if not (out.depth_mm > 0 and out.height_mm > 0 and out.radius_mm > 0):
            raise ValueError("a void needs depth, height and radius > 0 (mm)")
        if abs(float(d.get("x", 0.0))) > 0 or abs(float(d.get("y", 0.0))) > 0:
            raise ValueError("the axisymmetric model takes a void on the axis only (x = y = 0)")
        return out

    def holds(self, r: float, depth: float) -> bool:
        """True for a point (r, depth below the surface) inside the void."""
        return r < self.radius_mm and self.depth_mm < depth < self.depth_mm + self.height_mm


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
    #: u_z of the interfaces [layer, radius] (the top of every layer; modulated: amplitudes)
    interfaces_mm: FloatArray = field(default_factory=lambda: np.zeros((0, 0)))
    interfaces_phase_deg: FloatArray | None = None  # their phase lags (modulated)
    optical_path_mm: FloatArray | None = None  # Δ(OPL) through the transparent layers (or None)
    optical_path_phase_deg: FloatArray | None = None  # its phase lag (modulated)


def gaussian(power_w: float, radius_mm: float, r_mm: FloatArray) -> FloatArray:
    """Irradiance (W/mm²) of a Gaussian spot of `power_w` and 1/e² radius `radius_mm`."""
    out: FloatArray = 2 * power_w / (math.pi * radius_mm**2) * np.exp(-2 * (r_mm / radius_mm) ** 2)
    return out


def _pixel_centres(
    shape: tuple[int, ...], extent: tuple[float, float, float, float]
) -> tuple[FloatArray, FloatArray]:
    ny, nx = shape
    u0, u1, v0, v1 = extent
    u = u0 + (np.arange(nx) + 0.5) * (u1 - u0) / nx
    v = v0 + (np.arange(ny) + 0.5) * (v1 - v0) / ny
    uu, vv = np.meshgrid(u, v)
    return uu, vv


def ring_mean(
    values: FloatArray, extent: tuple[float, float, float, float], centre: tuple[float, float]
) -> tuple[FloatArray, FloatArray]:
    """(radii mm, mean) of an image about `centre` (mm): the azimuthal mean in rings one pixel
    wide (NaN pixels left out), the first ring's mean repeated at r = 0."""
    values = np.asarray(values, dtype=float)
    ny, nx = values.shape
    uu, vv = _pixel_centres(values.shape, extent)
    step = min((extent[1] - extent[0]) / nx, (extent[3] - extent[2]) / ny)
    ring = np.floor(np.hypot(uu - centre[0], vv - centre[1]) / step).astype(int).ravel()
    finite = np.isfinite(values).ravel()
    count = np.bincount(ring[finite])
    sums = np.bincount(ring[finite], weights=values.ravel()[finite])
    keep = count > 0
    if not keep.any():
        raise ValueError("the image holds no finite value")
    radii = (np.arange(len(count)) + 0.5) * step
    means = sums[keep] / count[keep]
    return np.concatenate([[0.0], radii[keep]]), np.concatenate([[means[0]], means])


def radial_profile(
    values: FloatArray, extent: tuple[float, float, float, float]
) -> tuple[FloatArray, FloatArray, tuple[float, float]]:
    """(radii mm, irradiance W/mm², centre (u, v) mm) of an image: the azimuthal mean about the
    power centroid, in rings one pixel wide."""
    uu, vv = _pixel_centres(values.shape, extent)
    w = np.clip(np.asarray(values, dtype=float), 0.0, None)
    total = float(w.sum())
    if total <= 0:
        raise ValueError("the heating image carries no power")
    cu, cv = float((w * uu).sum() / total), float((w * vv).sum() / total)
    r, mean = ring_mean(w, extent, (cu, cv))
    return r, mean, (cu, cv)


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


def _with_void(
    layers: list[Layer], r: list[float], z: list[float], void: Defect, domain_mm: float
) -> tuple[list[float], list[float], list[int]]:
    """The nodes with grid lines on the void's walls (its radius, top and bottom, a few cells
    across it) and the layer of every z interval again."""
    if void.depth_mm + void.height_mm >= domain_mm or void.radius_mm >= domain_mm:
        raise ValueError("the void reaches beyond the computed domain")
    inside = [x for x in r if 0 < x < void.radius_mm]
    extra_r = [void.radius_mm] + [void.radius_mm * k / 4 for k in (1, 2, 3)] * (len(inside) < 3)
    top, bottom = -void.depth_mm, -(void.depth_mm + void.height_mm)
    between = [x for x in z if bottom < x < top]
    extra_z = [top, bottom] + [top + (bottom - top) * k / 4 for k in (1, 2, 3)] * (len(between) < 3)
    rs = sorted({round(x, 12) for x in r + extra_r})
    zs = sorted({round(x, 12) for x in z + extra_z})
    bounds = []  # depth of every layer's bottom
    depth = 0.0
    for layer in layers:
        depth += layer.thickness_mm if layer.thickness_mm > 0 else math.inf
        bounds.append(depth)
    owner = [
        next(k for k, b in enumerate(bounds) if -0.5 * (zs[j] + zs[j + 1]) < b)
        for j in range(len(zs) - 1)
    ]
    return rs, zs, owner


def _layer_tops(layers: list[Layer]) -> list[float]:
    """Depth (mm) of the top of every layer below the surface (the first 0)."""
    tops = [0.0]
    for layer in layers[:-1]:
        tops.append(tops[-1] + layer.thickness_mm)
    return tops


def _shrinkage_grid(
    layers: list[Layer],
    z_nodes: list[float],
    domain_mm: float,
    top_profile: tuple[FloatArray, FloatArray] | None,
) -> tuple[list[list[float]], FloatArray] | None:
    """Axes (r, z in m) and values of the shrinkage s(r, z) as a grid field, or None without any:
    constant in every layer (the top one s(r) from `top_profile`, radii in mm), the jumps at the
    interfaces kept sharp by two grid lines a hair (1e-6 of the thinnest cell) apart – the
    quadrature points lie inside the cells, never between them."""
    if top_profile is None and not any(layer.shrinkage for layer in layers):
        return None
    if top_profile is None:
        r_axis, top = np.array([0.0]), np.array([layers[0].shrinkage])
    else:
        r_axis, top = (np.asarray(x, dtype=float) for x in top_profile)
        if r_axis[-1] < domain_mm:  # beyond the profile its last value
            r_axis, top = np.append(r_axis, domain_mm * 1.001), np.append(top, top[-1])
    hair = 1e-6 * float(np.min(np.diff(z_nodes)))
    tops = _layer_tops(layers)
    z_axis: list[float] = []
    columns: list[FloatArray] = []
    for k, layer in enumerate(layers):
        upper = -tops[k] - (hair if k else 0.0)
        lower = z_nodes[0] if k == len(layers) - 1 else -tops[k + 1] + hair
        column = top if k == 0 else np.full_like(r_axis, layer.shrinkage)
        z_axis += [upper, lower]
        columns += [column, column]
    values = np.stack(columns[::-1], axis=1)  # [r, z] with z increasing
    return [list(r_axis * M_PER_MM), [z * M_PER_MM for z in z_axis[::-1]]], values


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
    void: Defect | None = None,
    top_shrinkage: tuple[FloatArray, FloatArray] | None = None,
) -> Solution:
    """Temperature rise and surface displacement of the axisymmetric sample heated by the
    irradiance profile `irradiance(r_mm)` (W/mm², zero beyond the last radius); with
    `frequency_hz` > 0 the irradiance is the amplitude of a modulated heating and amplitudes and
    phase lags come back; `void` a cavity on the axis; `top_shrinkage` (radii mm, s) the shrinkage
    profile of the top layer in place of its `shrinkage` (its last value beyond the last radius).
    The layers' shrinkage adds to the thermal strain (with a modulated heating it is a static
    load added to the amplitude: give it with steady heating only)."""
    hp = _hp()
    r_mm = np.asarray(r_mm, dtype=float)
    irradiance = np.asarray(irradiance, dtype=float)
    if not layers:
        raise ValueError("the sample needs at least the substrate")
    if spot_mm is None:  # the radius that holds 99.9 % of the power (all of r without heating)
        ring = irradiance * np.gradient(r_mm) * r_mm
        cum = np.cumsum(ring)
        at = int(np.searchsorted(cum, 0.999 * cum[-1])) if cum[-1] > 0 else len(r_mm) - 1
        spot_mm = float(r_mm[min(at, len(r_mm) - 1)])
    spot_mm = max(spot_mm, 1e-6)
    modulated = frequency_hz > 0
    if modulated and any(layer.heat_capacity <= 0 for layer in layers):
        raise ValueError("modulated heating needs the heat capacity ρc of every layer")
    if modulated and (top_shrinkage is not None or any(layer.shrinkage for layer in layers)):
        raise ValueError("shrinkage is static: give it with steady heating (frequency 0)")
    if top_shrinkage is not None and layers[0].thickness_mm <= 0:
        raise ValueError("a shrinkage profile needs a layer above the substrate")
    transparent_layers(layers)  # checks the optics before the solve
    r_nodes, z_nodes, owner = _meridian(
        layers, spot_mm, domain_radius_mm, cells_per_spot, frequency_hz if modulated else 0.0
    )
    if void is not None:
        r_nodes, z_nodes, owner = _with_void(layers, r_nodes, z_nodes, void, domain_radius_mm)
    nr = len(r_nodes)
    grid = np.array([[ri, zj] for zj in z_nodes for ri in r_nodes])
    cells: list[list[int]] = []
    tags: list[int] = []
    for j in range(len(z_nodes) - 1):
        for i in range(nr - 1):
            if void is not None and void.holds(
                0.5 * (r_nodes[i] + r_nodes[i + 1]), -0.5 * (z_nodes[j] + z_nodes[j + 1])
            ):
                continue  # inside the void
            a = j * nr + i
            cells += [[a, a + 1, a + nr + 1], [a, a + nr + 1, a + nr]]
            tags += [owner[j] + 1, owner[j] + 1]
    used = np.unique(np.array(cells))
    renumber = np.full(len(grid), -1)
    renumber[used] = np.arange(len(used))
    vertices = grid[used] * M_PER_MM
    mesh = hp.Mesh2D(vertices, renumber[np.array(cells)], tags)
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
    shrinkage = _shrinkage_grid(layers, z_nodes, domain_radius_mm, top_shrinkage)
    if shrinkage is not None:  # adds to the thermal strain
        es.set_shrinkage_grid(hp.GridField2D(shrinkage[0], shrinkage[1].ravel()))
    es.axisymmetric = True
    es.axis_tag = AXIS
    es.displacements = [hp.DisplacementCondition2D(BOTTOM, [True, True])]
    elasticity = hp.Elasticity2D(h1, es)
    u = elasticity.solve()

    # u_z of every interface (the first the surface) on the radii of the mesh
    tops = _layer_tops(layers)
    points = np.array([[ri * M_PER_MM, -d * M_PER_MM] for d in tops for ri in r_nodes])
    shift = np.asarray(elasticity.displacements_at(u, points))
    interfaces = np.asarray(shift[:, 1], dtype=complex).reshape(len(tops), nr) / M_PER_MM
    locator = hp.PointLocator2D(mesh)

    def temperature_at(r: float, z: float) -> complex:
        return complex(hp.evaluate_h1(h1, t, locator, [r * M_PER_MM, z * M_PER_MM]))

    temperature = np.array([temperature_at(ri, 0.0) for ri in r_nodes])
    optical = _optical_path(
        layers, r_nodes, z_nodes, owner, interfaces, temperature_at, int(order), void
    )

    def part(x: Any) -> FloatArray:  # steady: the real value; modulated: the amplitude
        out: FloatArray = np.abs(x) if modulated else np.real(x)
        return out

    def lag(x: Any) -> FloatArray | None:
        return np.degrees(np.angle(x)) if modulated else None

    return Solution(
        r_mm=np.asarray(r_nodes),
        uz_mm=part(interfaces[0]),
        temperature_k=part(temperature),
        absorbed_w=absorbed,
        domain_radius_mm=domain_radius_mm,
        dofs=int(h1.num_dofs),
        frequency_hz=frequency_hz if modulated else 0.0,
        uz_phase_deg=lag(interfaces[0]),
        temperature_phase_deg=lag(temperature),
        interfaces_mm=part(interfaces),
        interfaces_phase_deg=lag(interfaces),
        optical_path_mm=None if optical is None else part(optical),
        optical_path_phase_deg=None if optical is None else lag(optical),
    )


def _optical_path(
    layers: list[Layer],
    r_nodes: list[float],
    z_nodes: list[float],
    owner: list[int],
    interfaces: Any,
    temperature_at: Any,
    order: int,
    void: Defect | None,
) -> Any:
    """Δ(OPL) (mm, complex) through the transparent layers on the radii `r_nodes`, or None without
    any: n (u_z(top) − u_z(bottom)) + (dn/dT) ∫ ΔT dz per layer; NaN where a line crosses the
    void."""
    count = transparent_layers(layers)
    if count == 0:
        return None
    xi, wi = np.polynomial.legendre.leggauss(order + 1)  # exact for ΔT of order p on an edge
    bottom = _layer_tops(layers)[count]  # depth of the transparent layers' bottom
    blocked = [void is not None and r < void.radius_mm and void.depth_mm < bottom for r in r_nodes]
    out = np.zeros(len(r_nodes), dtype=complex)
    for k in range(count):
        layer = layers[k]
        out += layer.refractive_index * (interfaces[k] - interfaces[k + 1])
        if not layer.thermo_optic:
            continue
        cells = [(z_nodes[j], z_nodes[j + 1]) for j in range(len(owner)) if owner[j] == k]
        for i, r in enumerate(r_nodes):
            if blocked[i]:
                continue
            integral = sum(
                w * 0.5 * (hi - lo) * temperature_at(r, 0.5 * (hi + lo) + 0.5 * (hi - lo) * x)
                for lo, hi in cells
                for x, w in zip(xi, wi, strict=True)
            )
            out[i] += layer.thermo_optic * integral
    out[np.array(blocked)] = complex(math.nan, math.nan)  # no optical path across the void
    return out


def on_grid(
    r_mm: FloatArray, values: FloatArray, u: FloatArray, v: FloatArray, centre: tuple[float, float]
) -> FloatArray:
    """A radial profile on the grid u × v (mm) about `centre` (linear in r)."""
    uu, vv = np.meshgrid(u, v)
    out: FloatArray = np.interp(np.hypot(uu - centre[0], vv - centre[1]), r_mm, values)
    return out
