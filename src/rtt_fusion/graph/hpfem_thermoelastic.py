"""Blocks `hpfem.thermoelastic` – the thermoelastic deformation of a sample heated by a laser
(concept #165, stages TM1/TM2 – steady or modulated, axisymmetric, a stack of layers; the Linnik
micro-dilatometer) – and `hpfem.bonded_part` (a part bonded on an adhesive layer, #179 B1).

A data block without light. Input `heating`: the irradiance of the heating laser on the sample
(`imaging.Image`, W/mm²; a detector of the heating path) – without it a Gaussian spot of
`spot_power` and 1/e² radius `spot_radius`. hp-FEM (adapter `adapters.hpfem_thermoelastic`)
solves the heat conduction with the absorbed irradiance as a flux into the body and the
elasticity with the thermal strain, axisymmetric about the spot's centre; out come

- `height`: the surface displacement towards the light as a `HeightMap` (mm) on the grid of the
  heating image (or `points` × `points` over `size`), for the probe of the measuring arm,
- `temperature`: the temperature rise of the surface (a `View`, K, for display),
- `temperature_map`: the same values as a `TemperatureMap` (K, data type `temperature_map`) on
  the grid of `height`, for the input `temperature` of the probe's `rtt.mirror`
  (thermoreflectance, #177),
- `profile`: u_z (nm) and ΔT (K) over the radius (a `View` of curves),
- `report`: absorbed power, peak temperature, centre displacement, domain, DoFs.

Modulated heating (`frequency` > 0, TM2; hp-FEM's time-harmonic heat conduction): the irradiance
is the amplitude of the heating; `height` and `temperature` are amplitudes, `height_phase` and
`temperature_phase` their phase lags (degrees; positive: the response follows the heating later),
`profile` shows them too. Every layer needs its heat capacity `heat_capacity` (ρc); the diffusion
length √(2κ/(ρc ω)) – the depth the signal comes from – is in the report.

A void (`defects`: one cylinder on the axis – depth of its top below the surface, height, radius,
mm) is left out of the mesh: no heat and no stress cross its walls. A filled void (#187; a gas in a
cavity or a delamination) takes the filling's `conductivity` (W/(m K)) and, for modulated heating,
`heat_capacity` (ρc, J/(m³ K)): it conducts heat but is mechanically a very soft solid (its walls
stay practically free). Air: κ 0.026 W/(m K), ρc 1.2e3 J/(m³ K). Off-axis voids and 3D come with
TM3.

Shrinkage (#178 S1; a curing resin, glue or lacquer): every layer of `stack` may carry
`shrinkage`, the linear free shrinkage s (dimensionless; > 0 shrinks, < 0 swells), an isotropic
eigenstrain −s I that adds to the thermal strain (steady heating only: it is static). The input
`shrinkage` (an `imaging.Image` of s on the sample, dimensionless, the grid and extent in mm like
the heating image) gives the top layer a profile s(r) in its place: the azimuthal mean about the
axis of the model (the heating spot's centre), beyond the image its outermost ring. A shrinking
film lowers the surface (u_z < 0). Without a heating (`spot_power` 0) the block computes the
shrinkage alone.

Transparent layers (#175 L1; polymers, glues, lacquers): a layer of `stack` with
`refractive_index` n (and `thermo_optic` dn/dT, 1/K) is transparent – the leading layers from the
top; the substrate stays opaque. Out come

- `interfaces`: u_z of every interface as a list of `HeightMap` (mm, towards the light positive;
  data type `height_maps`), from the top down: the top of every layer, the first the surface
  (= `height`), the last the substrate's top – for the input `interfaces` of the layered sample's
  `rtt.section` (#175 L2),
- `optical_path`: the change of the single-pass optical path through the transparent layers,
  Δ(OPL) = ∫ [(dn/dT) ΔT + n ε_zz] dz over their thickness, as a `HeightMap` (mm; > 0: a longer
  path; ε_zz the total strain along the thickness, thermal and shrinkage) – the path inside the
  layers only: the shift of their top is `height`. Zero without a transparent layer.
- `index_path`: the part of `optical_path` by the change of the index alone, ∫ (dn/dT) ΔT dz
  (mm; the rest, n ∫ ε_zz dz = n Δd, is the change of the thickness, which the layered sample
  carries in its interfaces) – for the input `index_path` of the layered sample (#175 L2).
  With modulated heating an amplitude (its phase is that of the thermo-optic integral; no output).

With modulated heating both are amplitudes; `interfaces_phase` (a list of `View`) and
`optical_path_phase` (a `View`) give their phase lags like `height_phase`. Where a vertical line
crosses a void they are NaN.

Block `hpfem.bonded_part` (#179, stage B1): a cylindrical part (`part`: radius, height, material)
on an adhesive layer (`adhesive`: thickness, radius – 0: the part's –, material, `shrinkage`) on
the substrate (`substrate`, a half space to the depth of the domain), axisymmetric, the same
adapter. The part's side, the adhesive's edge and the substrate's top beside the part are
adiabatic and free of traction; the heating (input `heating` or the Gaussian spot) enters the
part's top. Loads: heating (steady or modulated), the adhesive's (or any material's) shrinkage –
the input `shrinkage` (an image of s, no unit or "1", e.g. from `material.curing`) gives the
adhesive's profile about the part's axis in place of its parameter – and
a uniform `temperature_change` of the whole assembly against its stress-free state (static). The
bottom of the computed substrate block slides (`support`; u_z = 0) or is clamped. Out come

- `height`: u_z of the surface seen from above (mm, towards the light): the part's top, beside it
  the adhesive's and the substrate's top (displacements, not the step of the geometry),
- `residual`: the part's top less its stroke (mm; NaN beside the part),
- `motion`: the stroke – the mean u_z over the part's top, the piston along the axis – the RMS and
  peak of the residual, the tilt (zero by symmetry), u_z of the substrate's top at the edge of
  the domain and the stroke over it (with a temperature change the absolute stroke holds the
  expansion of the computed substrate block; the stroke over the substrate does not),
- `temperature`, `temperature_map`, `profile`, `height_phase` (modulated), `report`.
"""

from __future__ import annotations

import hashlib
import json
import math
from typing import Any

import numpy as np

from rtt_fusion._types import FloatArray
from rtt_fusion.adapters import hpfem_thermoelastic as ad
from rtt_fusion.graph.display import Curve, View
from rtt_fusion.graph.execute import Context, Evaluator, ExecutionError
from rtt_fusion.graph.heightmap import HeightMap
from rtt_fusion.graph.imaging import Image
from rtt_fusion.graph.model import Category, Node, NodeType, ParamSpec, data_in, data_out
from rtt_fusion.graph.registry import NodeTypeRegistry
from rtt_fusion.graph.thermoreflectance import TemperatureMap

#: silicon at room temperature (κ, α, E, ν, ρc): a substrate that reaches to the depth of the domain
SILICON = {
    "name": "Si",
    "thickness": 0.0,
    "conductivity": 148.0,
    "expansion": 2.6e-6,
    "youngs_modulus": 130e9,
    "poisson_ratio": 0.28,
    "heat_capacity": 1.63e6,
}

TYPE = NodeType(
    "hpfem.thermoelastic",
    Category.DATA,
    (
        data_in("heating", "result", "heating"),
        data_in("shrinkage", "result", "shrinkage"),
        data_out("height", "height_map", "height"),
        data_out("temperature", "result", "temperature"),
        data_out("temperature_map", "temperature_map", "temperature map"),
        data_out("profile", "result", "profile"),
        data_out("height_phase", "result", "height phase"),
        data_out("temperature_phase", "result", "temperature phase"),
        data_out("interfaces", "height_maps", "interfaces"),
        data_out("interfaces_phase", "result", "interfaces phase"),
        data_out("optical_path", "height_map", "optical path"),
        data_out("optical_path_phase", "result", "optical path phase"),
        data_out("index_path", "height_map", "index path"),
        data_out("report", "result", "report"),
    ),
    (
        ParamSpec(
            "stack",
            "data",
            [SILICON],
            description="layers from the top down: name, thickness (mm; 0 for the substrate, the "
            "last one), conductivity (W/(m K)), expansion (1/K), youngs_modulus (Pa), "
            "poisson_ratio, heat_capacity (ρc, J/(m³ K); for modulated heating), shrinkage "
            "(linear free shrinkage s, eigenstrain −s I; > 0 shrinks; steady only; default 0), "
            "refractive_index (n of a transparent layer; the leading layers, not the substrate) "
            "and thermo_optic (dn/dT, 1/K)",
        ),
        ParamSpec(
            "absorptance",
            "number",
            0.65,
            minimum=0.0,
            maximum=1.0,
            description="share of the heating irradiance the surface absorbs (1 − R)",
        ),
        ParamSpec(
            "spot_power",
            "number",
            0.01,
            unit="W",
            minimum=0.0,
            description="power of a Gaussian heating spot (without a heating input)",
        ),
        ParamSpec(
            "spot_radius",
            "number",
            0.05,
            unit="mm",
            minimum=1e-6,
            description="1/e² radius of the Gaussian heating spot (without a heating input)",
        ),
        ParamSpec(
            "frequency",
            "number",
            0.0,
            unit="Hz",
            minimum=0.0,
            description="modulation of the heating; 0: steady; > 0: amplitudes and phase lags "
            "(every layer needs heat_capacity ρc)",
        ),
        ParamSpec(
            "domain_radius",
            "number",
            0.0,
            unit="mm",
            minimum=0.0,
            description="radius and depth of the computed domain (heat sink there); 0: 100 × the "
            "spot",
        ),
        ParamSpec(
            "defects",
            "data",
            [],
            description="voids: [{depth, height, radius} in mm, optional filling conductivity "
            "W/(m K) and heat_capacity J/(m³ K)] – one cylinder on the axis below the spot "
            "(depth: of its top below the surface; conductivity 0: empty); empty: none",
        ),
        ParamSpec("order", "integer", 3, minimum=1, maximum=8, description="polynomial order"),
        ParamSpec(
            "cells_per_spot",
            "integer",
            12,
            minimum=2,
            maximum=200,
            description="cells across the heated spot (the mesh grows outside)",
        ),
        ParamSpec(
            "points",
            "integer",
            101,
            minimum=3,
            maximum=2001,
            description="grid of the outputs without a heating input (points per edge)",
        ),
        ParamSpec(
            "size",
            "number",
            0.0,
            unit="mm",
            minimum=0.0,
            description="edge of the output grid without a heating input; 0: 6 × the spot radius",
        ),
    ),
    description="Thermoelastic deformation of a laser-heated sample (hp-FEM, axisymmetric, "
    "steady or modulated; layers may shrink)",
)


def _first(values: Any) -> Any:
    if isinstance(values, list):
        return values[0] if values else None
    return values


def _layers(node: Node) -> list[ad.Layer]:
    raw = node.params.get("stack") or [SILICON]
    if isinstance(raw, str):
        raw = json.loads(raw)
    try:
        layers = [ad.Layer.of(dict(d)) for d in raw]
    except (KeyError, TypeError, ValueError) as e:
        raise ExecutionError("exec.param", f"stack: {e}", node.id) from e
    if not layers or layers[-1].thickness_mm != 0:
        raise ExecutionError(
            "exec.param", "stack: the last layer is the substrate (thickness 0)", node.id
        )
    if any(layer.thickness_mm < 0 for layer in layers):
        raise ExecutionError("exec.param", "stack: a negative thickness", node.id)
    try:
        ad.transparent_layers(layers)
    except ValueError as e:
        raise ExecutionError("exec.param", f"stack: {e}", node.id) from e
    return layers


def _void(node: Node) -> ad.Defect | None:
    raw = node.params.get("defects") or []
    if isinstance(raw, str):
        raw = json.loads(raw) if raw.strip() else []
    if isinstance(raw, dict):
        raw = [raw]
    if not raw:
        return None
    if len(raw) > 1:
        raise ExecutionError(
            "exec.param", "defects: the axisymmetric model takes one void (on the axis)", node.id
        )
    try:
        return ad.Defect.of(dict(raw[0]))
    except (KeyError, TypeError, ValueError) as e:
        raise ExecutionError("exec.param", f"defects: {e}", node.id) from e


def _hash(node: Node, params: dict[str, Any], heating: Any) -> Any:
    """A hash of the parameters and the heating image (checked to be an Image)."""
    h = hashlib.sha1(json.dumps(params, sort_keys=True, default=str).encode())
    if heating is not None:
        if not isinstance(heating, Image):
            raise ExecutionError(
                "exec.input", "heating: the irradiance image of a detector", node.id
            )
        h.update(np.ascontiguousarray(heating.values, dtype=float).tobytes())
        h.update(json.dumps(list(heating.extent)).encode())
    return h


def _heating(params: dict[str, Any], heating: Image | None, size_default: float) -> tuple[Any, ...]:
    """(r mm, irradiance W/mm², spot mm or None, centre, u, v, extent, reach mm) of the heating:
    the radial profile of the image on its grid, or a Gaussian spot on a grid of `points` over
    `size` (0: `size_default`, or 0 there too: 6 × the spot radius)."""
    if heating is not None:
        r_mm, irradiance, centre = ad.radial_profile(heating.values, heating.extent)
        ny, nx = heating.values.shape
        u0, u1, v0, v1 = heating.extent
        u = u0 + (np.arange(nx) + 0.5) * (u1 - u0) / nx
        v = v0 + (np.arange(ny) + 0.5) * (v1 - v0) / ny
        reach = max(
            abs(u0 - centre[0]), abs(u1 - centre[0]), abs(v0 - centre[1]), abs(v1 - centre[1])
        )
        return r_mm, irradiance, None, centre, u, v, tuple(heating.extent), reach
    radius = float(params.get("spot_radius", 0.05))
    power = float(params.get("spot_power", 0.01))
    r_mm = np.linspace(0.0, 3.0 * radius, 301)
    irradiance = ad.gaussian(power, radius, r_mm)
    size = float(params.get("size", 0.0) or 0.0) or size_default or 6.0 * radius
    n = int(params.get("points", 101))
    u = (np.arange(n) + 0.5) * size / n - size / 2
    extent = (-size / 2, size / 2, -size / 2, size / 2)
    return r_mm, irradiance, 1.5 * radius, (0.0, 0.0), u, u, extent, size / 2


def _r99(r_mm: Any, irradiance: Any) -> float:
    """The radius that holds 99.9 % of the power (the last radius without any)."""
    ring = irradiance * np.gradient(r_mm) * r_mm
    cum = np.cumsum(ring)
    at = int(np.searchsorted(cum, 0.999 * cum[-1])) if cum[-1] > 0 else len(r_mm) - 1
    return float(r_mm[min(at, len(r_mm) - 1)])


def _computed(ctx: Context, node: Node, heating: Any, shrinkage: Any = None) -> dict[str, Any]:
    """The solution and the output grid, computed once per parameters and inputs."""
    params = dict(node.params)
    frequency = float(params.get("frequency", 0.0) or 0.0)
    if frequency > 0 and not ad.modulated_available():
        raise ExecutionError(
            "exec.no_solver",
            "modulated heating needs hp-FEM with the time-harmonic heat conduction (0.8)",
            node.id,
        )
    if not ad.available():
        raise ExecutionError(
            "exec.no_solver",
            "hpfem.thermoelastic needs hp-FEM with the boundary heat flux and the axisymmetric "
            "heat conduction (0.7)",
            node.id,
        )
    layers = _layers(node)
    void = _void(node)
    if frequency > 0 and any(layer.heat_capacity <= 0 for layer in layers):
        raise ExecutionError(
            "exec.param",
            "stack: modulated heating needs heat_capacity (ρc) for every layer",
            node.id,
        )
    if frequency > 0 and any(layer.shrinkage for layer in layers):
        raise ExecutionError(
            "exec.param", "stack: shrinkage is static: give it with steady heating", node.id
        )
    absorptance = float(params.get("absorptance", 0.65))
    h = _hash(node, params, heating)
    if shrinkage is not None:
        shrinkage = _shrinkage_image(node, shrinkage, "the top layer's", frequency)
        h.update(b"shrinkage")
        h.update(np.ascontiguousarray(shrinkage.values, dtype=float).tobytes())
        h.update(json.dumps(list(shrinkage.extent)).encode())
    key = h.hexdigest()
    memo = ctx.shared.setdefault("hpfem_thermoelastic", {})
    if key in memo:
        return memo[key]  # type: ignore[no-any-return]
    r_mm, irradiance, spot, centre, u, v, extent, reach = _heating(params, heating, 0.0)
    domain = float(params.get("domain_radius", 0.0) or 0.0)
    if domain <= 0:
        r99 = _r99(r_mm, irradiance)
        domain = 100.0 * max(r99, 1e-6)
        if frequency > 0:  # the thermal wave has died out 10 diffusion lengths beyond the spot
            mu = max(layer.diffusion_length_mm(frequency) for layer in layers)
            domain = min(domain, max(r99, 1e-6) + 10 * mu)
    domain = max(domain, 1.5 * math.sqrt(2) * reach)
    if void is not None:  # the void well inside the domain
        domain = max(domain, 3 * (void.depth_mm + void.height_mm), 3 * void.radius_mm)
    top_shrinkage = None
    if shrinkage is not None:
        try:
            top_shrinkage = ad.ring_mean(shrinkage.values, shrinkage.extent, centre)
        except ValueError as e:
            raise ExecutionError("exec.input", f"shrinkage: {e}", node.id) from e
    ctx.report(0.1, f"{node.name or node.id}: hp-FEM, domain {domain:.3g} mm")
    try:
        sol = ad.solve(
            layers,
            r_mm,
            irradiance,
            absorptance,
            domain,
            order=int(params.get("order", 3)),
            cells_per_spot=int(params.get("cells_per_spot", 12)),
            spot_mm=spot,
            frequency_hz=frequency,
            void=void,
            top_shrinkage=top_shrinkage,
        )
    except (ValueError, RuntimeError) as e:
        raise ExecutionError("exec.solver", f"hp-FEM: {e}", node.id) from e
    out = {"solution": sol, "u": u, "v": v, "extent": tuple(extent), "centre": centre}
    memo[key] = out
    return out


def _phase_view(sol: ad.Solution, c: dict[str, Any], phase: Any, what: str) -> View:
    """The phase lag of a modulated response on the output grid (zero for steady heating)."""
    u, v, extent, centre = c["u"], c["v"], c["extent"], c["centre"]
    values = (
        ad.on_grid(sol.r_mm, phase, u, v, centre)
        if phase is not None
        else np.zeros((len(v), len(u)))
    )
    title = (
        f"phase lag of the {what} at {sol.frequency_hz:.4g} Hz"
        if sol.frequency_hz > 0
        else f"phase of the {what}: 0 (steady heating)"
    )
    return View(
        "image", title, image=Image(values, extent), x_label="x (mm)", y_label="y (mm)", unit="°"
    )


def _rows(table: Any) -> list[FloatArray]:
    """The rows of a 2D array as 1D float arrays (typed for every numpy version)."""
    a = np.asarray(table, dtype=float)
    return [np.asarray(a[k], dtype=float) for k in range(a.shape[0])]


def thermoelastic(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> Any:
    c = _computed(ctx, node, _first(inputs.get("heating")), _first(inputs.get("shrinkage")))
    sol: ad.Solution = c["solution"]
    u, v, extent, centre = c["u"], c["v"], c["extent"], c["centre"]
    if socket == "height":
        heights = ad.on_grid(sol.r_mm, sol.uz_mm, u, v, centre)
        return HeightMap(
            heights,
            extent,
            note=f"thermoelastic: centre {sol.uz_mm[0] * 1e6:.3g} nm, "
            f"absorbed {sol.absorbed_w * 1e3:.3g} mW",
        )
    if socket == "temperature_map":
        what = " (amplitude)" if sol.frequency_hz > 0 else ""
        return TemperatureMap(
            ad.on_grid(sol.r_mm, sol.temperature_k, u, v, centre),
            extent,
            note=f"thermoelastic: temperature rise{what}, peak {sol.temperature_k.max():.3g} K",
        )
    if socket == "temperature":
        values = ad.on_grid(sol.r_mm, sol.temperature_k, u, v, centre)
        return View(
            "image",
            f"temperature rise (peak {sol.temperature_k.max():.3g} K)",
            image=Image(values, extent),
            x_label="x (mm)",
            y_label="y (mm)",
            unit="K",
        )
    modulated = sol.uz_phase_deg is not None and sol.temperature_phase_deg is not None
    names = [layer.name or f"layer {k + 1}" for k, layer in enumerate(_layers(node))]

    def phase_view(phase: Any, what: str) -> View:
        return _phase_view(sol, c, phase, what)

    if socket == "height_phase":
        return phase_view(sol.uz_phase_deg, "displacement")
    if socket == "temperature_phase":
        return phase_view(sol.temperature_phase_deg, "temperature")
    if socket == "interfaces":
        return [
            HeightMap(
                ad.on_grid(sol.r_mm, row, u, v, centre),
                extent,
                note=f"interface {k + 1}: top of {names[k]}, centre {row[0] * 1e6:.3g} nm",
            )
            for k, row in enumerate(_rows(sol.interfaces_mm))
        ]
    if socket == "interfaces_phase":
        phases = sol.interfaces_phase_deg
        return [
            phase_view(None if phases is None else phases[k], f"top of {names[k]}")
            for k in range(len(names))
        ]
    if socket == "optical_path":
        if sol.optical_path_mm is None:
            return HeightMap(
                np.zeros((len(v), len(u))), extent, note="no transparent layer: Δ(OPL) = 0"
            )
        return HeightMap(
            ad.on_grid(sol.r_mm, sol.optical_path_mm, u, v, centre),
            extent,
            note=f"Δ(OPL) single pass through the transparent layers, centre "
            f"{sol.optical_path_mm[0] * 1e6:.3g} nm",
        )
    if socket == "optical_path_phase":
        return phase_view(sol.optical_path_phase_deg, "optical path")
    if socket == "index_path":
        if sol.index_path_mm is None:
            return HeightMap(
                np.zeros((len(v), len(u))), extent, note="no transparent layer: index path 0"
            )
        return HeightMap(
            ad.on_grid(sol.r_mm, sol.index_path_mm, u, v, centre),
            extent,
            note=f"single-pass path by the change of the index, centre "
            f"{sol.index_path_mm[0] * 1e6:.3g} nm",
        )
    if socket == "profile":
        reach = float(np.hypot(extent[1] - extent[0], extent[3] - extent[2]) / 2)
        keep = sol.r_mm <= reach
        r = [float(x) for x in sol.r_mm[keep]]
        curves = [
            Curve("u_z (nm)", r, [float(x) * 1e6 for x in sol.uz_mm[keep]]),
            Curve("ΔT (K)", r, [float(x) for x in sol.temperature_k[keep]]),
        ]
        if sol.optical_path_mm is not None:
            curves.append(
                Curve("Δ(OPL) (nm)", r, [float(x) * 1e6 for x in sol.optical_path_mm[keep]])
            )
        if sol.uz_phase_deg is not None and sol.temperature_phase_deg is not None:
            curves += [
                Curve("phase u_z (°)", r, [float(x) for x in sol.uz_phase_deg[keep]]),
                Curve("phase ΔT (°)", r, [float(x) for x in sol.temperature_phase_deg[keep]]),
            ]
        title = "surface over the radius" + (
            f" (amplitudes at {sol.frequency_hz:.4g} Hz)" if modulated else ""
        )
        return View("curves", title, curves=curves, x_label="r (mm)")
    if socket == "report":
        return {
            "absorbed_power_w": sol.absorbed_w,
            "peak_temperature_k": float(sol.temperature_k.max()),
            "centre_displacement_nm": float(sol.uz_mm[0] * 1e6),
            "domain_radius_mm": sol.domain_radius_mm,
            "dofs": sol.dofs,
            "frequency_hz": sol.frequency_hz,
            "diffusion_length_mm": {
                layer.name or f"layer {k + 1}": layer.diffusion_length_mm(sol.frequency_hz)
                for k, layer in enumerate(_layers(node))
            },
            "void": dict(_void(node).__dict__) if _void(node) is not None else None,
            "centre_phase_deg": (
                float(sol.uz_phase_deg[0]) if sol.uz_phase_deg is not None else 0.0
            ),
            "interfaces_centre_nm": [float(row[0] * 1e6) for row in sol.interfaces_mm],
            "optical_path_centre_nm": (
                float(sol.optical_path_mm[0] * 1e6) if sol.optical_path_mm is not None else None
            ),
            "index_path_centre_nm": (
                float(sol.index_path_mm[0] * 1e6) if sol.index_path_mm is not None else None
            ),
        }
    raise ExecutionError("exec.socket_unknown", f"no output {socket!r}", node.id)


thermoelastic.representations = frozenset()  # type: ignore[attr-defined]

#: a glass part (typical values of a borosilicate crown glass; no reference values)
GLASS_PART = {
    "name": "part",
    "radius": 0.5,
    "height": 0.3,
    "conductivity": 1.1,
    "expansion": 7.1e-6,
    "youngs_modulus": 82e9,
    "poisson_ratio": 0.21,
    "heat_capacity": 2.15e6,
}
#: an epoxy adhesive layer (typical values); radius 0: the part's
EPOXY_LAYER = {
    "name": "adhesive",
    "thickness": 0.01,
    "radius": 0.0,
    "conductivity": 0.2,
    "expansion": 60e-6,
    "youngs_modulus": 3e9,
    "poisson_ratio": 0.35,
    "heat_capacity": 1.8e6,
    "shrinkage": 0.0,
}
_MATERIAL = (
    "conductivity (W/(m K)), expansion (1/K), youngs_modulus (Pa), poisson_ratio, heat_capacity "
    "(ρc, J/(m³ K); for modulated heating), shrinkage (linear free shrinkage s; > 0 shrinks; "
    "steady only; default 0)"
)

BONDED_TYPE = NodeType(
    "hpfem.bonded_part",
    Category.DATA,
    (
        data_in("heating", "result", "heating"),
        data_in("shrinkage", "result", "shrinkage"),
        data_out("height", "height_map", "height"),
        data_out("residual", "height_map", "residual"),
        data_out("motion", "result", "motion"),
        data_out("temperature", "result", "temperature"),
        data_out("temperature_map", "temperature_map", "temperature map"),
        data_out("profile", "result", "profile"),
        data_out("height_phase", "result", "height phase"),
        data_out("report", "result", "report"),
    ),
    (
        ParamSpec(
            "part",
            "data",
            GLASS_PART,
            description="the cylindrical part on top: radius (mm), height (mm), " + _MATERIAL,
        ),
        ParamSpec(
            "adhesive",
            "data",
            EPOXY_LAYER,
            description="the adhesive layer under the part: thickness (mm; 0: the part sits on "
            "the substrate), radius (mm; 0: the part's), " + _MATERIAL,
        ),
        ParamSpec(
            "substrate",
            "data",
            SILICON,
            description="the substrate, a half space to the depth of the domain: " + _MATERIAL,
        ),
        ParamSpec(
            "absorptance",
            "number",
            0.65,
            minimum=0.0,
            maximum=1.0,
            description="share of the heating irradiance the part's top absorbs (1 − R); light "
            "beside the part is not absorbed",
        ),
        ParamSpec(
            "spot_power",
            "number",
            0.01,
            unit="W",
            minimum=0.0,
            description="power of a Gaussian heating spot on the part's axis (without a heating "
            "input); 0: no heating",
        ),
        ParamSpec(
            "spot_radius",
            "number",
            0.05,
            unit="mm",
            minimum=1e-6,
            description="1/e² radius of the Gaussian heating spot (without a heating input)",
        ),
        ParamSpec(
            "frequency",
            "number",
            0.0,
            unit="Hz",
            minimum=0.0,
            description="modulation of the heating; 0: steady; > 0: amplitudes and phase lags "
            "(needs heat_capacity ρc everywhere; no shrinkage, no temperature_change)",
        ),
        ParamSpec(
            "temperature_change",
            "number",
            0.0,
            unit="K",
            description="uniform temperature change of the whole assembly against its "
            "stress-free state (e.g. < 0: cooled down from the curing temperature); steady only",
        ),
        ParamSpec(
            "support",
            "choice",
            "sliding",
            options=("sliding", "clamped"),
            description="bottom of the computed substrate block: sliding (u_z = 0; a substrate "
            "of one material expands freely like a half space) or clamped",
        ),
        ParamSpec(
            "domain_radius",
            "number",
            0.0,
            unit="mm",
            minimum=0.0,
            description="radius and depth of the computed domain (heat sink there); 0: 20 × the "
            "part (or the adhesive) and 100 × the spot",
        ),
        ParamSpec("order", "integer", 3, minimum=1, maximum=8, description="polynomial order"),
        ParamSpec(
            "cells_per_spot",
            "integer",
            12,
            minimum=2,
            maximum=200,
            description="cells across the heated spot and across the part's top (the mesh "
            "grows away from them and is graded towards the edges and interfaces)",
        ),
        ParamSpec(
            "points",
            "integer",
            101,
            minimum=3,
            maximum=2001,
            description="grid of the outputs without a heating input (points per edge)",
        ),
        ParamSpec(
            "size",
            "number",
            0.0,
            unit="mm",
            minimum=0.0,
            description="edge of the output grid without a heating input; 0: 1.25 × the "
            "diameter of the part (or the adhesive)",
        ),
    ),
    description="Bonded part on an adhesive layer: stroke and deformation of its top under "
    "heating, adhesive shrinkage or a uniform temperature change (hp-FEM, axisymmetric)",
)


def _data(node: Node, name: str, default: dict[str, Any]) -> dict[str, Any]:
    raw = node.params.get(name)
    if raw is None or raw == "":
        return dict(default)
    if isinstance(raw, str):
        raw = json.loads(raw)
    if not isinstance(raw, dict):
        raise ExecutionError("exec.param", f"{name}: a dictionary of values", node.id)
    return dict(raw)


def _shrinkage_image(node: Node, shrinkage: Any, which: str, frequency: float) -> Image:
    """The input `shrinkage` checked: an image of the dimensionless shrinkage s (no unit or
    "1" – an image in electrons, digital numbers or another unit is refused), steady heating."""
    if not isinstance(shrinkage, Image):
        raise ExecutionError("exec.input", f"shrinkage: an image of {which} shrinkage s", node.id)
    unit = getattr(shrinkage, "unit", "") or ""
    if unit not in ("", "1"):
        raise ExecutionError(
            "exec.input",
            f"shrinkage: the image holds {unit}, not a dimensionless shrinkage s",
            node.id,
        )
    if frequency > 0:
        raise ExecutionError(
            "exec.input", "shrinkage is static: give it with steady heating", node.id
        )
    return shrinkage


def _bonded(node: Node) -> tuple[list[ad.Layer], list[float]]:
    """The layers from the top down (part, adhesive unless 0 thick, substrate) and their radii
    (mm; the substrate inf)."""
    part = _data(node, "part", GLASS_PART)
    glue = _data(node, "adhesive", EPOXY_LAYER)
    sub = _data(node, "substrate", SILICON)
    try:
        radius, height = float(part["radius"]), float(part["height"])
        thickness = float(glue.get("thickness", 0.0) or 0.0)
        glue_radius = float(glue.get("radius", 0.0) or 0.0) or radius
        layers = [ad.Layer.of(dict(part, thickness=height))]
        radii = [radius]
        if thickness > 0:
            layers.append(ad.Layer.of(dict(glue, thickness=thickness)))
            radii.append(glue_radius)
        layers.append(ad.Layer.of(dict(sub, thickness=0.0)))
    except (KeyError, TypeError, ValueError) as e:
        raise ExecutionError("exec.param", f"bonded part: {e}", node.id) from e
    if not (radius > 0 and height > 0):
        raise ExecutionError("exec.param", "part: radius and height > 0 (mm)", node.id)
    if thickness < 0 or glue_radius < 0:
        raise ExecutionError("exec.param", "adhesive: thickness and radius ≥ 0 (mm)", node.id)
    if any(layer.refractive_index for layer in layers):
        raise ExecutionError(
            "exec.param", "bonded part: no transparent layers (refractive_index)", node.id
        )
    return layers, [*radii, math.inf]


def _bonded_computed(
    ctx: Context, node: Node, heating: Any, shrinkage: Any = None
) -> dict[str, Any]:
    """The solution and the output grid of the bonded part, computed once per parameters and
    inputs."""
    params = dict(node.params)
    frequency = float(params.get("frequency", 0.0) or 0.0)
    if not ad.available() or (frequency > 0 and not ad.modulated_available()):
        raise ExecutionError(
            "exec.no_solver",
            "hpfem.bonded_part needs hp-FEM with the boundary heat flux and the axisymmetric heat "
            "conduction (0.7; 0.8 for modulated heating)",
            node.id,
        )
    layers, radii = _bonded(node)
    change = float(params.get("temperature_change", 0.0) or 0.0)
    if frequency > 0 and (change or any(layer.shrinkage for layer in layers)):
        raise ExecutionError(
            "exec.param",
            "shrinkage and temperature_change are static: give them with steady heating",
            node.id,
        )
    if frequency > 0 and any(layer.heat_capacity <= 0 for layer in layers):
        raise ExecutionError(
            "exec.param", "modulated heating needs heat_capacity (ρc) everywhere", node.id
        )
    support = str(params.get("support", "sliding") or "sliding")
    if support not in ("sliding", "clamped"):
        raise ExecutionError("exec.param", f"support: {support!r}", node.id)
    h = _hash(node, params, heating)
    if shrinkage is not None:
        shrinkage = _shrinkage_image(node, shrinkage, "the adhesive's", frequency)
        if len(layers) < 3:
            raise ExecutionError(
                "exec.input",
                "shrinkage: the profile is the adhesive's – give it a thickness",
                node.id,
            )
        h.update(b"shrinkage")
        h.update(np.ascontiguousarray(shrinkage.values, dtype=float).tobytes())
        h.update(json.dumps(list(shrinkage.extent)).encode())
    key = h.hexdigest()
    memo = ctx.shared.setdefault("hpfem_bonded_part", {})
    if key in memo:
        return memo[key]  # type: ignore[no-any-return]
    outer = max(x for x in radii if math.isfinite(x))
    stack = sum(layer.thickness_mm for layer in layers)
    r_mm, irradiance, spot, centre, u, v, extent, reach = _heating(params, heating, 2.5 * outer)
    domain = float(params.get("domain_radius", 0.0) or 0.0)
    if domain <= 0:
        r99 = _r99(r_mm, irradiance) if float(np.max(irradiance)) > 0 else 0.0
        domain = max(100.0 * r99, 20.0 * outer)
        if frequency > 0:  # the thermal wave has died out 10 diffusion lengths beyond the spot
            mu = max(layer.diffusion_length_mm(frequency) for layer in layers)
            domain = min(domain, max(r99, outer) + 10 * mu)
    domain = max(domain, 1.5 * math.sqrt(2) * reach, 3 * outer, 3 * stack)
    glue_shrinkage = None
    if shrinkage is not None:  # about the part's axis (the centre of the output grid)
        try:
            glue_shrinkage = ad.ring_mean(shrinkage.values, shrinkage.extent, centre)
        except ValueError as e:
            raise ExecutionError("exec.input", f"shrinkage: {e}", node.id) from e
    ctx.report(0.1, f"{node.name or node.id}: hp-FEM, domain {domain:.3g} mm")
    try:
        sol = ad.solve(
            layers,
            r_mm,
            irradiance,
            float(params.get("absorptance", 0.65)),
            domain,
            order=int(params.get("order", 3)),
            cells_per_spot=int(params.get("cells_per_spot", 12)),
            spot_mm=spot,
            frequency_hz=frequency,
            radii=radii,
            temperature_change_k=change,
            sliding_bottom=support == "sliding",
            top_shrinkage=glue_shrinkage,
            shrinkage_layer=1,
        )
    except (ValueError, RuntimeError) as e:
        raise ExecutionError("exec.solver", f"hp-FEM: {e}", node.id) from e
    out = {"solution": sol, "u": u, "v": v, "extent": tuple(extent), "centre": centre}
    memo[key] = out
    return out


def _complex(amplitude: float, phase_deg: float | None) -> complex:
    return complex(amplitude * np.exp(1j * math.radians(phase_deg or 0.0)))


def bonded_part(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> Any:
    c = _bonded_computed(ctx, node, _first(inputs.get("heating")), _first(inputs.get("shrinkage")))
    sol: ad.Solution = c["solution"]
    u, v, extent, centre = c["u"], c["v"], c["extent"], c["centre"]
    modulated = sol.frequency_hz > 0
    what = " (amplitude)" if modulated else ""
    if socket == "height":
        return HeightMap(
            ad.on_grid(sol.r_mm, sol.uz_mm, u, v, centre),
            extent,
            note=f"bonded part: stroke {sol.stroke_mm * 1e6:.3g} nm{what}, "
            f"absorbed {sol.absorbed_w * 1e3:.3g} mW",
        )
    if socket == "residual":
        assert sol.residual_mm is not None
        return HeightMap(
            ad.on_grid(sol.r_mm, sol.residual_mm, u, v, centre),
            extent,
            note=f"part's top less its stroke{what}: RMS {sol.residual_rms_mm * 1e6:.3g} nm "
            "(NaN beside the part)",
        )
    if socket == "temperature_map":
        return TemperatureMap(
            ad.on_grid(sol.r_mm, sol.temperature_k, u, v, centre),
            extent,
            note=f"bonded part: temperature rise{what}, peak {sol.temperature_k.max():.3g} K",
        )
    if socket == "temperature":
        return View(
            "image",
            f"temperature rise (peak {sol.temperature_k.max():.3g} K)",
            image=Image(ad.on_grid(sol.r_mm, sol.temperature_k, u, v, centre), extent),
            x_label="x (mm)",
            y_label="y (mm)",
            unit="K",
        )
    if socket == "height_phase":
        return _phase_view(sol, c, sol.uz_phase_deg, "displacement")
    if socket == "motion":
        stroke = _complex(sol.stroke_mm, sol.stroke_phase_deg)
        phases = sol.interfaces_phase_deg
        edge = _complex(
            float(sol.interfaces_mm[-1][-1]), None if phases is None else float(phases[-1][-1])
        )
        over = stroke - edge
        return {
            "stroke_nm": sol.stroke_mm * 1e6,
            "stroke_phase_deg": sol.stroke_phase_deg or 0.0,
            "residual_rms_nm": sol.residual_rms_mm * 1e6,
            "residual_peak_nm": sol.residual_peak_mm * 1e6,
            "tilt_rad": [0.0, 0.0],
            "substrate_edge_nm": abs(edge) * 1e6 if modulated else edge.real * 1e6,
            "stroke_over_substrate_nm": abs(over) * 1e6 if modulated else over.real * 1e6,
            "part_radius_mm": sol.top_radius_mm,
            "frequency_hz": sol.frequency_hz,
        }
    if socket == "profile":
        reach = float(np.hypot(extent[1] - extent[0], extent[3] - extent[2]) / 2)
        keep = sol.r_mm <= reach
        r = [float(x) for x in sol.r_mm[keep]]
        assert sol.residual_mm is not None
        top = keep & np.isfinite(sol.residual_mm)
        curves = [
            Curve("u_z (nm)", r, [float(x) * 1e6 for x in sol.uz_mm[keep]]),
            Curve("ΔT (K)", r, [float(x) for x in sol.temperature_k[keep]]),
            Curve(
                "residual on the top (nm)",
                [float(x) for x in sol.r_mm[top]],
                [float(x) * 1e6 for x in sol.residual_mm[top]],
            ),
        ]
        if sol.uz_phase_deg is not None:
            curves.append(Curve("phase u_z (°)", r, [float(x) for x in sol.uz_phase_deg[keep]]))
        title = "surface seen from above over the radius" + (
            f" (amplitudes at {sol.frequency_hz:.4g} Hz)" if modulated else ""
        )
        return View("curves", title, curves=curves, x_label="r (mm)")
    if socket == "report":
        layers, radii = _bonded(node)
        return {
            "absorbed_power_w": sol.absorbed_w,
            "peak_temperature_k": float(sol.temperature_k.max()),
            "stroke_nm": sol.stroke_mm * 1e6,
            "residual_rms_nm": sol.residual_rms_mm * 1e6,
            "layers": [
                {
                    "name": layer.name,
                    "thickness_mm": layer.thickness_mm,
                    "radius_mm": radius if math.isfinite(radius) else None,
                }
                for layer, radius in zip(layers, radii, strict=True)
            ],
            "temperature_change_k": float(node.params.get("temperature_change", 0.0) or 0.0),
            "support": str(node.params.get("support", "sliding") or "sliding"),
            "domain_radius_mm": sol.domain_radius_mm,
            "dofs": sol.dofs,
            "frequency_hz": sol.frequency_hz,
            "diffusion_length_mm": {
                layer.name or f"layer {k + 1}": layer.diffusion_length_mm(sol.frequency_hz)
                for k, layer in enumerate(layers)
            },
        }
    raise ExecutionError("exec.socket_unknown", f"no output {socket!r}", node.id)


bonded_part.representations = frozenset()  # type: ignore[attr-defined]

EVALUATORS: dict[str, Evaluator] = {
    "hpfem.thermoelastic": thermoelastic,
    "hpfem.bonded_part": bonded_part,
}


def register(registry: NodeTypeRegistry) -> dict[str, Evaluator]:
    registry.add(TYPE)
    registry.add(BONDED_TYPE)
    return dict(EVALUATORS)
