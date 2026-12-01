"""Block `hpfem.thermoelastic`: the thermoelastic deformation of a sample heated by a laser
(concept #165, stages TM1/TM2 – steady or modulated, axisymmetric, a stack of layers; the Linnik
micro-dilatometer).

A data block without light. Input `heating`: the irradiance of the heating laser on the sample
(`imaging.Image`, W/mm²; a detector of the heating path) – without it a Gaussian spot of
`spot_power` and 1/e² radius `spot_radius`. hp-FEM (adapter `adapters.hpfem_thermoelastic`)
solves the heat conduction with the absorbed irradiance as a flux into the body and the
elasticity with the thermal strain, axisymmetric about the spot's centre; out come

- `height`: the surface displacement towards the light as a `HeightMap` (mm) on the grid of the
  heating image (or `points` × `points` over `size`), for the probe of the measuring arm,
- `temperature`: the temperature rise of the surface (a `View`, K),
- `profile`: u_z (nm) and ΔT (K) over the radius (a `View` of curves),
- `report`: absorbed power, peak temperature, centre displacement, domain, DoFs.

Modulated heating (`frequency` > 0, TM2; hp-FEM's time-harmonic heat conduction): the irradiance
is the amplitude of the heating; `height` and `temperature` are amplitudes, `height_phase` and
`temperature_phase` their phase lags (degrees; positive: the response follows the heating later),
`profile` shows them too. Every layer needs its heat capacity `heat_capacity` (ρc); the diffusion
length √(2κ/(ρc ω)) – the depth the signal comes from – is in the report.

A void (`defects`: one cylinder on the axis – depth of its top below the surface, height, radius,
mm) is left out of the mesh: no heat and no stress cross its walls. Off-axis voids and 3D come with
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

- `interfaces`: u_z of every interface as a list of `HeightMap` (mm, towards the light positive),
  from the top down: the top of every layer, the first the surface (= `height`), the last the
  substrate's top,
- `optical_path`: the change of the single-pass optical path through the transparent layers,
  Δ(OPL) = ∫ [(dn/dT) ΔT + n ε_zz] dz over their thickness, as a `HeightMap` (mm; > 0: a longer
  path; ε_zz the total strain along the thickness, thermal and shrinkage) – the path inside the
  layers only: the shift of their top is `height`. Zero without a transparent layer.

With modulated heating both are amplitudes; `interfaces_phase` (a list of `View`) and
`optical_path_phase` (a `View`) give their phase lags like `height_phase`. Where a vertical line
crosses a void they are NaN.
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
        data_out("profile", "result", "profile"),
        data_out("height_phase", "result", "height phase"),
        data_out("temperature_phase", "result", "temperature phase"),
        data_out("interfaces", "result", "interfaces"),
        data_out("interfaces_phase", "result", "interfaces phase"),
        data_out("optical_path", "height_map", "optical path"),
        data_out("optical_path_phase", "result", "optical path phase"),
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
            description="voids: [{depth, height, radius} in mm] – one cylinder on the axis below "
            "the spot (depth: of its top below the surface); empty: none",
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
    h = hashlib.sha1(json.dumps(params, sort_keys=True, default=str).encode())
    if heating is not None:
        if not isinstance(heating, Image):
            raise ExecutionError(
                "exec.input", "heating: the irradiance image of a detector", node.id
            )
        h.update(np.ascontiguousarray(heating.values, dtype=float).tobytes())
        h.update(json.dumps(list(heating.extent)).encode())
    if shrinkage is not None:
        if not isinstance(shrinkage, Image):
            raise ExecutionError(
                "exec.input", "shrinkage: an image of the top layer's shrinkage s", node.id
            )
        if frequency > 0:
            raise ExecutionError(
                "exec.input", "shrinkage is static: give it with steady heating", node.id
            )
        h.update(b"shrinkage")
        h.update(np.ascontiguousarray(shrinkage.values, dtype=float).tobytes())
        h.update(json.dumps(list(shrinkage.extent)).encode())
    key = h.hexdigest()
    memo = ctx.shared.setdefault("hpfem_thermoelastic", {})
    if key in memo:
        return memo[key]  # type: ignore[no-any-return]
    if heating is not None:
        r_mm, irradiance, centre = ad.radial_profile(heating.values, heating.extent)
        spot = None
        ny, nx = heating.values.shape
        u0, u1, v0, v1 = heating.extent
        u = u0 + (np.arange(nx) + 0.5) * (u1 - u0) / nx
        v = v0 + (np.arange(ny) + 0.5) * (v1 - v0) / ny
        extent = heating.extent
        reach = max(
            abs(u0 - centre[0]), abs(u1 - centre[0]), abs(v0 - centre[1]), abs(v1 - centre[1])
        )
    else:
        radius = float(params.get("spot_radius", 0.05))
        power = float(params.get("spot_power", 0.01))
        r_mm = np.linspace(0.0, 3.0 * radius, 301)
        irradiance = ad.gaussian(power, radius, r_mm)
        spot = 1.5 * radius
        centre = (0.0, 0.0)
        size = float(params.get("size", 0.0) or 0.0) or 6.0 * radius
        n = int(params.get("points", 101))
        u = v = (np.arange(n) + 0.5) * size / n - size / 2
        extent = (-size / 2, size / 2, -size / 2, size / 2)
        reach = size / 2
    domain = float(params.get("domain_radius", 0.0) or 0.0)
    if domain <= 0:
        ring = irradiance * np.gradient(r_mm) * r_mm
        cum = np.cumsum(ring)
        at = int(np.searchsorted(cum, 0.999 * cum[-1])) if cum[-1] > 0 else len(r_mm) - 1
        r99 = float(r_mm[min(at, len(r_mm) - 1)])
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
        values = (
            ad.on_grid(sol.r_mm, phase, u, v, centre)
            if phase is not None
            else np.zeros((len(v), len(u)))
        )
        title = (
            f"phase lag of the {what} at {sol.frequency_hz:.4g} Hz"
            if modulated
            else f"phase of the {what}: 0 (steady heating)"
        )
        return View(
            "image",
            title,
            image=Image(values, extent),
            x_label="x (mm)",
            y_label="y (mm)",
            unit="°",
        )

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
        }
    raise ExecutionError("exec.socket_unknown", f"no output {socket!r}", node.id)


thermoelastic.representations = frozenset()  # type: ignore[attr-defined]

EVALUATORS: dict[str, Evaluator] = {"hpfem.thermoelastic": thermoelastic}


def register(registry: NodeTypeRegistry) -> dict[str, Evaluator]:
    registry.add(TYPE)
    return dict(EVALUATORS)
