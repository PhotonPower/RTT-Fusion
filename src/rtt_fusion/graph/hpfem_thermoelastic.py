"""Block `hpfem.thermoelastic`: the thermoelastic deformation of a sample heated by a laser
(concept #165, stage TM1 – steady, axisymmetric, a stack of layers; the Linnik micro-dilatometer).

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

Modulated heating (`frequency` > 0), defects and 3D come with the stages TM2/TM3.
"""

from __future__ import annotations

import hashlib
import json
import math
from typing import Any

import numpy as np

from rtt_fusion.adapters import hpfem_thermoelastic as ad
from rtt_fusion.graph.display import Curve, View
from rtt_fusion.graph.execute import Context, Evaluator, ExecutionError
from rtt_fusion.graph.heightmap import HeightMap
from rtt_fusion.graph.imaging import Image
from rtt_fusion.graph.model import Category, Node, NodeType, ParamSpec, data_in, data_out
from rtt_fusion.graph.registry import NodeTypeRegistry

#: silicon at room temperature (κ, α, E, ν): a substrate that reaches to the depth of the domain
SILICON = {
    "name": "Si",
    "thickness": 0.0,
    "conductivity": 148.0,
    "expansion": 2.6e-6,
    "youngs_modulus": 130e9,
    "poisson_ratio": 0.28,
}

TYPE = NodeType(
    "hpfem.thermoelastic",
    Category.DATA,
    (
        data_in("heating", "result", "heating"),
        data_out("height", "height_map", "height"),
        data_out("temperature", "result", "temperature"),
        data_out("profile", "result", "profile"),
        data_out("report", "result", "report"),
    ),
    (
        ParamSpec(
            "stack",
            "data",
            [SILICON],
            description="layers from the top down: name, thickness (mm; 0 for the substrate, the "
            "last one), conductivity (W/(m K)), expansion (1/K), youngs_modulus (Pa), "
            "poisson_ratio",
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
            description="modulation of the heating; 0: steady (stage TM1 – modulated with TM2)",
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
    "steady)",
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
    return layers


def _computed(ctx: Context, node: Node, heating: Any) -> dict[str, Any]:
    """The solution and the output grid, computed once per parameters and heating."""
    params = dict(node.params)
    if float(params.get("frequency", 0.0) or 0.0) > 0:
        raise ExecutionError(
            "exec.param",
            "frequency: modulated heating comes with stage TM2; 0 computes the steady state",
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
    absorptance = float(params.get("absorptance", 0.65))
    h = hashlib.sha1(json.dumps(params, sort_keys=True, default=str).encode())
    if heating is not None:
        if not isinstance(heating, Image):
            raise ExecutionError(
                "exec.input", "heating: the irradiance image of a detector", node.id
            )
        h.update(np.ascontiguousarray(heating.values, dtype=float).tobytes())
        h.update(json.dumps(list(heating.extent)).encode())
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
        r99 = float(r_mm[min(int(np.searchsorted(cum, 0.999 * cum[-1])), len(r_mm) - 1)])
        domain = 100.0 * max(r99, 1e-6)
    domain = max(domain, 1.5 * math.sqrt(2) * reach)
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
        )
    except (ValueError, RuntimeError) as e:
        raise ExecutionError("exec.solver", f"hp-FEM: {e}", node.id) from e
    out = {"solution": sol, "u": u, "v": v, "extent": tuple(extent), "centre": centre}
    memo[key] = out
    return out


def thermoelastic(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> Any:
    c = _computed(ctx, node, _first(inputs.get("heating")))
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
    if socket == "profile":
        reach = float(np.hypot(extent[1] - extent[0], extent[3] - extent[2]) / 2)
        keep = sol.r_mm <= reach
        r = [float(x) for x in sol.r_mm[keep]]
        return View(
            "curves",
            "surface over the radius",
            curves=[
                Curve("u_z (nm)", r, [float(x) * 1e6 for x in sol.uz_mm[keep]]),
                Curve("ΔT (K)", r, [float(x) for x in sol.temperature_k[keep]]),
            ],
            x_label="r (mm)",
        )
    if socket == "report":
        return {
            "absorbed_power_w": sol.absorbed_w,
            "peak_temperature_k": float(sol.temperature_k.max()),
            "centre_displacement_nm": float(sol.uz_mm[0] * 1e6),
            "domain_radius_mm": sol.domain_radius_mm,
            "dofs": sol.dofs,
        }
    raise ExecutionError("exec.socket_unknown", f"no output {socket!r}", node.id)


thermoelastic.representations = frozenset()  # type: ignore[attr-defined]

EVALUATORS: dict[str, Evaluator] = {"hpfem.thermoelastic": thermoelastic}


def register(registry: NodeTypeRegistry) -> dict[str, Evaluator]:
    registry.add(TYPE)
    return dict(EVALUATORS)
