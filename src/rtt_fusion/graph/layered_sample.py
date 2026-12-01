"""A layered sample in the measuring arm (#175 L2): transparent layers on a substrate.

The sample is one Raytatouille `lens` element whose surfaces are the interfaces from the top
down – the top of the first layer, the interfaces between layers, the substrate's top (and, if
wanted, a bottom) – and whose materials are the layers and the substrate (`CONST:n`, a catalogue
glass, `CONST:n,k` for a metal). Imported it is one `rtt.section` block. The reflections are the
system's explicit paths, coherent with each other (one source, field point and wavelength):

- the top reflection: `{S1 reflect}`,
- the round trip through the layer: `{S1 refract, S2 reflect, S1 refract}`;

with the default `fresnel` interaction Raytatouille weights them with the Fresnel reflectances
and transmittances of the indices. Multiple reflections inside the layer enter only as further
paths of the system (`{S1 refract, S2 reflect, S1 reflect, S2 reflect, S1 refract}`); without
them they are neglected – the next round trip carries R_top·R_bottom of the first (0.04·R_bottom
for n = 1.5). A layer whose optical thickness n·d lies well above the coherence length gives two
separate correlograms in white light, n_g·d apart in the scan (docs/testfaelle.md, L2a–L2e).

Inputs of the block (`registry`, docs/konventionen.md):

- `interfaces` (data type `height_maps`, `hpfem.thermoelastic.interfaces`): a list of height maps
  from the top down, map k laid onto the block's surface k (in the order of the model tree) as a
  `grid_sag` term like the height of #173 (`surface_height`): heights towards the light, sag −h;
  the local z of the surfaces points along the incident light (into the sample). Fewer maps than
  surfaces: the others stay (the substrate's bottom); more: refused. A list rather than a
  parameter naming one surface per map input, so the thermoelastic block's output fits directly.
- `index_path` (`height_map`, `hpfem.thermoelastic.index_path`): the change of the single-pass
  optical path through the transparent layers by the change of their index, Δ_n = ∫ (dn/dT) ΔT dz
  (mm, > 0 a longer path). The change of their thickness is not in it – the interfaces carry it
  in the geometry, where the traced ray takes n·Δd itself (with the index of the system at its
  wavelength); `hpfem.thermoelastic.optical_path` holds both and would count n·Δd twice.

The index path is added to the OPL of a ray once per pass through the layers, counted at the
surface below them (`layer_bottom`, default the block's second surface): at every event there
+Δ_n(x, y) for a ray arriving from above (the end of a pass down) and +Δ_n for a ray leaving it
upwards (the start of a pass up), at the hit point in the surface's local x, y less
`height_offset`. A reflection there gains 2 Δ_n, the top reflection nothing, a ray into a
transparent substrate Δ_n. "Down" is the surface's axis turned from the top surface's vertex
towards its own.

Approximations: Δ_n is a single pass along the normal – a ray at θ inside the layer would see
Δ_n/cos θ (relative error θ²/2: 2.2·10⁻³ at NA 0.1 in a layer of n = 1.5); the map is read at the
lower hit point (the lateral walk of the ray through the layer is neglected); a ray reflected at
an interface between two transparent layers gains nothing (the thermoelastic block gives only the
sum over the layers).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from rtt_fusion._types import FloatArray
from rtt_fusion.graph.surface_height import HeightError, _sample


@dataclass(frozen=True)
class IndexPath:
    """A single-pass index path Δ_n (mm) placed on the surface below the layers (`bottom`), with
    the block's first surface `top` (the side the passes come from)."""

    values: FloatArray
    extent: tuple[float, float, float, float]
    offset: tuple[float, float]
    outside: str
    top: str
    bottom: str

    def at(self, x: FloatArray, y: FloatArray) -> FloatArray:
        """Δ_n (mm) at the local points x, y (mm) of the bottom surface; 0 at points that are not
        finite (rays lost before the surface) and – with `outside` "zero" – beyond the map."""
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
        ok = np.isfinite(x) & np.isfinite(y)
        value = _sample(
            self.values,
            self.extent,
            np.where(ok, x, 0.0) - self.offset[0],
            np.where(ok, y, 0.0) - self.offset[1],
            self.outside,
        )
        out: FloatArray = np.where(ok, value, 0.0)
        return out


def placed(
    value: Any,
    top: str,
    bottom: str,
    offset: tuple[float, float] = (0.0, 0.0),
    outside: str = "zero",
) -> IndexPath:
    """An index path map (`HeightMap`, mm) between the surfaces `top` and `bottom`, its centre at
    `offset` (mm) on the surfaces. Raises HeightError for an empty map or one with holes."""
    values = np.asarray(value.heights, dtype=float)
    if values.ndim != 2 or values.size == 0:
        raise HeightError("the index path map is empty")
    if not np.all(np.isfinite(values)):
        raise HeightError(
            f"the index path map has {int(np.sum(~np.isfinite(values)))} pixels without a value "
            "(NaN): fill them before applying it"
        )
    if outside not in ("zero", "edge"):
        raise HeightError(f"height_outside {outside!r}: zero or edge")
    if top == bottom:
        raise HeightError("the surface below the layers is the top surface")
    u0, u1, v0, v1 = (float(e) for e in value.extent)
    return IndexPath(
        values, (u0, u1, v0, v1), (float(offset[0]), float(offset[1])), outside, top, bottom
    )


def extra_opl(
    paths: dict[str, IndexPath],
    rec: Any,
    rows: Any,
    layouts: list[Any],
    upto: int,
) -> FloatArray:
    """The OPL (mm) the index paths in `paths` (by the id of their bottom surface) add to the
    recorded rays `rows` of a Raytatouille trace (`rec`, with `record_path`): the sum over the
    events before slot `upto` (event j leads to slot j + 1) at a bottom surface of +Δ_n for a ray
    arriving from above and +Δ_n for a ray leaving it upwards (module docstring). The hit point
    goes into the surface's local frame by its layout (local = Rᵀ (p − t)); `layouts` in the order
    of the surface indices of `rec.event_surfaces`."""
    rows = np.asarray(rows)
    out = np.zeros(len(rows))
    if not paths or len(rows) == 0:
        return out
    by_id = {str(layout.id): layout for layout in layouts}
    surfaces = [int(s) for s in rec.event_surfaces]
    position = np.asarray(rec.position)
    direction = np.asarray(rec.direction)
    for j in range(min(int(upto), len(surfaces))):
        sid = surfaces[j]
        if not 0 <= sid < len(layouts):
            continue
        layout = layouts[sid]
        ip = paths.get(str(layout.id))
        if ip is None:
            continue
        rot = np.asarray(layout.rotation, dtype=float)
        t = np.asarray(layout.translation, dtype=float)
        down = rot[:, 2]
        top = by_id.get(ip.top)
        if top is not None and float(down @ (t - np.asarray(top.translation, dtype=float))) < 0:
            down = -down  # the axis points up: down is from the top surface towards this one
        before = direction[rows, j] @ down
        after = direction[rows, j + 1] @ down
        passes = (before > 0).astype(float) + (after < 0).astype(float)  # NaN: no pass
        if not np.any(passes):
            continue
        local = (position[rows, j + 1] - t) @ rot
        out = out + passes * ip.at(local[:, 0], local[:, 1])
    return out
