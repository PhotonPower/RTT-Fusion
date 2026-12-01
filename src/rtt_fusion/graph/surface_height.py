"""A height map laid onto a Raytatouille surface (#173): the input `height` of `rtt.mirror`.

The map (`heightmap.HeightMap`, heights towards the incident light in mm on an extent in mm) comes
from a block such as `hpfem.thermoelastic` (the deformation of a heated sample) or a measured
topography. The backend adds it to the surface as a `grid_sag` term (Raytatouille: sag values on a
regular grid, bicubic Hermite, rays beyond the grid miss), so the light path changes as the
geometry says – the phase of the reflected light by 2 k h cos θ.

Conventions (docs/konventionen.md): the map's axes are the surface's local x, y, its centre at
the vertex plus `height_offset`; heights point towards the incident light, so the sag is −h (the
local z of a Raytatouille mirror points along the incident light). Since rays beyond a grid miss,
the term covers the surface's whole aperture: beyond the map the height is 0 (`height_outside`
"zero") or the value at the map's edge ("edge"). The grid keeps the map's pitch, coarsened only
if the aperture would need more than `MAX_NODES` nodes along an axis (then resampled linearly).
"""

from __future__ import annotations

import hashlib
import math
from typing import Any

import numpy as np

from rtt_fusion._types import FloatArray

#: the schema version a system with a grid_sag term needs at least
GRID_SAG_SCHEMA = "0.11.0"

#: most grid nodes along an axis of the term (a 1025² grid holds 1 M sag values)
MAX_NODES = 1025


class HeightError(ValueError):
    """A height map that cannot be laid onto the surface (NaN, empty)."""


def _sample(
    heights: FloatArray,
    extent: tuple[float, float, float, float],
    x: FloatArray,
    y: FloatArray,
    outside: str,
) -> FloatArray:
    """Bilinear values of a map (values at pixel centres) at the points x, y (mm)."""
    ny, nx = heights.shape
    u0, u1, v0, v1 = extent
    du, dv = (u1 - u0) / nx, (v1 - v0) / ny
    fi = (x - u0) / du - 0.5  # fractional pixel index
    fj = (y - v0) / dv - 0.5
    inside = (fi >= -0.5) & (fi <= nx - 0.5) & (fj >= -0.5) & (fj <= ny - 0.5)
    ci = np.clip(fi, 0.0, nx - 1.0)
    cj = np.clip(fj, 0.0, ny - 1.0)
    i0 = np.clip(np.floor(ci).astype(int), 0, max(nx - 2, 0))
    j0 = np.clip(np.floor(cj).astype(int), 0, max(ny - 2, 0))
    i1 = np.minimum(i0 + 1, nx - 1)
    j1 = np.minimum(j0 + 1, ny - 1)
    ti = ci - i0
    tj = cj - j0
    value = (
        heights[j0, i0] * (1 - ti) * (1 - tj)
        + heights[j0, i1] * ti * (1 - tj)
        + heights[j1, i0] * (1 - ti) * tj
        + heights[j1, i1] * ti * tj
    )
    out: FloatArray = value if outside == "edge" else np.where(inside, value, 0.0)
    return out


def aperture_half_widths(surface: dict[str, Any]) -> tuple[float, float] | None:
    """Half widths (mm) of a surface's aperture (circular or rectangular), None without one."""
    ap = surface.get("aperture") or {}
    if "radius" in ap:
        r = float(ap["radius"])
        return r, r
    if "half_width_x" in ap:
        return float(ap["half_width_x"]), float(ap.get("half_width_y", ap["half_width_x"]))
    return None


def grid_term(
    heights: FloatArray,
    extent: tuple[float, float, float, float],
    half_widths: tuple[float, float] | None,
    offset: tuple[float, float] = (0.0, 0.0),
    outside: str = "zero",
) -> dict[str, Any]:
    """The `grid_sag` term (sag = −height, mm) of a map, centred on the surface vertex, covering
    the aperture (`half_widths`; without one twice the map) and the map."""
    h = np.asarray(heights, dtype=float)
    if h.ndim != 2 or h.size == 0:
        raise HeightError("the height map is empty")
    if not np.all(np.isfinite(h)):
        raise HeightError(
            f"the height map has {int(np.sum(~np.isfinite(h)))} pixels without a height (NaN): "
            "fill them before laying it onto a surface"
        )
    if outside not in ("zero", "edge"):
        raise HeightError(f"height_outside {outside!r}: zero or edge")
    ny, nx = h.shape
    u0, u1, v0, v1 = (float(e) for e in extent)
    du, dv = (u1 - u0) / nx, (v1 - v0) / ny
    ox, oy = float(offset[0]), float(offset[1])
    reach_x = max(abs(u0 + ox), abs(u1 + ox))
    reach_y = max(abs(v0 + oy), abs(v1 + oy))
    if half_widths is None:
        half_widths = (2 * reach_x, 2 * reach_y)
    # a margin of two steps beyond the aperture and the map, so no ray reaches the grid's edge
    half_x = max(half_widths[0], reach_x) + 2 * du
    half_y = max(half_widths[1], reach_y) + 2 * dv
    sx = max(du, 2 * half_x / (MAX_NODES - 1))
    sy = max(dv, 2 * half_y / (MAX_NODES - 1))
    nxg = 2 * math.ceil(half_x / sx) + 1
    nyg = 2 * math.ceil(half_y / sy) + 1
    gx = (np.arange(nxg) - (nxg - 1) / 2) * sx
    gy = (np.arange(nyg) - (nyg - 1) / 2) * sy
    xx, yy = np.meshgrid(gx, gy)
    values = _sample(h, (u0, u1, v0, v1), xx - ox, yy - oy, outside)
    return {
        "type": "grid_sag",
        "nx": int(nxg),
        "ny": int(nyg),
        "spacing_x": float(sx),
        "spacing_y": float(sy),
        "sag": [float(-v) for v in values.reshape(-1)],
    }


def fingerprint(heights: FloatArray, extent: Any, offset: Any, outside: str) -> str:
    """A short key of a map and its placement (for the caches of compiled systems)."""
    hsh = hashlib.sha1(np.ascontiguousarray(heights, dtype=float).tobytes())
    hsh.update(repr((tuple(float(e) for e in extent), tuple(offset), outside)).encode())
    return hsh.hexdigest()[:16]


def add_term(system: dict[str, Any], surface_id: str, term: dict[str, Any]) -> None:
    """Appends `term` to the shape of the surface `surface_id` of a system's JSON tree (an
    existing shape stays: the terms add up)."""

    def visit(node: dict[str, Any]) -> bool:
        for s in node.get("surfaces", []):
            if isinstance(s, dict) and str(s.get("id")) == surface_id:
                shape = s.setdefault("shape", {})
                shape.setdefault("base", {"type": "plane"})
                shape.setdefault("terms", []).append(term)
                return True
        return any(visit(c) for c in node.get("children", []) if isinstance(c, dict))

    if not visit(system["root"]):
        raise HeightError(f"no surface {surface_id!r} in the system")
    # a grid_sag term needs schema 0.11 (Raytatouille ADR 0051); compared as numbers
    version = str(system.get("schema_version", "0.0.0"))
    try:
        parts = tuple(int(x) for x in version.split(".")[:3])
    except ValueError:
        parts = (0,)
    if parts < (0, 11, 0):
        system["schema_version"] = GRID_SAG_SCHEMA


def find_surface(system: dict[str, Any], surface_id: str) -> dict[str, Any] | None:
    def visit(node: dict[str, Any]) -> dict[str, Any] | None:
        for s in node.get("surfaces", []):
            if isinstance(s, dict) and str(s.get("id")) == surface_id:
                return s
        for c in node.get("children", []):
            if isinstance(c, dict):
                found = visit(c)
                if found is not None:
                    return found
        return None

    return visit(system["root"])
