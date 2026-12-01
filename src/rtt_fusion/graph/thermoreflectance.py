"""Temperature maps (data type `temperature_map`) and thermoreflectance at a mirror (#177).

A `TemperatureMap` is the temperature rise ΔT (K) of a surface on a regular grid – the output
`temperature_map` of `hpfem.thermoelastic` and `hpfem.bonded_part`. It is a data type of its own,
not a `height_map` with another unit: a height map at a mirror's `height` input is laid onto the
surface in mm, so a temperature linked there by mistake (5 K read as 5 mm) would deform the
sample instead of being refused by the check of the graph.

Thermoreflectance: the input `temperature` of `rtt.mirror` and its parameter `thermoreflectance`
C_TR (1/K) change the mirror's reflectance linearly,

    R(x, y) = R₀ · [1 + C_TR · ΔT(x, y)]        (ΔR/R = C_TR ΔT; Farzaneh et al. 2009),

so every ray that reflects at the surface has its amplitude multiplied by √(1 + C_TR ΔT) at its
hit point. Only the magnitude changes, not the phase: a temperature-dependent phase of the
reflection (metals, layers) is stage 2 of #177 and not modelled. C_TR is taken independent of the
angle of incidence, the polarisation and the wavelength (one value per mirror).

Placement as the height map of #173 (`surface_height`, docs/konventionen.md): the map lies in the
surface's local x, y, its centre on the vertex plus `height_offset` – both maps of one heated
sample come from the same block on the same grid, so they share the offset. Beyond the map
ΔT = 0. Values between pixel centres are bilinear (`surface_height._sample`).

Modulated heating: whatever map is linked is applied as a static reflectance change – with
`frequency` > 0 the output of `hpfem.thermoelastic` is the amplitude of ΔT, so the image is the
one at the peak of the modulation (its phase lag is not used).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from rtt_fusion._types import FloatArray
from rtt_fusion.graph.surface_height import _sample


class ReflectanceError(ValueError):
    """A temperature map or coefficient that cannot be applied (NaN, R < 0)."""


@dataclass
class TemperatureMap:
    """Temperature rise ΔT[j, i] in K on an extent (u0, u1, v0, v1) in mm.

    Grid convention as `imaging.Image` and `heightmap.HeightMap`: values[j, i] at the centre of
    pixel (i, j), u over the columns, v over the rows, extent the outer edges of the grid.

    Attributes:
        values: (ny, nx) temperature rise in K (NaN: no value).
        extent: (u0, u1, v0, v1) outer edges of the grid in mm.
        note: a remark for the user (empty if none).
    """

    values: FloatArray
    extent: tuple[float, float, float, float]
    note: str = ""

    def __post_init__(self) -> None:
        v = np.asarray(self.values, dtype=float)
        if v.ndim != 2:
            raise ValueError(f"values must be a 2D grid, not of shape {v.shape}")
        self.values = v
        u0, u1, v0, v1 = (float(x) for x in self.extent)
        self.extent = (u0, u1, v0, v1)

    def centres(self) -> tuple[FloatArray, FloatArray]:
        """Pixel centres (u over the columns, v over the rows) in mm."""
        ny, nx = self.values.shape
        u0, u1, v0, v1 = self.extent
        u = u0 + (np.arange(nx) + 0.5) * (u1 - u0) / nx
        v = v0 + (np.arange(ny) + 0.5) * (v1 - v0) / ny
        return u, v


@dataclass(frozen=True)
class Thermoreflectance:
    """A temperature map placed on one surface with its coefficient C_TR (1/K)."""

    values: FloatArray
    extent: tuple[float, float, float, float]
    offset: tuple[float, float]
    coefficient: float

    def amplitude(self, x: FloatArray, y: FloatArray) -> FloatArray:
        """√(1 + C_TR ΔT) at the local surface points x, y (mm); 1 beyond the map and at points
        that are not finite (rays lost before the surface)."""
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
        ok = np.isfinite(x) & np.isfinite(y)
        dt = _sample(
            self.values,
            self.extent,
            np.where(ok, x, 0.0) - self.offset[0],
            np.where(ok, y, 0.0) - self.offset[1],
            "zero",
        )
        gain = np.clip(1.0 + self.coefficient * np.where(ok, dt, 0.0), 0.0, None)
        out: FloatArray = np.sqrt(gain)
        return out


def placed(
    value: Any, coefficient: float, offset: tuple[float, float] = (0.0, 0.0)
) -> Thermoreflectance:
    """A temperature map (`TemperatureMap`) with C_TR (1/K) and the offset of its centre on the
    surface (mm). Raises ReflectanceError for a map with holes or a reflectance that would turn
    negative somewhere (1 + C_TR ΔT < 0; bilinear values stay within the map's range)."""
    values = np.asarray(value.values, dtype=float)
    if values.ndim != 2 or values.size == 0:
        raise ReflectanceError("the temperature map is empty")
    if not np.all(np.isfinite(values)):
        raise ReflectanceError(
            f"the temperature map has {int(np.sum(~np.isfinite(values)))} pixels without a "
            "temperature (NaN): fill them before applying it to a surface"
        )
    c = float(coefficient)
    lowest = float(np.min(1.0 + c * values))
    if lowest < 0.0:
        raise ReflectanceError(
            f"1 + C_TR·ΔT reaches {lowest:.3g}: the reflectance would turn negative "
            "(the linear model holds for |C_TR·ΔT| ≪ 1)"
        )
    u0, u1, v0, v1 = (float(e) for e in value.extent)
    return Thermoreflectance(values, (u0, u1, v0, v1), (float(offset[0]), float(offset[1])), c)


def amplitude_factor(
    maps: dict[str, Thermoreflectance],
    rec: Any,
    rows: Any,
    layouts: list[Any],
    upto: int,
) -> FloatArray:
    """The amplitude factor of the recorded rays `rows` of a Raytatouille trace (`rec`, with
    `record_path`) from the thermoreflectance of the surfaces in `maps` (by surface id): the
    product over the events before slot `upto` (event j leads to slot j + 1) of √(1 + C_TR ΔT)
    at the hit point, for every event that reflects at a listed surface – the direction changes
    side of the surface's axis. The hit point goes into the surface's local frame by its layout
    (local = Rᵀ (p − t)); `layouts` in the order of the surface indices of `rec.event_surfaces`."""
    rows = np.asarray(rows)
    factor = np.ones(len(rows))
    if not maps or len(rows) == 0:
        return factor
    surfaces = [int(s) for s in rec.event_surfaces]
    position = np.asarray(rec.position)
    direction = np.asarray(rec.direction)
    for j in range(min(int(upto), len(surfaces))):
        sid = surfaces[j]
        if not 0 <= sid < len(layouts):
            continue
        layout = layouts[sid]
        tr = maps.get(str(layout.id))
        if tr is None:
            continue
        rot = np.asarray(layout.rotation, dtype=float)
        axis = rot[:, 2]
        before = direction[rows, j]
        after = direction[rows, j + 1]
        reflected = (before @ axis) * (after @ axis) < 0  # NaN (a lost ray): False
        local = (position[rows, j + 1] - np.asarray(layout.translation, dtype=float)) @ rot
        factor = factor * np.where(reflected, tr.amplitude(local[:, 0], local[:, 1]), 1.0)
    return factor
