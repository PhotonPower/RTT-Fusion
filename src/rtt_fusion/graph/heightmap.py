"""Height maps (data type `height_map`; KL-interferometry concept, gap V2).

A height map is the topography of a surface on a regular grid: what an interferometric evaluation
measures (Raytatouille Fusion's plugin for short-coherence interferometry, `kli.height_map`) and
what it is compared with. It is not an image: `imaging.Image` holds an irradiance (W/mm²), a
height map lengths. The display block `display.height_map` shows it in nm.

Grid convention as `imaging.Image`: heights[j, i] at the centre of pixel (i, j), u_i over the
columns, v_j over the rows, extent (u0, u1, v0, v1) the outer edges of the grid in mm. A pixel
without a valid value is NaN.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from rtt_fusion._types import FloatArray

NM_PER_MM = 1e6


@dataclass
class HeightMap:
    """Heights h[j, i] in mm (NaN: not measured); extent (u0, u1, v0, v1) in mm on the surface.

    Attributes:
        heights: (ny, nx) heights in mm, NaN where there is no valid value.
        extent: (u0, u1, v0, v1) outer edges of the grid in mm.
        quality: (ny, nx) in 0 … 1 (e.g. the fringe contrast of an evaluation), or an empty
            array if there is none.
        note: a remark for the user (empty if none), e.g. how many pixels were discarded.
    """

    heights: FloatArray
    extent: tuple[float, float, float, float]
    quality: FloatArray = field(default_factory=lambda: np.zeros((0, 0)))
    note: str = ""

    def __post_init__(self) -> None:
        h = np.asarray(self.heights, dtype=float)
        if h.ndim != 2:
            raise ValueError(f"heights must be a 2D grid, not of shape {h.shape}")
        self.heights = h
        q = np.asarray(self.quality, dtype=float)
        if q.size and q.shape != h.shape:
            raise ValueError(f"quality {q.shape} does not fit the heights {h.shape}")
        self.quality = q
        u0, u1, v0, v1 = (float(x) for x in self.extent)
        self.extent = (u0, u1, v0, v1)

    @property
    def valid(self) -> FloatArray:
        """Mask of the pixels with a height."""
        return np.isfinite(self.heights)

    def centres(self) -> tuple[FloatArray, FloatArray]:
        """Pixel centres (u over the columns, v over the rows) in mm."""
        ny, nx = self.heights.shape
        u0, u1, v0, v1 = self.extent
        u = u0 + (np.arange(nx) + 0.5) * (u1 - u0) / nx
        v = v0 + (np.arange(ny) + 0.5) * (v1 - v0) / ny
        return u, v

    def statistics(self) -> dict[str, float]:
        """Mean, rms about the mean and peak-to-valley of the valid heights in mm, and the share of
        valid pixels (NaN statistics if none is valid)."""
        h = self.heights[self.valid]
        share = float(h.size) / max(self.heights.size, 1)
        if h.size == 0:
            nan = float("nan")
            return {"mean": nan, "rms": nan, "pv": nan, "valid": share}
        mean = float(h.mean())
        return {
            "mean": mean,
            "rms": float(np.sqrt(np.mean((h - mean) ** 2))),
            "pv": float(h.max() - h.min()),
            "valid": share,
        }
