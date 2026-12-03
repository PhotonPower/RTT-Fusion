"""An extended source: the end of a multimode fibre (#205, from #176).

A field point of a Raytatouille system is a coherent point source; its image in focus is a point,
and the coherent ray image of a perfect focus is empty. The end of a fibre is an extended,
incoherent source, so it gets its own kind of image: the irradiance from ray hits.

`rtt.source` with `fibre_core_radius` a > 0 makes every field point of its system the centre of a
fibre end in the object plane (a finite object; the fibre axis along the global +z). The rays
start at their own points, uniform over the core disk of radius a, with direction cosines (l, m)
uniform over the disk of radius NA/n (n the index of object space): the evenly filled multimode
fibre, its radiance constant over core and NA (Lambert within the NA; the power per solid angle
goes as cos θ). The four coordinates come from a scrambled Sobol sequence with a fixed seed (the
image is reproducible; its noise falls faster than 1/√N), mapped to the disks by the concentric
map of Shirley and Chiu (area preserving).

The detector bins the hits with their incident weight (`raytatouille.analysis.irradiance_map` on
the batch after the trace, Raytatouille #379, ADR 0048) on its pixel grid. Power as for a point
source: every field point and wavelength brings π w_field w_λ (the power of a coherence group of
a uniform pupil, `imaging.coherent_image`), shared by its rays.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np

from rtt_fusion._types import FloatArray

#: rays per lit pixel below which the image carries a note (the noise is about 1/√ of it)
FEW_RAYS_PER_PIXEL = 100.0


class FibreError(ValueError):
    """Settings of a fibre source that cannot be used."""


@dataclass(frozen=True)
class Fibre:
    """The end of a multimode fibre: core radius (mm), numerical aperture, rays per field point
    and wavelength."""

    core_radius_mm: float
    na: float
    rays: int = 100_000
    seed: int = 0

    @staticmethod
    def of(params: dict[str, Any]) -> Fibre | None:
        """The fibre of a source's parameters, or None (`fibre_core_radius` 0: a point source)."""
        a = float(params.get("fibre_core_radius", 0.0) or 0.0)
        if a == 0.0:
            return None
        na = float(params.get("fibre_na", 0.0) or 0.0)
        rays = int(params.get("fibre_rays", 100_000) or 100_000)
        if not (a > 0 and math.isfinite(a)):
            raise FibreError(f"fibre_core_radius must be > 0 mm, not {a}")
        if not 0 < na < 1:
            raise FibreError(f"fibre_na must lie between 0 and 1, not {na}")
        if rays < 100:
            raise FibreError(f"fibre_rays must be at least 100, not {rays}")
        return Fibre(a, na, rays)


def concentric_disk(u: FloatArray, v: FloatArray) -> tuple[FloatArray, FloatArray]:
    """The concentric map of the unit square onto the unit disk (Shirley and Chiu): area
    preserving, so uniform points stay uniform."""
    a = 2.0 * np.asarray(u, dtype=float) - 1.0
    b = 2.0 * np.asarray(v, dtype=float) - 1.0
    wide = np.abs(a) > np.abs(b)
    r = np.where(wide, a, b)
    safe_a = np.where(a == 0.0, 1.0, a)
    safe_b = np.where(b == 0.0, 1.0, b)
    phi = np.where(wide, (np.pi / 4) * b / safe_a, np.pi / 2 - (np.pi / 4) * a / safe_b)
    phi = np.where((a == 0.0) & (b == 0.0), 0.0, phi)
    x: FloatArray = r * np.cos(phi)
    y: FloatArray = r * np.sin(phi)
    return x, y


def samples(count: int, seed: int = 0) -> FloatArray:
    """(count, 4) points of a scrambled Sobol sequence in the unit hypercube."""
    from scipy.stats import qmc

    out: FloatArray = qmc.Sobol(d=4, scramble=True, seed=seed).random(count)
    return out


def fill(rays: Any, fibre: Fibre, index: float) -> None:
    """Turn the start rays of one field point (a Raytatouille RayBatch in the object plane) into
    the rays of a fibre end there: start points uniform over the core around the field point,
    direction cosines uniform over the disk of radius NA/n about +z; optical path 0."""
    count = int(rays.size)
    if count == 0:
        return
    s = samples(count, fibre.seed)
    px, py = concentric_disk(s[:, 0], s[:, 1])
    lx, ly = concentric_disk(s[:, 2], s[:, 3])
    reach = fibre.na / float(index)
    if reach >= 1.0:
        raise FibreError(f"fibre_na {fibre.na} exceeds the index {index:g} of object space")
    lx, ly = lx * reach, ly * reach
    lz = np.sqrt(1.0 - lx * lx - ly * ly)
    x0, y0, z0 = float(rays.pos_x[0]), float(rays.pos_y[0]), float(rays.pos_z[0])
    rays.pos_x[:] = x0 + fibre.core_radius_mm * px
    rays.pos_y[:] = y0 + fibre.core_radius_mm * py
    rays.pos_z[:] = z0
    for column, value in (("dir", (lx, ly, lz)), ("wave", (lx, ly, lz))):
        getattr(rays, f"{column}_x")[:] = value[0]
        getattr(rays, f"{column}_y")[:] = value[1]
        getattr(rays, f"{column}_z")[:] = value[2]
    rays.opl[:] = 0.0
