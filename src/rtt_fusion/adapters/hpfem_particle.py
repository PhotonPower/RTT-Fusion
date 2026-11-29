"""hp-FEM for anisotropic (birefringent) particles: orientation-averaged scattering of a sphere of
an anisotropic material, as a `material.ParticleScatter` (Raytatouille Fusion ADR 0011, stage M4b).

The particle: a sphere of radius a whose permittivity is a tensor ε = R diag(n₁², n₂², n₃²) Rᵀ
(principal indices n_i + ik_i, crystal axes R), in a host of real index n_h. hp-FEM solves the
time-harmonic Maxwell equations with Nédélec elements of order p on `box_with_ball` (curved sphere,
`cells` per radius, uniform grid beyond it) inside a box PML (scattered-field formulation). One
factorisation per wavelength (`ScatteringOperator3D`); the orientations of the particle are taken
as incidence directions of a Lebedev rule (1, 6, 14 or 26 directions, both polarisations each),
with the phase function averaged around each incidence (unpolarised light: the full average over
orientations).

From the far field F (E_s ≈ F e^(ikr)/r for |E₀| = 1, hp-FEM `FarField3D`, Stratton–Chu on the
sphere's surface): dσ/dΩ = |F|², σ_sca = ∫ |F|² dΩ (Gauss–Legendre in cos θ about the incidence,
uniform in φ), σ_ext = (4π/k) Im(ê*·F(d̂)) (optical theorem, time factor e^(−iωt) as here and in
hp-FEM), σ_abs = σ_ext − σ_sca (0 for a lossless crystal: the difference would only carry the
discretisation error).

Cost: a well resolved particle (p = 3, two cells per radius, PML of half a wavelength) needs a few
10⁵ unknowns – minutes to hours and several GB per wavelength. Such runs are a *job* for a server:
`write_job` writes job.json and a self-contained script (hp-FEM's public Python API only; the
physics is `_solve_wavelength`, the same code that `particle_scatter` runs in-process),
`particle_from_runs` reads the folder back.

Units: µm and mm here, SI metres in hp-FEM."""

from __future__ import annotations

import hashlib
import inspect
import json
import math
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from rtt_fusion import __version__
from rtt_fusion import material as mt
from rtt_fusion._types import FloatArray

ADAPTER_VERSION = "0.1.0"
JOB_FORMAT = "rtt-fusion-hpfem-particle-job"
JOB_VERSION = 1
SCRIPT = "run_hpfem_particle.py"


def lebedev(count: int) -> tuple[FloatArray, FloatArray]:
    """Directions and weights (summing to 1) of the Lebedev rules with 1, 6, 14 and 26 points
    (exact for spherical harmonics up to degree 0, 3, 5 and 7; 1 = along z alone)."""
    axes = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)
    corners = np.array([[x, y, z] for x in (1, -1) for y in (1, -1) for z in (1, -1)], float)
    corners /= math.sqrt(3)
    edges = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        for si in (1, -1):
            for sj in (1, -1):
                e = np.zeros(3)
                e[i], e[j] = si, sj
                edges.append(e / math.sqrt(2))
    if count == 1:
        return np.array([[0.0, 0.0, 1.0]]), np.array([1.0])
    if count == 6:
        return axes, np.full(6, 1 / 6)
    if count == 14:
        return np.vstack([axes, corners]), np.concatenate([np.full(6, 1 / 15), np.full(8, 3 / 40)])
    if count == 26:
        return np.vstack([axes, np.array(edges), corners]), np.concatenate(
            [np.full(6, 1 / 21), np.full(12, 4 / 105), np.full(8, 9 / 280)]
        )
    raise ValueError("orientations: 1, 6, 14 or 26 (Lebedev)")


def _solve_wavelength(hpfem: Any, case: dict[str, Any], job: dict[str, Any]) -> dict[str, Any]:
    """One wavelength with hp-FEM: the orientation-averaged dσ/dΩ over the scattering cosine and
    σ_ext, SI units. Self-contained (numpy, math, hpfem) – the server script carries this source."""
    import math
    import time

    import numpy as np

    t0 = time.perf_counter()
    c0 = hpfem.constants.c0
    a = job["radius_m"]
    n_h = job["n_host"]
    cells, order = int(job["cells"]), int(job["order"])
    k0 = 2 * math.pi / case["wavelength_m"]
    k = n_h * k0
    # enough cells per radius for the wavelength in the host at this order (hp-FEM's limit of k h,
    # with a margin so that the PML can still stretch)
    limit = float(hpfem.PmlBox3D.resolution_limit(order))
    cells = max(cells, math.ceil(1.5 * k * a / limit))
    h = float(a) / cells
    lam_h = 2 * math.pi / k

    def whole(length: float) -> float:  # whole cells ((outer / a) cells must be an integer)
        return float(math.ceil(length / h - 1e-9) * h)

    # the domain of hp-FEM's Mie validation (half-width 2a, PML a: 10⁻³ at p = 3), but at least
    # a quarter wavelength of host between sphere and PML and a third of one in the PML
    half = whole(max(job["margin"] * a, a + 0.25 * lam_h))
    outer = half + whole(max(job["pml"] * a, lam_h / 3))
    profile = hpfem.PmlProfile(int(job["pml_order"]), float(job["pml_reflection"]))
    mesh = hpfem.box_with_ball(cells, a, half, outer, 2)
    eps = np.array(case["eps_re"]) + 1j * np.array(case["eps_im"])
    setup = hpfem.ScatteringSetup3D()
    setup.omega = k0 * c0
    materials = hpfem.MaterialMap(hpfem.Material.dielectric(n_h))
    materials.set(2, hpfem.Material.anisotropic(eps))
    setup.materials = materials
    setup.formulation = hpfem.Formulation.SCATTERED_FIELD
    setup.pml = hpfem.PmlBox3D.uniform([-half] * 3, [half] * 3, outer - half, k0, n_h, profile)
    setup.incident = hpfem.plane_wave(np.array([1.0, 0, 0], complex), np.array([0, 0, k]))
    dofs = hpfem.NedelecDofMap3D(mesh, order)
    problem = hpfem.Scattering3D(dofs, setup)
    operator = hpfem.ScatteringOperator3D(problem)
    surface = hpfem.Surface3D.around_cells(mesh, 2)
    host = hpfem.Material.dielectric(n_h)
    dirs, weights = np.array(job["directions"]), np.array(job["weights"])
    n_mu, n_phi = int(job["n_mu"]), int(job["n_phi"])
    x, wx = np.polynomial.legendre.leggauss(n_mu)
    phi = 2 * math.pi * (np.arange(n_phi) + 0.5) / n_phi
    incidents, frames = [], []
    for d in dirs:
        d = d / np.linalg.norm(d)
        helper = np.array([1.0, 0, 0]) if abs(d[0]) < 0.9 else np.array([0, 1.0, 0])
        e1 = np.cross(d, helper)
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(d, e1)
        frames.append((d, e1, e2))
        for pol in (e1, e2):
            incidents.append(hpfem.plane_wave(pol.astype(complex), k * d))
    solutions = operator.solve_many(incidents)
    intensity = np.zeros(n_mu)
    ext = 0.0
    for j, (d, e1, e2) in enumerate(frames):
        s = (
            x[:, None, None] * d
            + np.sqrt(1 - x**2)[:, None, None]
            * (np.cos(phi)[None, :, None] * e1 + np.sin(phi)[None, :, None] * e2)
        ).reshape(-1, 3)
        for q, pol in enumerate((e1, e2)):
            sol = solutions[2 * j + q]
            far = hpfem.FarField3D(
                mesh, surface, hpfem.discrete_field(dofs, sol.unknown), setup.omega, host, order + 2
            )
            values = np.array([np.asarray(far.pattern(si)).reshape(3) for si in s])
            dsdo = np.sum(np.abs(values) ** 2, axis=1).reshape(n_mu, n_phi).mean(axis=1)
            intensity += 0.5 * weights[j] * dsdo
            forward = np.asarray(far.pattern(d)).reshape(3)
            ext += 0.5 * weights[j] * 4 * math.pi / k * float(np.imag(np.conj(pol) @ forward))
    return {
        "wavelength_m": case["wavelength_m"],
        "mu": x.tolist(),
        "mu_weights": wx.tolist(),
        "intensity_m2_sr": intensity.tolist(),
        "sigma_ext_m2": ext,
        "sigma_sca_m2": 2 * math.pi * float(wx @ intensity),
        "dofs": int(dofs.num_dofs),
        "cells": cells,
        "box_m": [half, outer],
        "seconds": time.perf_counter() - t0,
        "hpfem": str(getattr(hpfem, "__version__", "")),
    }


@dataclass(frozen=True)
class ParticleJob:
    """The runs of one anisotropic particle.

    Attributes:
        principal: three refractive indices along the crystal axes (n_o, n_o, n_e uniaxial).
        n_host: real index of the binder.
        radius: µm.
        wavelengths: µm.
        axes: crystal axes as the columns of a rotation (for a sphere averaged out; kept for
            the record and for bodies of other shapes later).
        orientations: Lebedev directions (1, 6, 14, 26).
        cells: cells per radius at least (raised where the wavelength in the host needs more);
            order: Nédélec order p.
        margin: half-width of the box inside the PML, in radii (at least a quarter wavelength
            of host around the sphere); pml: its thickness in radii (at least a third of a
            wavelength); pml_order, pml_reflection: its profile – the defaults are those of
            hp-FEM's Mie validation (10⁻³ at two cells per radius and p = 3).
        n_mu, n_phi: far-field grid about each incidence.
    """

    principal: tuple[mt.RefractiveIndex, mt.RefractiveIndex, mt.RefractiveIndex]
    n_host: float
    radius: float
    wavelengths: tuple[float, ...]
    axes: tuple[tuple[float, ...], ...] = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
    orientations: int = 26
    cells: int = 2
    order: int = 3
    margin: float = 2.0
    pml: float = 1.0
    pml_order: int = 3
    pml_reflection: float = 1e-8
    n_mu: int = 61
    n_phi: int = 12

    def __post_init__(self) -> None:
        if len(self.principal) != 3:
            raise ValueError("principal: three refractive indices (n_o, n_o, n_e for uniaxial)")
        if not self.radius > 0 or not self.n_host > 0:
            raise ValueError("radius and host index above 0")
        if not self.wavelengths or min(self.wavelengths) <= 0:
            raise ValueError("wavelengths: positive values in µm")
        lebedev(self.orientations)
        if self.cells < 1 or not 1 <= self.order <= 5:
            raise ValueError("cells ≥ 1 per radius and order 1 … 5")
        r = np.asarray(self.axes, dtype=float)
        if r.shape != (3, 3) or not np.allclose(r @ r.T, np.eye(3), atol=1e-9):
            raise ValueError("axes: a rotation (orthonormal 3 × 3)")

    def to_dict(self) -> dict[str, Any]:
        """The job for the script: SI units, the permittivity tensor in the particle frame."""
        r = np.asarray(self.axes, dtype=float).T  # columns: the crystal axes
        cases = []
        for w in self.wavelengths:
            eps = r @ np.diag([complex(n.at(w)) ** 2 for n in self.principal]) @ r.T
            nm = round(w * 1000, 3)
            cases.append(
                {
                    "wavelength_um": w,
                    "wavelength_m": w * 1e-6,
                    "eps_re": eps.real.tolist(),
                    "eps_im": eps.imag.tolist(),
                    "lossless": all(complex(n.at(w)).imag == 0 for n in self.principal),
                    "folder": f"l{nm:g}nm",
                }
            )
        dirs, weights = lebedev(self.orientations)
        return {
            "format": JOB_FORMAT,
            "version": JOB_VERSION,
            "cases": cases,
            "radius_m": self.radius * 1e-6,
            "n_host": self.n_host,
            "directions": dirs.tolist(),
            "weights": weights.tolist(),
            "cells": self.cells,
            "order": self.order,
            "margin": self.margin,
            "pml": self.pml,
            "pml_order": self.pml_order,
            "pml_reflection": self.pml_reflection,
            "n_mu": self.n_mu,
            "n_phi": self.n_phi,
        }

    def fingerprint(self) -> str:
        """Identifies the physics of the job (not its far-field grid)."""
        d = self.to_dict()
        keep = {k: d[k] for k in ("cases", "radius_m", "n_host", "directions", "cells", "order")}
        keep["pml"] = [d["margin"], d["pml"], d["pml_order"], d["pml_reflection"]]
        return hashlib.sha256(json.dumps(keep, sort_keys=True).encode()).hexdigest()[:16]


_SCRIPT_HEAD = r'''"""Orientation-averaged scattering of an anisotropic particle with hp-FEM
(written by RTT-Fusion's adapters.hpfem_particle; ADR 0011 M4b of Raytatouille Fusion).

    python run_hpfem_particle.py [job folder]        (default: the folder of this script)

Reads job.json and solves every wavelength that has no cases/<case>/result.json yet; stops before
the next wavelength when a file STOP exists. One factorisation per wavelength, all orientations
and polarisations in one batched solve. Needs hp-FEM's Python package (pip install hpfem)."""

import json
import sys
from pathlib import Path

import hpfem

'''

_SCRIPT_MAIN = r"""

def main(folder):
    job = json.loads((folder / "job.json").read_text())
    root = folder / "cases"
    root.mkdir(exist_ok=True)
    for case in job["cases"]:
        out = root / case["folder"]
        if (out / "result.json").exists():
            continue
        if (folder / "STOP").exists():
            print("STOP found: stopping before the next wavelength", flush=True)
            return
        result = _solve_wavelength(hpfem, case, job)
        result["fingerprint"] = job["fingerprint"]
        out.mkdir(parents=True, exist_ok=True)
        (out / "result.json").write_text(json.dumps(result, indent=1))
        print(f"{case['folder']}: {result['dofs']} unknowns, sigma_sca = "
              f"{result['sigma_sca_m2']:.4g} m², {result['seconds']:.0f} s", flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent)
"""


def script_source() -> str:
    """The server script: _solve_wavelength's own source and a main loop."""
    return _SCRIPT_HEAD + inspect.getsource(_solve_wavelength) + _SCRIPT_MAIN


def write_job(job: ParticleJob, folder: str | Path) -> Path:
    """Writes job.json and the script run_hpfem_particle.py into `folder` (created); returns it."""
    out = Path(folder)
    out.mkdir(parents=True, exist_ok=True)
    d = job.to_dict()
    d["fingerprint"] = job.fingerprint()
    d["rtt_fusion"] = __version__
    d["adapter"] = ADAPTER_VERSION
    d["volume_mm3"] = 4 / 3 * math.pi * (job.radius * 1e-3) ** 3
    (out / "job.json").write_text(json.dumps(d, indent=1))
    (out / SCRIPT).write_text(script_source())
    return out


def _assemble(job: dict[str, Any], results: Sequence[dict[str, Any]]) -> mt.ParticleScatter:
    """ParticleScatter from the results of the job's cases (same order)."""
    lam, sca, ab, phases = [], [], [], []
    mu = np.linspace(-1.0, 1.0, 181)
    for case, res in zip(job["cases"], results, strict=True):
        x = np.asarray(res["mu"])
        intensity = np.asarray(res["intensity_m2_sr"])
        sigma_sca = float(res["sigma_sca_m2"])
        p = np.interp(mu, x, intensity / max(sigma_sca, 1e-300))
        p /= 2 * math.pi * np.trapezoid(p, mu)
        lam.append(float(case.get("wavelength_um", case["wavelength_m"] * 1e6)))
        sca.append(sigma_sca * 1e6)  # m² → mm²
        absorbed = 0.0 if case["lossless"] else max(float(res["sigma_ext_m2"]) - sigma_sca, 0.0)
        ab.append(absorbed * 1e6)
        phases.append(p)
    order = np.argsort(lam)
    return mt.ParticleScatter(
        np.asarray(lam)[order],
        np.asarray(sca)[order],
        np.asarray(ab)[order],
        mu,
        np.asarray(phases)[order],
        float(job["volume_mm3"]),
        np.full(len(lam), float(job["n_host"])),
        provenance={
            "producer": "hpfem.particle",
            "rtt_fusion": __version__,
            "adapter": ADAPTER_VERSION,
            "parameters": json.dumps(
                {
                    "fingerprint": job.get("fingerprint", ""),
                    "orientations": len(job["weights"]),
                    "cells": job["cells"],
                    "order": job["order"],
                    "dofs": [int(r.get("dofs", 0)) for r in results],
                }
            ),
            "hpfem": str(results[0].get("hpfem", "")) if results else "",
        },
    )


def particle_scatter(job: ParticleJob, progress: Any = None) -> mt.ParticleScatter:
    """The job run here (small cases: tests, previews), the same code as the server script."""
    import hpfem

    d = job.to_dict()
    d["fingerprint"] = job.fingerprint()
    d["volume_mm3"] = 4 / 3 * math.pi * (job.radius * 1e-3) ** 3
    results = []
    for i, case in enumerate(d["cases"]):
        results.append(_solve_wavelength(hpfem, case, d))
        if progress is not None:
            progress((i + 1) / len(d["cases"]))
    return _assemble(d, results)


def status(folder: str | Path) -> tuple[int, int]:
    """(wavelengths done, wavelengths of the job) of a job folder."""
    root = Path(folder)
    job = json.loads((root / "job.json").read_text())
    done = sum((root / "cases" / c["folder"] / "result.json").exists() for c in job["cases"])
    return done, len(job["cases"])


def particle_from_runs(folder: str | Path, fingerprint: str | None = None) -> mt.ParticleScatter:
    """ParticleScatter from a job folder whose wavelengths are all done (results of another job
    – other fingerprint – are refused; with `fingerprint`, the folder must hold that job)."""
    root = Path(folder)
    job = json.loads((root / "job.json").read_text())
    if fingerprint is not None and job.get("fingerprint") != fingerprint:
        raise ValueError(
            f"{root} holds another job (other particle or settings): write the job again"
        )
    results = []
    missing = []
    for case in job["cases"]:
        f = root / "cases" / case["folder"] / "result.json"
        if not f.exists():
            missing.append(case["folder"])
            continue
        res = json.loads(f.read_text())
        if res.get("fingerprint") != job["fingerprint"]:
            raise ValueError(f"{f}: computed for another job (fingerprint)")
        results.append(res)
    if missing:
        raise ValueError(
            f"{len(missing)} of {len(job['cases'])} wavelengths not computed yet: "
            + ", ".join(missing)
        )
    return _assemble(job, results)
