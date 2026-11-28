"""SpeckleBem for rough surfaces: BSDFs from rigorous runs on a server (Raytatouille Fusion ADR
0011, stage M3b).

A rigorous run of one rough patch takes 26–50 min and 46–56 GB on a 12-core desktop (SpeckleBem
benchmarks/results/speckle_sweep.md), a BSDF needs many: the runs are a *job* for a server. This
module writes the job (`write_job`: `job.json` and a self-contained script that uses SpeckleBem's
public Python API) and reads the result folders back as a `material.Bsdf` (`bsdf_from_runs`).

Conventions (SpeckleBem docs/06_conventions.md; converted here only):

- SpeckleBem's time factor is exp(+jωt): a passive medium has Im ε ≤ 0 there. Our n + ik (Im ε ≥
  0) becomes ε_SpeckleBem = conj((n + ik)²).
- SI metres there, mm and µm here.
- The object fills z > ξ(x, y), light comes from z < 0 travelling +z: the reflection hemisphere is
  k_z < 0. A far direction k̂ = (sin θ cos φ, sin θ sin φ, −cos θ) has the polar angle θ from −z and
  the azimuth φ from +x; the mirror direction of the incidence θi is θ = θi, φ = 0. Our Δφ (from
  the forward side of the plane of incidence) is |φ| folded into [0, π].
- Far field E_s ≈ F e^(−jkr)/r (V): the differential reflection coefficient is
  D = |F|² / (2 η0 P_inc) (1/sr), the BRDF D / cos θ.

The coherent part: the mean far field over the realisations (seeds) ⟨F⟩ – estimated without bias
as |⟨F⟩|² − s²/N (s² the sample variance of F, N the realisations) – is the zeroth order; with a
Gaussian beam of finite waist it is a lobe a few degrees wide, integrated to the coherent
reflectance. The rest, ⟨|F|²⟩ minus that, is the diffuse part. s and p are averaged (unpolarised).
SpeckleBem closes the object (box route): there is no transmission side, so 1 − R is absorbed.
Only the Gaussian autocorrelation exists in SpeckleBem's surface generator.
"""

from __future__ import annotations

import hashlib
import json
import math
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from rtt_fusion import __version__
from rtt_fusion import material as mt
from rtt_fusion._types import FloatArray

ADAPTER_VERSION = "0.1.0"
JOB_FORMAT = "rtt-fusion-specklebem-rough-job"
JOB_VERSION = 1
SCRIPT = "run_rough_bsdf.py"


@dataclass(frozen=True)
class RoughJob:
    """The runs of one BSDF.

    Attributes:
        nk: refractive index of the object (vacuum in front).
        topography: Gaussian statistics (SpeckleBem's generator has no other).
        wavelengths: µm.
        thetas: incidence angles in degrees (the waist rule of SpeckleBem limits them).
        seeds: realisations of the surface (≥ 2; the coherent part needs an ensemble).
        patch: edge of the square patch, mm.
        mesh: mesh size, mm (0: λ/10 of the shortest wavelength).
        polarizations: "s" and "p" (both for unpolarised light).
        solver_tol, max_iter: GMRES.
        far_grid: (polar, azimuthal) points of the reflection hemisphere.
    """

    nk: mt.RefractiveIndex
    topography: mt.Topography
    wavelengths: tuple[float, ...]
    thetas: tuple[float, ...]
    seeds: tuple[int, ...]
    patch: float = 8e-3
    mesh: float = 0.0
    polarizations: tuple[str, ...] = ("s", "p")
    solver_tol: float = 1e-4
    max_iter: int = 2000
    far_grid: tuple[int, int] = (90, 180)

    def __post_init__(self) -> None:
        if self.topography.kind != "gaussian":
            raise ValueError("SpeckleBem generates Gaussian rough surfaces only (kind gaussian)")
        if (
            len(self.seeds) < 2
            or any(s <= 0 for s in self.seeds)
            or len(set(self.seeds)) != len(self.seeds)
        ):
            raise ValueError("seeds: at least two different positive seeds (an ensemble)")
        if not self.wavelengths or min(self.wavelengths) <= 0:
            raise ValueError("wavelengths: positive values in µm")
        if not self.thetas or min(self.thetas) < 0 or max(self.thetas) >= 90:
            raise ValueError("thetas: incidence angles in [0, 90) degrees")
        if not set(self.polarizations) <= {"s", "p"} or not self.polarizations:
            raise ValueError("polarizations: s and/or p")
        if not self.patch > 0:
            raise ValueError("patch: a positive edge length")

    def mesh_size(self) -> float:
        """mm."""
        return self.mesh if self.mesh > 0 else min(self.wavelengths) * 1e-3 / 10

    def to_dict(self) -> dict[str, Any]:
        """The job for the script: SpeckleBem's units (m) and convention (ε with Im ≤ 0)."""
        materials = []
        for w in self.wavelengths:
            eps = complex(self.nk.permittivity(w)).conjugate()
            materials.append({"wavelength_m": w * 1e-6, "eps_re": eps.real, "eps_im": eps.imag})
        return {
            "format": JOB_FORMAT,
            "version": JOB_VERSION,
            "materials": materials,
            "sigma_m": self.topography.rms * 1e-3,
            "Lc_m": self.topography.correlation * 1e-3,
            "L_m": self.patch * 1e-3,
            "h_m": self.mesh_size() * 1e-3,
            "thetas_deg": list(self.thetas),
            "seeds": list(self.seeds),
            "polarizations": list(self.polarizations),
            "solver_tol": self.solver_tol,
            "max_iter": self.max_iter,
            "far_grid": list(self.far_grid),
        }

    def fingerprint(self) -> str:
        """Identifies the physics of the job (not its solver settings)."""
        d = self.to_dict()
        keep = {
            k: d[k] for k in ("materials", "sigma_m", "Lc_m", "L_m", "h_m", "thetas_deg", "seeds")
        }
        return hashlib.sha256(json.dumps(keep, sort_keys=True).encode()).hexdigest()[:16]


def cases(job: dict[str, Any]) -> list[dict[str, Any]]:
    """The runs of a job dict, one per (wavelength, seed, θ, polarisation), with their folders."""
    out = []
    for m in job["materials"]:
        for seed in job["seeds"]:
            for theta in job["thetas_deg"]:
                for pol in job["polarizations"]:
                    nm = round(m["wavelength_m"] * 1e9, 3)
                    out.append(
                        {
                            "material": m,
                            "seed": seed,
                            "theta_deg": theta,
                            "polarization": pol,
                            "folder": f"l{nm:g}nm_seed{seed}_t{theta:g}_pol{pol}",
                        }
                    )
    return out


_SCRIPT = r'''"""Rigorous runs of a rough-surface BSDF with SpeckleBem (written by RTT-Fusion's
adapters.specklebem_rough; ADR 0011 M3b of Raytatouille Fusion).

    python run_rough_bsdf.py [job folder]        (default: the folder of this script)

Reads job.json, solves every case that has no meta.json yet into cases/<case>/ (far_dirs.npy,
far_weights.npy, far_F.npy, meta.json) and stops before the next surface when a file STOP exists.
One assembly per surface (wavelength and seed); the incidence angles and polarisations reuse its
operator (Simulation.set_excitation). Needs SpeckleBem's Python package (import specklebem)."""

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import specklebem as sb


def main(folder):
    job = json.loads((folder / "job.json").read_text())
    root = folder / "cases"
    root.mkdir(exist_ok=True)
    groups = {}
    for case in CASES:
        groups.setdefault((case["material"]["wavelength_m"], case["seed"]), []).append(case)
    for (wl, seed), todo in groups.items():
        todo = [c for c in todo if not (root / c["folder"] / "meta.json").exists()]
        if not todo:
            continue
        if (folder / "STOP").exists():
            print("STOP found: stopping before the next surface", flush=True)
            return
        m = todo[0]["material"]
        obj = sb.Material(eps_r=complex(m["eps_re"], m["eps_im"]))
        vac = sb.vacuum()
        box = sb.rough_surface_box_params(obj, vac, wl, job["sigma_m"], job["h_m"])
        surf = sb.RoughSurface(L=job["L_m"], sigma=job["sigma_m"], Lc=job["Lc_m"],
                               mesh_size=job["h_m"], seed=seed, **box.kwargs())
        mesh = surf.mesh
        region = 1.01 * float(np.max(np.linalg.norm(np.asarray(mesh.vertices), axis=1)))
        sim = None
        for case in todo:
            theta = math.radians(case["theta_deg"])
            waist = job["L_m"] * math.cos(theta) * box.beam_waist_fraction
            sb.check_beam_waist(job["L_m"], waist, incidence_angle=theta,
                                max_fraction=box.beam_waist_fraction)
            beam = sb.AngularSpectrumBeam(wavelength=wl, waist=waist,
                                          polarization=case["polarization"],
                                          incidence_angle=theta, region_radius=region)
            t0 = time.perf_counter()
            if sim is None:
                sim = sb.Simulation(mesh, beam, object=obj, compression="mlfmm")
            else:
                sim.set_excitation(beam)
            res = sim.solve(tol=job["solver_tol"], max_iter=job["max_iter"])
            grid = sb.hemisphere_grid(-1, int(job["far_grid"][0]), int(job["far_grid"][1]))
            far = np.asarray(sim.far_field(grid.directions))
            weights = np.asarray(grid.weights)
            eta0 = float(complex(vac.wave_impedance(float(beam.omega))).real)
            p_inc = float(sim.incident_power())
            reflected = float(weights @ np.sum(np.abs(far) ** 2, axis=1)) / (2 * eta0) / p_inc
            out = root / case["folder"]
            out.mkdir(parents=True, exist_ok=True)
            np.save(out / "far_dirs.npy", np.asarray(grid.directions))
            np.save(out / "far_weights.npy", weights)
            np.save(out / "far_F.npy", far)
            meta = {"wavelength_m": wl, "seed": seed, "theta_deg": case["theta_deg"],
                    "polarization": case["polarization"], "eta0": eta0, "P_inc": p_inc,
                    "R": reflected, "waist_m": waist, "iterations": int(res.iterations),
                    "converged": bool(res.converged), "seconds": time.perf_counter() - t0,
                    "fingerprint": FINGERPRINT, "specklebem": getattr(sb, "__version__", "")}
            (out / "meta.json").write_text(json.dumps(meta, indent=1))
            print(f"{case['folder']}: {res.iterations} it, R = {reflected:.5f}, "
                  f"{meta['seconds']:.0f} s", flush=True)


CASES = __CASES__
FINGERPRINT = "__FINGERPRINT__"

if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent)
'''


def write_job(job: RoughJob, folder: str | Path) -> Path:
    """Writes job.json and the script run_rough_bsdf.py into `folder` (created); returns it."""
    out = Path(folder)
    out.mkdir(parents=True, exist_ok=True)
    d = job.to_dict()
    d["fingerprint"] = job.fingerprint()
    d["rtt_fusion"] = __version__
    d["adapter"] = ADAPTER_VERSION
    (out / "job.json").write_text(json.dumps(d, indent=1))
    script = _SCRIPT.replace("__CASES__", json.dumps(cases(d), indent=1)).replace(
        "__FINGERPRINT__", job.fingerprint()
    )
    (out / SCRIPT).write_text(script)
    return out


def _fold(phi: FloatArray) -> FloatArray:
    """Azimuth from +x (the mirror side) folded into [0, π]."""
    return np.asarray(np.abs((phi + math.pi) % (2 * math.pi) - math.pi))


def _binned(
    theta: FloatArray,
    dphi: FloatArray,
    f: FloatArray,
    weight: FloatArray,
    te: FloatArray,
    pe: FloatArray,
) -> FloatArray:
    """The BRDF in bins: the weighted mean of f over the far-field directions in each bin (so the
    number of directions a bin happens to hold does not matter), bins without a direction
    interpolated along Δφ in their row (or taken from the nearest row), negative means clipped."""
    k_bins, p_bins = te.size - 1, pe.size - 1
    kk = np.clip(np.searchsorted(te, theta, side="right") - 1, 0, k_bins - 1)
    pp = np.clip(np.searchsorted(pe, dphi, side="right") - 1, 0, p_bins - 1)
    cell = kk * p_bins + pp
    num = np.bincount(cell, weights=weight * f, minlength=k_bins * p_bins).reshape(k_bins, p_bins)
    den = np.bincount(cell, weights=weight, minlength=k_bins * p_bins).reshape(k_bins, p_bins)
    filled = den > 0
    out = np.where(filled, num / np.where(filled, den, 1.0), 0.0)
    centre = 0.5 * (pe[:-1] + pe[1:])
    rows = np.nonzero(filled.any(axis=1))[0]
    if rows.size == 0:
        return np.zeros((k_bins, p_bins))
    for k in range(k_bins):
        if filled[k].all():
            continue
        if filled[k].any():
            out[k] = np.interp(centre, centre[filled[k]], out[k, filled[k]])
        else:
            near = rows[np.argmin(np.abs(rows - k))]
            out[k] = out[near]
    return np.asarray(np.clip(out, 0.0, None))


def bsdf_from_runs(
    folder: str | Path,
    theta_edges: Any = None,
    phi_edges: Any = None,
    fingerprint: str | None = None,
) -> mt.Bsdf:
    """The BSDF of the finished runs in `folder` (a job folder: job.json and cases/). Bins of
    2° × 5° by default. ValueError when runs are missing, belong to another job (`fingerprint`)
    or an ensemble has fewer than two seeds."""
    root = Path(folder)
    job = json.loads((root / "job.json").read_text())
    if job.get("format") != JOB_FORMAT:
        raise ValueError(f"{root}: not a SpeckleBem rough-surface job")
    if fingerprint is not None and job.get("fingerprint") != fingerprint:
        raise ValueError(
            f"{root}: the runs belong to another job (other material, surface or grid)"
        )
    te = (
        np.deg2rad(np.linspace(0, 90, 46))
        if theta_edges is None
        else np.asarray(theta_edges, float)
    )
    pe = np.deg2rad(np.linspace(0, 180, 37)) if phi_edges is None else np.asarray(phi_edges, float)
    missing = [
        c["folder"] for c in cases(job) if not (root / "cases" / c["folder"] / "meta.json").exists()
    ]
    if missing:
        raise ValueError(
            f"{root}: {len(missing)} of {len(cases(job))} runs are missing (e.g. {missing[0]}) – "
            "run the job on the server and copy its folder back"
        )
    groups: dict[tuple[float, float, str], list[Path]] = defaultdict(list)
    for c in cases(job):
        key = (c["material"]["wavelength_m"], float(c["theta_deg"]), c["polarization"])
        groups[key].append(root / "cases" / c["folder"])
    wavelengths = sorted({k[0] for k in groups})
    thetas = sorted({k[1] for k in groups})
    pols = sorted({k[2] for k in groups})
    k_bins, p_bins = te.size - 1, pe.size - 1
    coherent = np.zeros((len(thetas), len(wavelengths)))
    brdf = np.zeros((len(thetas), len(wavelengths), k_bins, p_bins))
    for (wl, theta, _pol), folders in groups.items():
        if len(folders) < 2:
            raise ValueError(
                f"{root}: the ensemble at λ = {wl * 1e9:g} nm, θ = {theta:g}° has one seed only"
            )
        fields = []
        d = w = None
        for run in folders:
            meta = json.loads((run / "meta.json").read_text())
            dirs, wts = np.load(run / "far_dirs.npy"), np.load(run / "far_weights.npy")
            if d is not None and (dirs.shape != d.shape or not np.allclose(dirs, d)):
                raise ValueError(
                    f"{run}: another far-field grid than the other runs of its ensemble"
                )
            d, w = dirs, wts
            # each run normalised to its own incident power: D = |F'|² with F' = F / sqrt(2 η0 P)
            fields.append(
                np.load(run / "far_F.npy")
                / math.sqrt(2 * float(meta["eta0"]) * float(meta["P_inc"]))
            )
        assert d is not None and w is not None
        stack = np.array(fields)  # (N, directions, 3)
        n = len(folders)
        mean = stack.mean(axis=0)
        variance = np.sum(np.abs(stack - mean) ** 2, axis=(0, 2)) / (n - 1)
        # unbiased per direction (may be negative where the coherent part is nil: not clipped
        # before integrating, else the noise of a small ensemble would count as coherent)
        coh = np.sum(np.abs(mean) ** 2, axis=1) - variance / n  # 1/sr
        total = np.mean(np.sum(np.abs(stack) ** 2, axis=2), axis=0)
        r_coh = max(float(w @ coh), 0.0)
        r_diffuse = max(float(w @ total) - r_coh, 0.0)
        cos_o = np.clip(-d[:, 2], 0.0, 1.0)
        dphi = _fold(np.arctan2(d[:, 1], d[:, 0]))
        f = _binned(
            np.arccos(cos_o), dphi, (total - coh) / np.maximum(cos_o, 1e-12), w * cos_o, te, pe
        )
        area = mt.bin_weights(te, pe)
        out_power = float(np.sum(f * area))
        if out_power > 0:
            f *= r_diffuse / out_power  # the power of the runs exactly
        j, li = thetas.index(theta), wavelengths.index(wl)
        weight = 1.0 / len(pols)  # unpolarised: the mean over s and p
        coherent[j, li] += weight * r_coh
        brdf[j, li] += weight * f
    zero = np.zeros_like(coherent)
    lam = np.array(wavelengths) * 1e6  # µm
    scattered = np.einsum("jlkp,kp->jl", brdf, mt.bin_weights(te, pe))
    return mt.Bsdf(
        lam,
        np.deg2rad(thetas),
        te,
        pe,
        coherent,
        zero,
        np.clip(1 - coherent - scattered, 0.0, None),
        brdf=brdf,
        provenance={
            "producer": "specklebem",
            "rtt_fusion": __version__,
            "adapter": ADAPTER_VERSION,
            "parameters": json.dumps(
                {k: job[k] for k in ("sigma_m", "Lc_m", "L_m", "h_m", "seeds", "polarizations")},
                sort_keys=True,
            ),
            "fingerprint": str(job.get("fingerprint", "")),
            "realisations": str(len(job["seeds"])),
        },
    )
