"""SpeckleBem rough-surface BSDFs from server runs (Raytatouille Fusion ADR 0011, stage M3b).

SpeckleBem itself is not needed: result folders with a known answer – a coherent lobe of given
reflectance around the mirror direction plus a Lambertian incoherent part with a random phase per
realisation – must give that reflectance and that albedo back (the separation |⟨F⟩|² − s²/N and
the normalisation D = |F|²/(2 η0 P)); a stand-in package with SpeckleBem's API runs the written
script end to end. Conventions: ε conjugated (exp(+jωt)), reflection hemisphere k_z < 0, the
mirror direction at φ = 0."""

from __future__ import annotations

import json
import math
import subprocess
import sys
import textwrap
from pathlib import Path

import numpy as np
import pytest

from rtt_fusion import material as mt
from rtt_fusion._types import FloatArray
from rtt_fusion.adapters import specklebem_rough as sr

SILVER = mt.RefractiveIndex(np.array([0.5]), np.array([0.13]), np.array([3.0]))
SURFACE = mt.Topography(kind="gaussian", rms=20e-6, correlation=1e-3)
ETA0, P_INC = 376.73, 2.5e-12


def job(seeds: int = 40, thetas: tuple[float, ...] = (0.0, 30.0)) -> sr.RoughJob:
    return sr.RoughJob(SILVER, SURFACE, (0.5,), thetas, tuple(range(1, seeds + 1)), patch=8e-3)


def grid(n_theta: int = 60, n_phi: int = 120) -> tuple[FloatArray, FloatArray]:
    """SpeckleBem's reflection grid: Gauss–Legendre in θ from −z, φ from +x; weights in sr."""
    x, wx = np.polynomial.legendre.leggauss(n_theta)
    theta = (x + 1) * math.pi / 4
    wt = wx * math.pi / 4 * np.sin(theta)
    phi = 2 * math.pi * np.arange(n_phi) / n_phi
    t, p = np.meshgrid(theta, phi, indexing="ij")
    dirs = np.stack([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), -np.cos(t)], axis=-1).reshape(
        -1, 3
    )
    weights = np.repeat(wt, n_phi) * 2 * math.pi / n_phi
    return dirs, weights


def synthetic_runs(folder: Path, j: sr.RoughJob, r_coherent: float, albedo: float) -> None:
    """Result folders: a coherent Gaussian lobe (1/e half-width 4°) of reflectance r_coherent at
    the mirror direction of each θi, and an incoherent Lambertian part of albedo `albedo`."""
    d = json.loads((folder / "job.json").read_text())
    dirs, weights = grid()
    rng = np.random.default_rng(7)
    for c in sr.cases(d):
        ti = math.radians(c["theta_deg"])
        mirror = np.array([math.sin(ti), 0.0, -math.cos(ti)])
        angle = np.arccos(np.clip(dirs @ mirror, -1, 1))
        lobe = np.exp(-((angle / math.radians(4)) ** 2))
        lobe *= math.sqrt(r_coherent / float(weights @ lobe**2))  # Σ w |F'|² = r_coherent
        cos_o = -dirs[:, 2]
        amp = np.sqrt(albedo * cos_o / math.pi)  # D = ρ cos θ / π: Lambertian
        phase = np.exp(2j * math.pi * rng.random((len(dirs), 3))) / math.sqrt(3)
        f_prime = lobe[:, None] * np.array([1.0, 0.0, 0.0]) + amp[:, None] * phase
        out = folder / "cases" / c["folder"]
        out.mkdir(parents=True)
        np.save(out / "far_dirs.npy", dirs)
        np.save(out / "far_weights.npy", weights)
        np.save(out / "far_F.npy", f_prime * math.sqrt(2 * ETA0 * P_INC))
        (out / "meta.json").write_text(json.dumps({"eta0": ETA0, "P_inc": P_INC}))


def test_job_converts_to_specklebem(tmp_path: Path) -> None:
    j = job()
    sr.write_job(j, tmp_path)
    d = json.loads((tmp_path / "job.json").read_text())
    eps = complex(0.13, 3.0) ** 2
    assert d["materials"][0]["eps_im"] == pytest.approx(-eps.imag)  # exp(+jωt): Im ε ≤ 0
    assert d["materials"][0]["eps_im"] < 0
    assert d["materials"][0]["wavelength_m"] == pytest.approx(5e-7)
    assert d["sigma_m"] == pytest.approx(20e-9) and d["L_m"] == pytest.approx(8e-6)
    assert d["h_m"] == pytest.approx(5e-8)  # λ/10
    assert len(sr.cases(d)) == 1 * 40 * 2 * 2
    compile((tmp_path / sr.SCRIPT).read_text(), sr.SCRIPT, "exec")
    with pytest.raises(ValueError, match="Gaussian"):
        sr.RoughJob(
            SILVER,
            mt.Topography(kind="exponential", rms=1e-6, correlation=1e-3),
            (0.5,),
            (0.0,),
            (1, 2),
        )
    with pytest.raises(ValueError, match="two different"):
        sr.RoughJob(SILVER, SURFACE, (0.5,), (0.0,), (1,))


def test_runs_give_the_coherent_part_and_the_albedo_back(tmp_path: Path) -> None:
    j = job()
    sr.write_job(j, tmp_path)
    synthetic_runs(tmp_path, j, r_coherent=0.6, albedo=0.3)
    b = sr.bsdf_from_runs(tmp_path, fingerprint=j.fingerprint())
    assert b.wavelength.tolist() == [0.5] and np.rad2deg(b.theta_in).tolist() == pytest.approx(
        [0.0, 30.0]
    )
    assert b.reflectance[:, 0] == pytest.approx([0.6, 0.6], rel=0.03)
    assert b.scattered_reflectance()[:, 0] == pytest.approx([0.3, 0.3], rel=0.03)
    assert b.transmittance.max() == 0.0
    b.check(tol=1e-9)  # what is not reflected is absorbed
    # Lambertian: the same f in every bin (away from the coherent lobe and the grazing rim)
    assert b.brdf is not None
    f = b.brdf[1, 0, 10:35, 10:]
    assert f.mean() == pytest.approx(0.3 / math.pi, rel=0.05) and f.std() / f.mean() < 0.2


def test_missing_runs_and_another_job_are_refused(tmp_path: Path) -> None:
    j = job(seeds=3)
    sr.write_job(j, tmp_path)
    with pytest.raises(ValueError, match="missing"):
        sr.bsdf_from_runs(tmp_path)
    synthetic_runs(tmp_path, j, 0.5, 0.2)
    other = sr.RoughJob(
        SILVER,
        mt.Topography(kind="gaussian", rms=30e-6, correlation=1e-3),
        (0.5,),
        (0.0, 30.0),
        (1, 2, 3),
    )
    with pytest.raises(ValueError, match="another job"):
        sr.bsdf_from_runs(tmp_path, fingerprint=other.fingerprint())


STAND_IN = '''
"""A stand-in with SpeckleBem's Python API: far fields from the seed, no physics."""
import math
import numpy as np
__version__ = "stand-in"
class Material:
    def __init__(self, eps_r):
        assert eps_r.imag <= 0, "exp(+jwt): passive media have Im eps <= 0"
        self.eps = eps_r
class _Vac:
    def wave_impedance(self, omega):
        return complex(376.73, 0.0)
def vacuum():
    return _Vac()
class _Box:
    beam_waist_fraction = 0.25
    def kwargs(self):
        return {}
def rough_surface_box_params(obj, bg, wl, sigma, h):
    return _Box()
class _Mesh:
    def __init__(self, seed):
        self.seed = seed
        self.vertices = np.array([[4e-6, 4e-6, 0.0], [-4e-6, -4e-6, 0.0]])
class RoughSurface:
    def __init__(self, L, sigma, Lc, mesh_size, seed, **kw):
        assert seed > 0
        self.mesh = _Mesh(seed)
def check_beam_waist(L, waist, incidence_angle=0.0, max_fraction=0.25):
    assert waist <= L * math.cos(incidence_angle) * max_fraction + 1e-18
class AngularSpectrumBeam:
    def __init__(self, wavelength, waist, polarization, incidence_angle, region_radius):
        self.omega = 2 * math.pi * 299792458.0 / wavelength
        self.theta = incidence_angle
class _Res:
    iterations, converged = 7, True
class _Grid:
    def __init__(self, n_theta, n_phi):
        x, wx = np.polynomial.legendre.leggauss(n_theta)
        t = (x + 1) * math.pi / 4
        wt = wx * math.pi / 4 * np.sin(t)
        p = 2 * math.pi * np.arange(n_phi) / n_phi
        tt, pp = np.meshgrid(t, p, indexing="ij")
        st, ct = np.sin(tt), np.cos(tt)
        self.directions = np.stack([st * np.cos(pp), st * np.sin(pp), -ct], -1).reshape(-1, 3)
        self.weights = np.repeat(wt, n_phi) * 2 * math.pi / n_phi
def hemisphere_grid(side, n_theta, n_phi):
    assert side == -1
    return _Grid(n_theta, n_phi)
class Simulation:
    assemblies = 0
    def __init__(self, mesh, beam, object, compression):
        Simulation.assemblies += 1
        self.mesh, self.beam = mesh, beam
    def set_excitation(self, beam):
        self.beam = beam
    def solve(self, tol, max_iter):
        return _Res()
    def incident_power(self):
        return 1e-12
    def far_field(self, dirs):
        rng = np.random.default_rng(self.mesh.seed)
        phase = np.exp(2j * math.pi * rng.random((len(dirs), 3))) / math.sqrt(3)
        amp = np.sqrt(0.4 * -dirs[:, 2] / math.pi * 2 * 376.73 * 1e-12)
        return amp[:, None] * phase
'''


def test_the_script_runs_with_specklebems_api(tmp_path: Path) -> None:
    fake = tmp_path / "fake"
    (fake / "specklebem").mkdir(parents=True)
    (fake / "specklebem" / "__init__.py").write_text(textwrap.dedent(STAND_IN))
    j = sr.RoughJob(SILVER, SURFACE, (0.5,), (0.0, 20.0), (1, 2, 3, 4), far_grid=(30, 60))
    folder = sr.write_job(j, tmp_path / "job")
    env = {"PYTHONPATH": str(fake), "PATH": "/usr/bin:/bin"}
    run = subprocess.run(
        [sys.executable, str(folder / sr.SCRIPT)], capture_output=True, text=True, env=env
    )
    assert run.returncode == 0, run.stderr
    assert run.stdout.count(" it, R = ") == 16
    b = sr.bsdf_from_runs(folder, fingerprint=j.fingerprint())
    assert b.scattered_reflectance()[:, 0] == pytest.approx([0.4, 0.4], rel=0.06)
    # a second start skips the finished cases; a STOP file stops before the next surface
    again = subprocess.run(
        [sys.executable, str(folder / sr.SCRIPT)], capture_output=True, text=True, env=env
    )
    assert again.returncode == 0 and " it, R = " not in again.stdout
    meta = json.loads(
        (
            folder
            / "cases"
            / sr.cases(json.loads((folder / "job.json").read_text()))[0]["folder"]
            / "meta.json"
        ).read_text()
    )
    assert meta["fingerprint"] == j.fingerprint() and meta["iterations"] == 7
