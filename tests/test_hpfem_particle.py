"""hp-FEM for birefringent particles (Raytatouille Fusion ADR 0011, stage M4b): the Lebedev rules,
the job and its script, reading results back – without hp-FEM; the rigorous comparisons (Mie,
the Rayleigh limit of a uniaxial sphere) run with hp-FEM and RTT_HEAVY=1 (minutes and GB: a
server)."""

from __future__ import annotations

import json
import math
import os
from pathlib import Path

import numpy as np
import pytest

from rtt_fusion import material as mt
from rtt_fusion.adapters import hpfem_particle as hp


def index(n: complex) -> mt.RefractiveIndex:
    return mt.RefractiveIndex(np.array([0.2, 0.9]), np.full(2, n.real), np.full(2, n.imag))


@pytest.mark.parametrize(("count", "degree"), [(6, 3), (14, 5), (26, 7)])
def test_lebedev_rules_integrate_polynomials_exactly(count: int, degree: int) -> None:
    dirs, w = hp.lebedev(count)
    assert w.sum() == pytest.approx(1.0, abs=1e-14)
    assert np.allclose(np.linalg.norm(dirs, axis=1), 1.0)

    # mean of x^a y^b z^c over the sphere: 0 unless all even, else
    # (a-1)!!(b-1)!!(c-1)!! / ((a+b+c+1)!!)
    def dfact(n: int) -> int:
        return 1 if n <= 0 else n * dfact(n - 2)

    for a in range(degree + 1):
        for b in range(degree + 1 - a):
            for c in range(degree + 1 - a - b):
                got = float(w @ (dirs[:, 0] ** a * dirs[:, 1] ** b * dirs[:, 2] ** c))
                exact = 0.0
                if a % 2 == b % 2 == c % 2 == 0:
                    exact = dfact(a - 1) * dfact(b - 1) * dfact(c - 1) / dfact(a + b + c + 1)
                assert got == pytest.approx(exact, abs=1e-14), (a, b, c)
    with pytest.raises(ValueError, match="Lebedev"):
        hp.lebedev(10)


def uniaxial_job(**kw: object) -> hp.ParticleJob:
    c, s = math.cos(0.3), math.sin(0.3)
    axes = ((c, -s, 0.0), (s, c, 0.0), (0.0, 0.0, 1.0))
    args: dict[str, object] = {"axes": axes, "orientations": 6, "cells": 1, "order": 2}
    args.update(kw)
    return hp.ParticleJob(
        (index(1.66 + 0.0j), index(1.66 + 0.0j), index(1.49 + 0.001j)),
        1.5,
        0.12,
        (0.45, 0.55),
        **args,  # type: ignore[arg-type]
    )


def test_the_job_carries_the_tensor_in_the_particle_frame(tmp_path: Path) -> None:
    job = uniaxial_job()
    folder = hp.write_job(job, tmp_path / "job")
    d = json.loads((folder / "job.json").read_text())
    assert d["format"] == hp.JOB_FORMAT and d["fingerprint"] == job.fingerprint()
    eps = np.array(d["cases"][0]["eps_re"]) + 1j * np.array(d["cases"][0]["eps_im"])
    assert np.allclose(eps, eps.T)  # symmetric
    assert list(np.sort(np.linalg.eigvals(eps).real)) == pytest.approx(
        sorted([1.66**2, 1.66**2, (1.49 + 0.001j).real ** 2 - 0.001**2]), rel=1e-9
    )
    assert [c["lossless"] for c in d["cases"]] == [False, False]
    assert d["radius_m"] == pytest.approx(0.12e-6) and len(d["directions"]) == 6
    compile((folder / hp.SCRIPT).read_text(), hp.SCRIPT, "exec")  # the script is valid Python
    assert "def _solve_wavelength" in (folder / hp.SCRIPT).read_text()
    assert hp.status(folder) == (0, 2)
    with pytest.raises(ValueError, match="2 of 2 wavelengths"):
        hp.particle_from_runs(folder)
    with pytest.raises(ValueError, match="three"):
        hp.ParticleJob((index(1.6), index(1.5)), 1.5, 0.1, (0.55,))  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="rotation"):
        uniaxial_job(axes=((1.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)))


def test_results_come_back_as_a_particle(tmp_path: Path) -> None:
    """Results as the script writes them (here made up: a Rayleigh pattern) → ParticleScatter."""
    job = uniaxial_job()
    folder = hp.write_job(job, tmp_path / "job")
    d = json.loads((folder / "job.json").read_text())
    x, wx = np.polynomial.legendre.leggauss(31)
    for i, case in enumerate(d["cases"]):
        intensity = (1 + i) * 1e-15 * (1 + x**2)  # m²/sr
        sca = 2 * math.pi * float(wx @ intensity)
        res = {
            "wavelength_m": case["wavelength_m"],
            "mu": x.tolist(),
            "mu_weights": wx.tolist(),
            "intensity_m2_sr": intensity.tolist(),
            "sigma_ext_m2": 1.25 * sca,
            "sigma_sca_m2": sca,
            "dofs": 1000,
            "fingerprint": d["fingerprint"],
        }
        out = folder / "cases" / case["folder"]
        out.mkdir(parents=True)
        (out / "result.json").write_text(json.dumps(res))
    assert hp.status(folder) == (2, 2)
    p = hp.particle_from_runs(folder, fingerprint=job.fingerprint())
    assert list(p.wavelength) == [0.45, 0.55]
    with pytest.raises(ValueError, match="another job"):
        hp.particle_from_runs(folder, fingerprint=uniaxial_job(order=3).fingerprint())
    assert p.sigma_sca[1] == pytest.approx(2 * p.sigma_sca[0], rel=1e-12)
    assert p.sigma_abs == pytest.approx(0.25 * p.sigma_sca, rel=1e-12)  # σ_ext − σ_sca
    # (linear between the 31 Gauss nodes onto the 181 cosines of the phase function)
    assert p.phase[0] == pytest.approx(3 / (16 * math.pi) * (1 + p.mu**2), rel=5e-3)
    assert p.volume == pytest.approx(4 / 3 * math.pi * (0.12e-3) ** 3)
    assert p.sigma_sca[0] == pytest.approx(2 * math.pi * float(wx @ (1e-15 * (1 + x**2))) * 1e6)
    other = json.loads((folder / "cases" / "l450nm" / "result.json").read_text())
    other["fingerprint"] = "0" * 16
    (folder / "cases" / "l450nm" / "result.json").write_text(json.dumps(other))
    with pytest.raises(ValueError, match="another job"):
        hp.particle_from_runs(folder)


HEAVY = os.environ.get("RTT_HEAVY") == "1"


def _hpfem() -> bool:
    try:
        import hpfem
    except ImportError:
        return False
    return hasattr(hpfem, "FarField3D") and hasattr(hpfem, "ScatteringOperator3D")


@pytest.mark.skipif(not (HEAVY and _hpfem()), reason="hp-FEM runs: RTT_HEAVY=1 (a server)")
def test_an_isotropic_sphere_against_mie() -> None:
    """hp-FEM's Mie validation sphere (n = 2, ka = 2) with two cells per radius and p = 3: the
    scattering cross section and the asymmetry within 1 %, averaged over six orientations."""
    a = 0.1
    lam = 2 * math.pi * a / 2.0
    n = index(2.0 + 0.0j)
    job = hp.ParticleJob((n, n, n), 1.0, a, (lam,), orientations=6, cells=2, order=3)
    p = hp.particle_scatter(job)
    m = mt.mie_particle(n, 1.0, a * 1e-3, [lam])
    assert p.sigma_sca[0] == pytest.approx(m.sigma_sca[0], rel=0.01)
    g = [2 * math.pi * np.trapezoid(q.phase[0] * q.mu, q.mu) for q in (p, m)]
    assert g[0] == pytest.approx(g[1], abs=0.01)
    assert p.sigma_abs[0] == 0.0


@pytest.mark.skipif(not (HEAVY and _hpfem()), reason="hp-FEM runs: RTT_HEAVY=1 (a server)")
def test_a_small_uniaxial_sphere_is_the_three_sphere_average() -> None:
    """ka ≈ 0.5 (nearly Rayleigh), strongly birefringent and absorbing: hp-FEM over 26
    orientations against material.birefringent_particle (exact in the Rayleigh limit) within 3 %."""
    n_o, n_e = index(1.7 + 0.01j), index(2.4 + 0.03j)
    a, lam = 0.05, 0.6
    job = hp.ParticleJob((n_o, n_o, n_e), 1.0, a, (lam,), orientations=26, cells=2, order=3)
    p = hp.particle_scatter(job)
    q = mt.birefringent_particle([n_o, n_o, n_e], 1.0, a * 1e-3, [lam])
    assert p.sigma_sca[0] == pytest.approx(q.sigma_sca[0], rel=0.03)
    assert p.sigma_abs[0] == pytest.approx(q.sigma_abs[0], rel=0.05)
