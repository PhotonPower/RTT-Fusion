"""Rough surfaces in the material chain (Raytatouille Fusion ADR 0011, stage M3a): refractive
index, topography and the Rayleigh–Rice approximation of the scattering.

Reference values: Fresnel at normal incidence |(n − 1)/(n + 1)|², the normalisation of a power
spectral density ∫ S d²f = σ², a synthetic random surface of known statistics, the total
integrated scatter of a slightly rough surface TIS = R₀ (4πσ/λ)² (Davies 1954, for σ ≪ λ and a
correlation length well above λ) and reciprocity."""

from __future__ import annotations

import math

import numpy as np
import pytest

from rtt_fusion import material as mt
from rtt_fusion.graph.model import data_out

WAVELENGTH = np.array([0.5, 0.6])  # µm


def test_fresnel_at_normal_incidence() -> None:
    for n, k in ((1.5, 0.0), (0.13, 3.0)):
        nk = mt.RefractiveIndex(WAVELENGTH, np.full(2, n), np.full(2, k))
        expected = abs((complex(n, k) - 1) / (complex(n, k) + 1)) ** 2
        assert nk.reflectance(WAVELENGTH, 0.0) == pytest.approx([expected, expected], rel=1e-12)
    with pytest.raises(ValueError):
        mt.RefractiveIndex(WAVELENGTH, np.array([1.5, -1.0]), np.zeros(2))


@pytest.mark.parametrize("kind", ["gaussian", "exponential"])
def test_psd_integrates_to_the_variance(kind: str) -> None:
    topo = mt.Topography(kind=kind, rms=2e-6, correlation=1e-3)  # 2 nm, 1 µm (in mm)
    f = np.linspace(0.0, 400.0 / topo.correlation, 400_001)  # 1/mm
    integral = np.trapezoid(topo.psd(f) * 2 * math.pi * f, f)
    assert integral == pytest.approx(topo.rms**2, rel=2e-3 if kind == "exponential" else 1e-9)


def test_a_height_map_gives_its_statistics_back() -> None:
    sigma, ell, pitch, n = 3e-6, 2e-3, 2e-4, 512  # mm: 3 nm, 2 µm, 0.2 µm, 102 µm square
    rng = np.random.default_rng(1)
    f = np.fft.fftfreq(n, pitch)
    fx, fy = np.meshgrid(f, f, indexing="ij")
    reference = mt.Topography(kind="gaussian", rms=sigma, correlation=ell)
    # spectral synthesis: E|H_k|² = N⁴ S(f_k) Δf² gives Var h = Σ S Δf² = σ² (ifft2: 1/N²)
    amplitude = n * np.sqrt(reference.psd(np.hypot(fx, fy))) / (n * pitch)
    noise = np.fft.fft2(rng.standard_normal((n, n)))
    heights = np.real(np.fft.ifft2(noise * amplitude))
    topo = mt.Topography(heights=heights, pitch=pitch)
    assert topo.rms == pytest.approx(sigma, rel=0.08)
    low = np.array([0.5, 1.0, 2.0]) / (math.pi * ell)  # 1/mm, where the spectrum is well resolved
    assert topo.psd(low) == pytest.approx(reference.psd(low), rel=0.25)


def test_rayleigh_rice_scatters_the_total_integrated_scatter() -> None:
    lam = 0.5  # µm
    sigma = 0.002 * lam * 1e-3  # mm: σ = λ / 500
    topo = mt.Topography(kind="gaussian", rms=sigma, correlation=6 * lam * 1e-3)
    nk = mt.RefractiveIndex(np.array([lam]), np.array([0.13]), np.array([3.0]))  # silver-like
    b = mt.rayleigh_rice(
        nk,
        topo,
        [lam],
        np.deg2rad([0.0, 20.0]),
        np.deg2rad(np.linspace(0, 90, 181)),
        np.deg2rad(np.linspace(0, 180, 181)),
    )
    r0 = nk.reflectance([lam], 0.0)[0]
    tis = r0 * (4 * math.pi * sigma / (lam * 1e-3)) ** 2
    assert b.scattered_reflectance()[0, 0] == pytest.approx(tis, rel=0.02)
    # the coherent part loses what the surface scatters (Debye–Waller)
    assert b.reflectance[0, 0] == pytest.approx(
        r0 * math.exp(-((4 * math.pi * sigma / (lam * 1e-3)) ** 2))
    )
    assert b.transmittance.max() == 0.0  # absorbing: what enters is absorbed
    b.check(tol=1e-3)


def test_rayleigh_rice_is_reciprocal_and_transmits_into_a_dielectric() -> None:
    lam = 0.6
    topo = mt.Topography(kind="exponential", rms=5e-6, correlation=1e-3)
    nk = mt.RefractiveIndex(np.array([lam]), np.array([1.5]), np.array([0.0]))
    a, b = math.radians(20.0), math.radians(50.0)
    f_ab = mt.rayleigh_rice_brdf(nk, topo, lam, a, b, 0.3)
    f_ba = mt.rayleigh_rice_brdf(nk, topo, lam, b, a, 0.3)
    assert f_ab == pytest.approx(f_ba, rel=1e-12)
    bsdf = mt.rayleigh_rice(
        nk,
        topo,
        [lam],
        np.deg2rad([0.0, 30.0]),
        np.deg2rad(np.linspace(0, 90, 46)),
        np.deg2rad(np.linspace(0, 180, 37)),
    )
    assert bsdf.index_behind is not None and bsdf.index_behind.at([lam])[0] == pytest.approx(1.5)
    assert bsdf.transmittance[0, 0] == pytest.approx(1 - 0.04, rel=1e-12)
    bsdf.check()


def test_nk_and_topography_are_data_types_of_the_workflow() -> None:
    assert data_out("nk", "nk").accepts == frozenset({"nk"})
    assert data_out("topography", "topography").accepts == frozenset({"topography"})
