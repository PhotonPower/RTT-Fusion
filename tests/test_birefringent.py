"""Birefringent particles (Raytatouille Fusion ADR 0011, stage M4b): the approximation by three
isotropic Mie spheres, checked where it is exact – an isotropic crystal, and the Rayleigh limit
(closed form of the orientation-averaged tensor polarisability)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from rtt_fusion import material as mt


def index(n: complex) -> mt.RefractiveIndex:
    return mt.RefractiveIndex(np.array([0.4, 0.8]), np.full(2, n.real), np.full(2, n.imag))


def test_an_isotropic_crystal_is_the_mie_sphere() -> None:
    n = index(2.0 + 0.01j)
    a = mt.birefringent_particle([n, n, n], 1.5, 1.2e-4, [0.45, 0.55, 0.65])
    b = mt.mie_particle(n, 1.5, 1.2e-4, [0.45, 0.55, 0.65])
    assert a.sigma_sca == pytest.approx(b.sigma_sca, rel=1e-12)
    assert a.sigma_abs == pytest.approx(b.sigma_abs, rel=1e-12)
    assert np.allclose(a.phase, b.phase, rtol=1e-12, atol=0)


def test_the_rayleigh_limit_of_a_uniaxial_sphere() -> None:
    """σ_sca = (8π/3) k⁴ a⁶ ⟨|β|²⟩, σ_abs = 4π k a³ ⟨Im β⟩ with β_i = (m_i² − 1)/(m_i² + 2) and
    the orientation average ⟨·⟩ = mean over the principal axes; p = 3/(16π) (1 + μ²)."""
    n_host, a, wl = 1.5, 2e-6, 0.55  # 2 nm: x ≈ 0.034
    n_o, n_e = 2.0 + 0.02j, 2.6 + 0.05j  # calcite-like birefringence, exaggerated
    p = mt.birefringent_particle([index(n_o), index(n_o), index(n_e)], n_host, a, [wl])
    k = 2 * math.pi * n_host / (wl * 1e-3)
    beta = [((n / n_host) ** 2 - 1) / ((n / n_host) ** 2 + 2) for n in (n_o, n_o, n_e)]
    sca = 8 * math.pi / 3 * k**4 * a**6 * np.mean([abs(b) ** 2 for b in beta])
    ab = 4 * math.pi * k * a**3 * np.mean([b.imag for b in beta])
    assert p.sigma_sca[0] == pytest.approx(sca, rel=3e-3)
    assert p.sigma_abs[0] == pytest.approx(ab, rel=3e-3)
    assert p.phase[0] == pytest.approx(3 / (16 * math.pi) * (1 + p.mu**2), rel=3e-3)
    # the extraordinary axis counts once, the ordinary twice: between the two isotropic spheres
    only_o = mt.mie_particle(index(n_o), n_host, a, [wl]).sigma_sca[0]
    only_e = mt.mie_particle(index(n_e), n_host, a, [wl]).sigma_sca[0]
    assert p.sigma_sca[0] == pytest.approx((2 * only_o + only_e) / 3, rel=1e-12)


def test_three_indices_are_needed() -> None:
    with pytest.raises(ValueError, match="three"):
        mt.birefringent_particle([index(2.0), index(2.2)], 1.5, 1e-4, [0.55])
