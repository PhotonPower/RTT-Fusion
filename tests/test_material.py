"""Material data for the path tracer chain (CAD ADR 0011, stage M1): spectra and BSDFs.

Reference values: closed forms (∫ cos dω over the hemisphere = π, the Lambertian albedo), a
microfacet integral by an independent quadrature (half-vector parametrisation instead of bins),
and the energy balance."""

from __future__ import annotations

import math

import numpy as np
import pytest

from rtt_fusion import material as mt
from rtt_fusion._types import FloatArray

THETA_IN = np.deg2rad([0.0, 30.0, 60.0])
THETA_EDGES = np.deg2rad(np.linspace(0.0, 90.0, 46))
PHI_EDGES = np.deg2rad(np.linspace(0.0, 180.0, 37))
WAVELENGTH = np.array([0.45, 0.55, 0.65])


def test_spectrum_is_linear_inside_and_constant_outside() -> None:
    s = mt.Spectrum(np.array([0.4, 0.6]), np.array([1.0, 3.0]))
    assert s.at(np.array([0.3, 0.5, 0.7])) == pytest.approx([1.0, 2.0, 3.0])
    with pytest.raises(ValueError):
        mt.Spectrum(np.array([0.6, 0.4]), np.array([1.0, 3.0]))  # not increasing


def test_bin_weights_add_up_to_pi() -> None:
    w = mt.bin_weights(THETA_EDGES, PHI_EDGES)
    assert w.shape == (45, 36)
    assert w.sum() == pytest.approx(math.pi, rel=1e-14)


def test_lambert_reflects_its_albedo_at_every_incidence() -> None:
    b = mt.lambert(0.7, WAVELENGTH, THETA_IN, THETA_EDGES, PHI_EDGES)
    assert b.scattered_reflectance() == pytest.approx(np.full((3, 3), 0.7), rel=1e-13)
    assert b.balance() == pytest.approx(np.ones((3, 3)), rel=1e-13)
    b.check()


def _ggx_albedo(f0: float, alpha: float, theta: float, n: int = 1500) -> float:
    """Directional albedo of the GGX conductor (Schlick, separable Smith G) by a quadrature over
    the half vector: ∫ f cos θo dωo = ∫ F D G1(o) G1(i) / (4 cos θi) |dωo/dωh| dωh with
    dωo = 4 (o·h) dωh."""
    wi = np.array([math.sin(theta), 0.0, math.cos(theta)])
    th = (np.arange(n) + 0.5) / n * (math.pi / 2)
    ph = (np.arange(2 * n) + 0.5) / (2 * n) * (2 * math.pi)
    t, p = np.meshgrid(th, ph, indexing="ij")
    h = np.stack([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)], axis=-1)
    ih = h @ wi
    wo = 2 * ih[..., None] * h - wi
    co = wo[..., 2]
    d = alpha**2 / (math.pi * (h[..., 2] ** 2 * (alpha**2 - 1) + 1) ** 2)

    def g1(c: FloatArray) -> FloatArray:
        c = np.abs(c)
        return np.asarray(2 * c / (c + np.sqrt(alpha**2 + (1 - alpha**2) * c * c)))

    fresnel = f0 + (1 - f0) * (1 - np.clip(ih, 0, 1)) ** 5
    ok = (co > 0) & (ih > 0)
    integrand = np.where(ok, fresnel * d * g1(co) * g1(np.array(wi[2])) * ih / wi[2], 0.0)
    dwh = np.sin(t) * (math.pi / 2 / n) * (2 * math.pi / (2 * n))
    return float((integrand * dwh).sum())


def test_ggx_conductor_matches_an_independent_quadrature() -> None:
    b = mt.ggx_conductor(0.9, 0.5, WAVELENGTH, THETA_IN, THETA_EDGES, PHI_EDGES)
    for j, theta in enumerate(THETA_IN):
        ref = _ggx_albedo(0.9, 0.25, float(theta))
        assert b.scattered_reflectance()[j, 0] == pytest.approx(ref, rel=2e-3)
    assert b.balance() == pytest.approx(np.ones((3, 3)), rel=1e-12)  # the loss is absorbed


def test_check_rejects_energy_out_of_balance() -> None:
    b = mt.lambert(0.7, WAVELENGTH, THETA_IN, THETA_EDGES, PHI_EDGES)
    bad = mt.Bsdf(
        wavelength=b.wavelength,
        theta_in=b.theta_in,
        theta_edges=b.theta_edges,
        phi_edges=b.phi_edges,
        reflectance=b.reflectance,
        transmittance=b.transmittance,
        absorptance=b.absorptance * 0.5,
        brdf=b.brdf,
    )
    with pytest.raises(ValueError, match="energy"):
        bad.check()
    bad.check(tol=0.2)


def test_transmission_needs_the_index_behind() -> None:
    zeros = np.zeros((3, 3))
    with pytest.raises(ValueError, match="index_behind"):
        mt.Bsdf(
            wavelength=WAVELENGTH,
            theta_in=THETA_IN,
            theta_edges=THETA_EDGES,
            phi_edges=PHI_EDGES,
            reflectance=zeros + 0.04,
            transmittance=zeros + 0.96,
            absorptance=zeros,
        )


def test_file_round_trip_is_exact(tmp_path: object) -> None:
    b = mt.ggx_conductor(
        mt.Spectrum(WAVELENGTH, np.array([0.5, 0.7, 0.9])),
        0.3,
        WAVELENGTH,
        THETA_IN,
        THETA_EDGES,
        PHI_EDGES,
    )
    path = f"{tmp_path}/brushed.bsdf"
    mt.save(b, path)
    c = mt.load(path)
    assert isinstance(c, mt.Bsdf)
    assert c.brdf is not None and b.brdf is not None
    assert np.array_equal(c.brdf, b.brdf)
    assert np.array_equal(c.absorptance, b.absorptance)
    assert c.provenance == b.provenance


def test_resample_keeps_the_power_of_each_incidence() -> None:
    b = mt.ggx_conductor(0.9, 0.4, WAVELENGTH, THETA_IN, THETA_EDGES, PHI_EDGES, sub=4)
    finer = mt.resample(
        b,
        theta_edges=np.deg2rad(np.linspace(0, 90, 61)),
        phi_edges=np.deg2rad(np.linspace(0, 180, 25)),
    )
    assert finer.brdf is not None and finer.brdf.shape == (3, 3, 60, 24)
    assert finer.scattered_reflectance() == pytest.approx(b.scattered_reflectance(), rel=1e-12)
    same = mt.resample(b)
    assert same.brdf is not None and b.brdf is not None
    assert np.allclose(same.brdf, b.brdf, rtol=1e-13, atol=0)
    # between the incidence angles and wavelengths: linear
    mid = mt.resample(b, wavelength=[0.5], theta_in=np.deg2rad([15.0]))
    expected = 0.25 * b.scattered_reflectance()[:2, :2].sum()
    assert mid.scattered_reflectance()[0, 0] == pytest.approx(expected, rel=1e-12)


def test_mix_is_linear_and_resamples_the_second() -> None:
    a = mt.lambert(0.2, WAVELENGTH, THETA_IN, THETA_EDGES, PHI_EDGES)
    coarse = mt.lambert(
        0.8,
        np.array([0.4, 0.7]),
        np.deg2rad([0.0, 45.0]),
        np.deg2rad(np.linspace(0, 90, 10)),
        np.deg2rad(np.linspace(0, 180, 7)),
    )
    m = mt.mix(a, coarse, 0.25)
    assert m.scattered_reflectance() == pytest.approx(np.full((3, 3), 0.35), rel=1e-12)
    assert m.balance() == pytest.approx(np.ones((3, 3)), rel=1e-12)
    m.check()
    with pytest.raises(ValueError):
        mt.mix(a, coarse, 1.5)


def test_mix_refuses_two_media_behind() -> None:
    z = np.zeros((3, 3))

    def clear(n: float) -> mt.Bsdf:
        return mt.Bsdf(
            WAVELENGTH,
            THETA_IN,
            THETA_EDGES,
            PHI_EDGES,
            z + 0.04,
            z + 0.96,
            z,
            index_behind=mt.Spectrum(WAVELENGTH, np.full(3, n)),
        )

    assert mt.mix(clear(1.5), clear(1.5), 0.5).transmittance == pytest.approx(z + 0.96)
    with pytest.raises(ValueError, match="different index"):
        mt.mix(clear(1.5), clear(1.7), 0.5)


def test_bsdf_is_a_data_type_of_the_workflow() -> None:
    from rtt_fusion.graph.model import data_in, data_out

    assert data_out("bsdf", "bsdf").accepts == frozenset({"bsdf"})
    assert data_in("base", "bsdf").accepts == frozenset({"bsdf"})
