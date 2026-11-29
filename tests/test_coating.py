"""Coatings of particles in a binder (Raytatouille Fusion ADR 0011, stage M4a): Mie particles and
the adding–doubling layer.

Reference values: the Mie series of tests/mie_reference.py (independent of every module); a clear
binder on a Lambertian substrate in closed form (Saunderson / Kubelka: T_in ρ (1 − r_i) /
(1 − ρ r_i), r_i the internal diffuse reflectance of the interface); energy conservation of a
lossless coating on a white substrate; and a Monte Carlo photon walk written here (Henyey–
Greenstein scattering, Fresnel interface with total internal reflection, Lambertian substrate)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest
from mie_reference import S12, mie_ab, qext

from rtt_fusion import coating as ct
from rtt_fusion import material as mt
from rtt_fusion._types import FloatArray

THETA_IN = np.deg2rad([0.0, 45.0])
THETA_EDGES = np.deg2rad(np.linspace(0, 90, 31))
PHI_EDGES = np.deg2rad(np.linspace(0, 180, 19))


def test_mie_particle_against_the_reference_series() -> None:
    tio2 = mt.RefractiveIndex(np.array([0.45, 0.65]), np.array([2.7, 2.5]), np.array([0.01, 0.0]))
    radius, n_host = 1.2e-4, 1.5  # mm: 120 nm in a binder of index 1.5
    p = mt.mie_particle(tio2, n_host, radius, [0.45, 0.65])
    for li, lam in enumerate((0.45, 0.65)):
        m = complex(tio2.at(lam)) / n_host
        x = 2 * math.pi * n_host * radius / (lam * 1e-3)
        n, a, b = mie_ab(m, x)
        q_sca = 2 / x**2 * float(np.sum((2 * n + 1) * (np.abs(a) ** 2 + np.abs(b) ** 2)))
        area = math.pi * radius**2
        assert p.sigma_sca[li] == pytest.approx(q_sca * area, rel=1e-9)
        assert p.sigma_abs[li] == pytest.approx((qext(m, x) - q_sca) * area, rel=1e-6)
        s1, s2 = S12(m, x, np.arccos(p.mu))
        shape = np.abs(s1) ** 2 + np.abs(s2) ** 2
        assert p.phase[li] / p.phase[li][-1] == pytest.approx(shape / shape[-1], rel=1e-8)
    assert 2 * math.pi * np.trapezoid(p.phase[0], p.mu) == pytest.approx(1.0, rel=1e-12)
    assert 0 < p.asymmetry()[1] < 1


def _r_internal(n: float) -> float:
    """Diffuse reflectance of the interface for Lambertian light from inside (2 ∫ F(μ) μ dμ)."""
    mu = np.linspace(0, 1, 200_001)
    sin_t = n * np.sqrt(1 - mu**2)
    ct_ = np.sqrt(np.clip(1 - sin_t**2, 0, None))
    with np.errstate(divide="ignore", invalid="ignore"):
        rs = (n * mu - ct_) / (n * mu + ct_)
        rp = (mu - n * ct_) / (mu + n * ct_)
    f = np.where(sin_t >= 1, 1.0, 0.5 * (rs**2 + rp**2))
    return float(2 * np.trapezoid(f * mu, mu))


def test_clear_binder_on_a_lambertian_substrate() -> None:
    n, rho = 1.5, 0.6
    binder = mt.RefractiveIndex(np.array([0.55]), np.array([n]), np.array([0.0]))
    b = ct.coating(binder, None, 0.0, 0.05, rho, THETA_IN, THETA_EDGES, PHI_EDGES)
    r_i = _r_internal(n)
    for j, theta in enumerate(THETA_IN):
        c = math.cos(theta)
        ct_ = math.sqrt(1 - (math.sin(theta) / n) ** 2)
        rs = (c - n * ct_) / (c + n * ct_)
        rp = (n * c - ct_) / (n * c + ct_)
        r0 = 0.5 * (rs**2 + rp**2)
        assert b.reflectance[j, 0] == pytest.approx(r0, rel=1e-12)
        expected = (1 - r0) * rho * (1 - r_i) / (1 - rho * r_i)
        assert b.scattered_reflectance()[j, 0] == pytest.approx(expected, rel=0.01)


def hg(g: float, sigma_sca: float, sigma_abs: float) -> mt.ParticleScatter:
    """Particles with a Henyey–Greenstein phase function (volume 1 mm³: the fraction is the
    number density)."""
    mu = np.linspace(-1, 1, 4001)
    p = (1 - g**2) / (4 * math.pi * (1 + g**2 - 2 * g * mu) ** 1.5)
    p /= 2 * math.pi * np.trapezoid(p, mu)
    return mt.ParticleScatter(
        np.array([0.55]),
        np.array([sigma_sca]),
        np.array([sigma_abs]),
        mu,
        p[None, :],
        1.0,
        np.array([1.5]),
    )


def test_a_lossless_coating_on_white_returns_everything() -> None:
    binder = mt.RefractiveIndex(np.array([0.55]), np.array([1.5]), np.array([0.0]))
    b = ct.coating(
        binder, hg(0.6, 20.0, 0.0), 0.1, 0.5, 1.0, THETA_IN, THETA_EDGES, PHI_EDGES
    )  # τ = 1
    assert b.reflectance[:, 0] + b.scattered_reflectance()[:, 0] == pytest.approx(
        [1.0, 1.0], abs=0.002
    )


def hg_turn(u: FloatArray, g: float, rng: np.random.Generator) -> FloatArray:
    """The directions u turned by Henyey–Greenstein scattering of asymmetry g."""
    xi = rng.random(u.shape[0])
    cos_t = (1 + g**2 - ((1 - g**2) / (1 - g + 2 * g * xi)) ** 2) / (2 * g)
    sin_t = np.sqrt(np.clip(1 - cos_t**2, 0, None))
    phi = 2 * math.pi * rng.random(u.shape[0])
    ux, uy, uz = u[:, 0], u[:, 1], u[:, 2]
    den = np.sqrt(np.clip(1 - uz**2, 1e-12, None))
    flat = np.abs(uz) > 0.99999
    nx = np.where(
        flat,
        sin_t * np.cos(phi),
        sin_t * (ux * uz * np.cos(phi) - uy * np.sin(phi)) / den + ux * cos_t,
    )
    ny = np.where(
        flat,
        sin_t * np.sin(phi),
        sin_t * (uy * uz * np.cos(phi) + ux * np.sin(phi)) / den + uy * cos_t,
    )
    nz = np.where(flat, np.sign(uz) * cos_t, -sin_t * np.cos(phi) * den + uz * cos_t)
    return np.asarray(np.stack([nx, ny, nz], axis=1))


def rough_event(
    k: FloatArray,
    n_from: float,
    n_other: float,
    alpha: float,
    rng: np.random.Generator,
    furnace: Any = None,
) -> tuple[FloatArray, FloatArray]:
    """A rough (GGX) interface hit by light propagating along k (local frame: normal +z towards
    the side it comes from, k_z < 0): microfacet normal h sampled from D(h) cos θ_h, reflected
    with the probability F(i·h), else refracted. Returns the new propagation directions (o_z > 0:
    reflected, o_z < 0: transmitted) and the weights |i·h| G1(i) G1(o) / (i_z h_z) (Walter et al.
    2007), divided by furnace(i_z) if given (their mean over h: then no light is lost)."""
    i = -k
    m = i.shape[0]
    xi, phi = rng.random(m), 2 * math.pi * rng.random(m)
    t = np.arctan(alpha * np.sqrt(xi / (1 - xi)))
    h = np.stack([np.sin(t) * np.cos(phi), np.sin(t) * np.sin(phi), np.cos(t)], axis=1)
    ih = np.sum(i * h, axis=1)
    eta = n_from / n_other
    f = ct.fresnel(np.clip(np.abs(ih), 0.0, 1.0), eta)
    reflect = rng.random(m) < f
    root = 1 - eta**2 * (1 - ih**2)
    o_r = 2 * ih[:, None] * h - i
    o_t = -eta * i + (eta * ih - np.sqrt(np.clip(root, 0.0, None)))[:, None] * h
    o = np.where(reflect[:, None], o_r, o_t)
    a2 = alpha * alpha

    def g1(v: FloatArray) -> FloatArray:
        vz2 = np.maximum(v[:, 2] ** 2, 1e-300)
        lam = np.sqrt(1 + a2 * np.clip(1 - vz2, 0.0, None) / vz2)
        return np.asarray(np.where(np.sum(v * h, axis=1) * v[:, 2] > 0, 2 / (1 + lam), 0.0))

    valid = (ih > 0) & np.where(reflect, o[:, 2] > 0, o[:, 2] < 0)
    w = np.where(valid, ih / (i[:, 2] * h[:, 2]), 0.0) * g1(i) * g1(o)
    if furnace is not None:
        w = w / furnace(i[:, 2])
    return o, w


def furnace_table(n_from: float, n_other: float, alpha: float) -> Any:
    """The mean weight of rough_event over h for 48 incident cosines (its own sampling): what a
    single microfacet bounce keeps; dividing by it gives the lossless interface."""
    rng = np.random.default_rng(11)
    cosines = np.linspace(0.01, 1.0, 48)
    means = []
    for c in cosines:
        k = np.tile([-math.sqrt(1 - c * c), 0.0, -c], (40_000, 1))
        means.append(rough_event(k, n_from, n_other, alpha, rng)[1].mean())
    table = np.array(means)
    return lambda c: np.interp(c, cosines, table)


def monte_carlo(
    theta: float,
    n: float,
    mu_s: float,
    mu_a: float,
    g: float,
    d: float,
    rho: float,
    photons: int = 200_000,
    seed: int = 4,
    metal: complex | None = None,
    alpha: float = 0.0,
) -> tuple[float, FloatArray]:
    """Diffusely reflected power (the coherent Fresnel part not included) and the escaping
    directions' cosines in vacuum, with their weights. alpha > 0: a rough top surface (GGX,
    lossless), its own reflection included."""
    rng = np.random.default_rng(seed)
    c0 = math.cos(theta)
    out_w, out_mu = [], []
    alive = np.ones(photons, dtype=bool)
    if alpha > 0:
        from_air, from_inside = furnace_table(1.0, n, alpha), furnace_table(n, 1.0, alpha)
        k0 = np.tile([math.sin(theta), 0.0, -c0], (photons, 1))  # local: air above
        o, w = rough_event(k0, 1.0, n, alpha, rng, from_air)
        back = o[:, 2] > 0
        out_w.append(w[back])
        out_mu.append(o[back, 2])
        alive &= ~back
        u = np.stack([o[:, 0], o[:, 1], -o[:, 2]], axis=1)  # layer frame: z downward
    else:
        r0 = float(ct.fresnel(np.array([c0]), 1 / n)[0])
        st = math.sin(theta) / n
        u = np.tile([st, 0.0, math.sqrt(1 - st**2)], (photons, 1))  # z downward
        w = np.full(photons, 1 - r0)
    z = np.zeros(photons)
    mu_t = mu_s + mu_a
    for _ in range(3000):
        idx = np.nonzero(alive)[0]
        if idx.size == 0:
            break
        step = -np.log(rng.random(idx.size)) / mu_t
        z_new = z[idx] + u[idx, 2] * step
        down = z_new > d
        up = z_new < 0
        inside = ~down & ~up
        # substrate: Lambertian, weight ρ – or a polished metal: mirrored, weight its Fresnel
        # reflectance from the binder
        k = idx[down]
        z[k] = d
        if metal is None:
            w[k] *= rho
            cos_l = np.sqrt(rng.random(k.size))
            phi = 2 * math.pi * rng.random(k.size)
            s = np.sqrt(1 - cos_l**2)
            u[k] = np.stack([s * np.cos(phi), s * np.sin(phi), -cos_l], axis=1)
        else:
            c_in = u[k, 2]
            ctm = np.sqrt(1 - (n / metal) ** 2 * (1 - c_in**2) + 0j)
            rs = (n * c_in - metal * ctm) / (n * c_in + metal * ctm)
            rp = (metal * c_in - n * ctm) / (metal * c_in + n * ctm)
            w[k] *= 0.5 * (np.abs(rs) ** 2 + np.abs(rp) ** 2)
            u[k, 2] = -u[k, 2]
        # top: part escapes, part is reflected back (total internal reflection included)
        k = idx[up]
        z[k] = 0.0
        if alpha > 0:  # local frame: normal towards the binder = layer +z, so k as it is
            o, wt = rough_event(u[k], n, 1.0, alpha, rng, from_inside)
            gone = o[:, 2] < 0
            out_w.append(w[k][gone] * wt[gone])
            out_mu.append(-o[gone, 2])
            w[k] *= wt
            u[k] = o
            alive[k[gone]] = False
        else:
            cos_in = -u[k, 2]
            refl = ct.fresnel(cos_in, n)
            esc = (1 - refl) * w[k]
            sin_air = n * np.sqrt(np.clip(1 - cos_in**2, 0, None))
            ok = sin_air < 1
            out_w.append(esc[ok])
            out_mu.append(np.sqrt(1 - sin_air[ok] ** 2))
            w[k] *= refl
            u[k, 2] = -u[k, 2]
        # scattering
        k = idx[inside]
        z[k] = z_new[inside]
        w[k] *= mu_s / mu_t
        u[k] = hg_turn(u[k], g, rng)
        # Russian roulette on faint photons
        faint = alive & (w < 1e-3)
        survive = rng.random(photons) < 0.1
        w[faint & survive] *= 10
        alive &= ~(faint & ~survive)
    weights = np.concatenate(out_w)
    return float(weights.sum() / photons), np.stack([np.concatenate(out_mu), weights / photons])


@pytest.mark.parametrize("theta_deg", [0.0, 45.0])
def test_coating_against_a_monte_carlo_walk(theta_deg: float) -> None:
    n, g, rho, d = 1.5, 0.6, 0.5, 0.5
    mu_s, mu_a = 1.8, 0.2  # 1/mm: τ = 1, albedo 0.9
    binder = mt.RefractiveIndex(np.array([0.55]), np.array([n]), np.array([0.0]))
    b = ct.coating(
        binder, hg(g, mu_s / 0.1, mu_a / 0.1), 0.1, d, rho, THETA_IN, THETA_EDGES, PHI_EDGES
    )
    j = list(np.rad2deg(THETA_IN)).index(theta_deg)
    total, (mu_air, weight) = monte_carlo(math.radians(theta_deg), n, mu_s, mu_a, g, d, rho)
    assert b.scattered_reflectance()[j, 0] == pytest.approx(total, rel=0.02)
    # the distribution over the exit angle: three bands of 30°
    assert b.brdf is not None
    power = np.einsum("kp,kp->k", b.brdf[j, 0], mt.bin_weights(THETA_EDGES, PHI_EDGES))
    for lo, hi in ((0, 10), (10, 20), (20, 30)):
        band = float(power[lo:hi].sum())
        theta_out = np.rad2deg(np.arccos(np.clip(mu_air, 0, 1)))
        mc = float(weight[(theta_out >= 3 * lo) & (theta_out < 3 * hi)].sum())
        assert band == pytest.approx(mc, rel=0.05), (lo, band, mc)


def test_particles_are_a_data_type_of_the_workflow() -> None:
    from rtt_fusion.graph.model import data_out

    assert data_out("particles", "particles").accepts == frozenset({"particles"})


def test_cliffordbem_sphere_averaged_over_orientations_equals_mie() -> None:
    pytest.importorskip("cliffordbem")
    from rtt_fusion.adapters import cliffordbem as cbem

    pigment = mt.RefractiveIndex(np.array([0.55]), np.array([2.6]), np.array([0.01]))
    mesh = cbem.particle_mesh("sphere", 0.12, level=3)
    bem = cbem.particle_scatter(mesh, pigment, 1.5, [0.55], orientations=6, n_mu=48, n_phi=8)
    mie = mt.mie_particle(pigment, 1.5, 1.2e-4, [0.55])
    assert bem.sigma_sca[0] == pytest.approx(mie.sigma_sca[0], rel=0.003)
    # σ_abs = σ_ext − σ_sca of a weak absorber (σ_abs ≈ σ_ext / 50): the mesh error, 0.05 % of
    # σ_ext, is some percent of σ_abs
    assert bem.sigma_abs[0] == pytest.approx(mie.sigma_abs[0], rel=0.1)
    assert bem.asymmetry()[0] == pytest.approx(mie.asymmetry()[0], abs=0.01)
    assert bem.volume == pytest.approx(mie.volume, rel=0.01)
    assert np.interp(mie.mu, bem.mu, bem.phase[0]) == pytest.approx(mie.phase[0], rel=0.05)


def test_a_lossless_cliffordbem_particle_absorbs_nothing() -> None:
    pytest.importorskip("cliffordbem")
    from rtt_fusion.adapters import cliffordbem as cbem

    clear = mt.RefractiveIndex(np.array([0.55]), np.array([2.6]), np.array([0.0]))
    coarse = cbem.particle_scatter(
        cbem.particle_mesh("sphere", 0.12, level=2), clear, 1.5, [0.55], 1, 24, 6
    )
    assert coarse.sigma_abs[0] == 0.0 and coarse.sigma_sca[0] > 0


def test_a_lambertian_table_substrate_equals_the_albedo() -> None:
    binder = mt.RefractiveIndex(np.array([0.55]), np.array([1.5]), np.array([0.0]))
    table = mt.lambert(0.6, [0.55], np.deg2rad(np.arange(0.0, 90.0, 5.0)), THETA_EDGES, PHI_EDGES)
    a = ct.coating(binder, hg(0.6, 20.0, 2.0), 0.1, 0.3, 0.6, THETA_IN, THETA_EDGES, PHI_EDGES)
    b = ct.coating(binder, hg(0.6, 20.0, 2.0), 0.1, 0.3, table, THETA_IN, THETA_EDGES, PHI_EDGES)
    assert b.scattered_reflectance()[:, 0] == pytest.approx(
        a.scattered_reflectance()[:, 0], rel=1e-9
    )
    assert b.reflectance[:, 0] == pytest.approx(a.reflectance[:, 0], rel=1e-12)


@pytest.mark.parametrize("k_binder", [0.0, 2e-5])
def test_clear_binder_over_polished_silver(k_binder: float) -> None:
    """Incoherent multiple reflections between the top surface and the metal, through a binder that
    absorbs a little: R = R₁ + (1 − R₁)² R_s a / (1 − R₁ R_s a), a = exp(−2 μ_a d / cos θ_t)."""
    n, d = 1.5, 0.05
    binder = mt.RefractiveIndex(np.array([0.55]), np.array([n]), np.array([k_binder]))
    silver = mt.RefractiveIndex(np.array([0.55]), np.array([0.12]), np.array([3.3]))
    b = ct.coating(binder, None, 0.0, d, silver, THETA_IN, THETA_EDGES, PHI_EDGES)
    for j, theta in enumerate(THETA_IN):
        c = math.cos(theta)
        ct_ = math.sqrt(1 - (math.sin(theta) / n) ** 2)
        rs1 = (c - n * ct_) / (c + n * ct_)
        rp1 = (n * c - ct_) / (n * c + ct_)
        r1 = 0.5 * (rs1**2 + rp1**2)
        m = complex(0.12, 3.3)
        ctm = np.sqrt(1 - (n / m) ** 2 * (1 - ct_**2) + 0j)
        rs = (n * ct_ - m * ctm) / (n * ct_ + m * ctm)
        rp = (m * ct_ - n * ctm) / (m * ct_ + n * ctm)
        r_s = 0.5 * (abs(rs) ** 2 + abs(rp) ** 2)
        a = math.exp(-2 * 4 * math.pi * k_binder / 0.55e-3 * d / ct_)
        expected = r1 + (1 - r1) ** 2 * r_s * a / (1 - r1 * r_s * a)
        assert b.reflectance[j, 0] == pytest.approx(expected, rel=1e-9)
    assert b.scattered_reflectance().max() < 1e-6  # nothing scatters: all of it stays specular
    b.check()


def test_a_lossless_coating_over_a_perfect_mirror_returns_everything() -> None:
    binder = mt.RefractiveIndex(np.array([0.55]), np.array([1.5]), np.array([0.0]))
    mirror = mt.Bsdf(
        np.array([0.55]),
        np.deg2rad(np.arange(0.0, 90.0, 5.0)),
        THETA_EDGES,
        PHI_EDGES,
        np.ones((18, 1)),
        np.zeros((18, 1)),
        np.zeros((18, 1)),
    )
    b = ct.coating(binder, hg(0.6, 20.0, 0.0), 0.1, 0.2, mirror, THETA_IN, THETA_EDGES, PHI_EDGES)
    total = b.reflectance[:, 0] + b.scattered_reflectance()[:, 0]
    assert total == pytest.approx([1.0, 1.0], abs=0.003)
    assert np.all(b.reflectance[:, 0] > 0.04)  # some light passes the layer unscattered and back


@pytest.mark.parametrize("theta_deg", [0.0, 45.0])
def test_coating_over_silver_against_a_monte_carlo_walk(theta_deg: float) -> None:
    """All light that leaves (scattered or not) = the coherent part beyond the top surface's own
    reflection plus the diffuse part; the walk mirrors at the metal with its Fresnel reflectance."""
    n, g, d = 1.5, 0.6, 0.5
    mu_s, mu_a = 1.0, 0.1  # τ = 0.55: much light passes unscattered
    binder = mt.RefractiveIndex(np.array([0.55]), np.array([n]), np.array([0.0]))
    silver = mt.RefractiveIndex(np.array([0.55]), np.array([0.12]), np.array([3.3]))
    b = ct.coating(
        binder, hg(g, mu_s / 0.1, mu_a / 0.1), 0.1, d, silver, THETA_IN, THETA_EDGES, PHI_EDGES
    )
    j = list(np.rad2deg(THETA_IN)).index(theta_deg)
    total, _ = monte_carlo(
        math.radians(theta_deg), n, mu_s, mu_a, g, d, 0.0, metal=complex(0.12, 3.3)
    )
    r_top = float(ct.fresnel(np.array([math.cos(math.radians(theta_deg))]), 1 / n)[0])
    leaves = b.reflectance[j, 0] - r_top + b.scattered_reflectance()[j, 0]
    assert leaves == pytest.approx(total, rel=0.02), (leaves, total)
    assert b.reflectance[j, 0] - r_top > 0.1  # a clear share stays specular


def test_a_clear_coat_keeps_the_colours_of_its_substrate() -> None:
    binder = mt.RefractiveIndex(np.array([0.55]), np.array([1.5]), np.array([0.0]))
    red = mt.lambert(
        mt.Spectrum(np.array([0.45, 0.55, 0.65]), np.array([0.1, 0.2, 0.8])),
        [0.45, 0.55, 0.65],
        np.deg2rad(np.arange(0.0, 90.0, 5.0)),
        THETA_EDGES,
        PHI_EDGES,
    )
    b = ct.coating(binder, None, 0.0, 0.02, red, THETA_IN, THETA_EDGES, PHI_EDGES)
    assert list(b.wavelength) == [0.45, 0.55, 0.65]
    diffuse = b.scattered_reflectance()[0]
    assert diffuse[0] < diffuse[1] < diffuse[2]
    # wavelength by wavelength the same as the coating over the albedo as a number
    for li, rho in enumerate([0.1, 0.2, 0.8]):
        plain = ct.coating(binder, None, 0.0, 0.02, rho, THETA_IN, THETA_EDGES, PHI_EDGES)
        assert diffuse[li] == pytest.approx(plain.scattered_reflectance()[0, 0], rel=1e-9)


def test_rough_top_tends_to_the_smooth_one_and_loses_nothing() -> None:
    binder = mt.RefractiveIndex(np.array([0.55]), np.array([1.5]), np.array([0.0]))
    smooth = ct.coating(binder, None, 0.0, 0.03, 0.8, THETA_IN, THETA_EDGES, PHI_EDGES)
    nearly = ct.coating(
        binder, None, 0.0, 0.03, 0.8, THETA_IN, THETA_EDGES, PHI_EDGES, roughness=0.05
    )
    total_s = smooth.reflectance[:, 0] + smooth.scattered_reflectance()[:, 0]
    assert nearly.scattered_reflectance()[:, 0] == pytest.approx(total_s, rel=0.01)
    assert np.all(nearly.reflectance == 0)  # a rough surface has no coherent part
    for alpha in (0.1, 0.3, 0.6):  # a white furnace: lossless binder on a white substrate
        white = ct.coating(
            binder, None, 0.0, 0.03, 1.0, THETA_IN, THETA_EDGES, PHI_EDGES, roughness=alpha
        )
        assert white.scattered_reflectance()[:, 0] == pytest.approx([1.0, 1.0], abs=2e-3)
        white.check()
    mirror = mt.Bsdf(
        np.array([0.55]),
        np.deg2rad(np.arange(0.0, 90.0, 5.0)),
        THETA_EDGES,
        PHI_EDGES,
        np.ones((18, 1)),
        np.zeros((18, 1)),
        np.zeros((18, 1)),
    )
    silver = mt.RefractiveIndex(np.array([0.55]), np.array([0.12]), np.array([3.3]))
    for under, expected in ((mirror, 1.0), (silver, None)):
        rough = ct.coating(
            binder, None, 0.0, 0.03, under, THETA_IN, THETA_EDGES, PHI_EDGES, roughness=0.2
        )
        total = rough.scattered_reflectance()[:, 0]
        if expected is not None:  # the specular substrate's path through the rough top
            assert total == pytest.approx([expected, expected], abs=3e-3)
        else:  # lacquered silver, roughened: a little darker than the mirror, still bright
            assert np.all((total > 0.85) & (total < 1.0))


@pytest.mark.parametrize("theta_deg", [0.0, 45.0])
def test_rough_top_against_a_monte_carlo_walk(theta_deg: float) -> None:
    """Rough top (α = 0.3) over a scattering layer on a Lambertian substrate: the reflected power
    and its mean cosine against a photon walk that samples the microfacets (Walter et al. 2007)."""
    n, g, d, rho, alpha = 1.5, 0.6, 0.5, 0.5, 0.3
    mu_s, mu_a = 1.0, 0.1
    binder = mt.RefractiveIndex(np.array([0.55]), np.array([n]), np.array([0.0]))
    b = ct.coating(
        binder,
        hg(g, mu_s / 0.1, mu_a / 0.1),
        0.1,
        d,
        rho,
        THETA_IN,
        THETA_EDGES,
        PHI_EDGES,
        roughness=alpha,
    )
    j = list(np.rad2deg(THETA_IN)).index(theta_deg)
    total, (mu_out, w_out) = monte_carlo(
        math.radians(theta_deg), n, mu_s, mu_a, g, d, rho, photons=100_000, alpha=alpha
    )
    model = b.scattered_reflectance()[j, 0]
    assert model == pytest.approx(total, rel=0.02), (model, total)
    centres = np.cos(0.5 * (THETA_EDGES[:-1] + THETA_EDGES[1:]))
    assert b.brdf is not None
    flux = np.einsum("kp,kp->k", b.brdf[j, 0], mt.bin_weights(THETA_EDGES, PHI_EDGES))
    mean_model = float(np.sum(flux * centres) / flux.sum())
    mean_walk = float(np.sum(w_out * mu_out) / w_out.sum())
    assert mean_model == pytest.approx(mean_walk, abs=0.01), (mean_model, mean_walk)
