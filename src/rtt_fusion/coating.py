"""A coating of particles in a binder on a substrate, as a BSDF (Raytatouille Fusion ADR 0011,
stage M4a): radiative transfer in the plane-parallel layer by the adding–doubling method.

The layer: binder of refractive index n + ik (k absorbs: 4πk/λ per length), particles of a volume
fraction f (number density f / V, V the particle volume) that scatter and absorb independently
(dilute: no dependent scattering), thickness d. Above it a smooth interface to vacuum (Fresnel,
unpolarised; total internal reflection traps light), below it a Lambertian substrate of albedo ρ.

Method (van de Hulst, Multiple Light Scattering, 1980; Prahl, Optical-Thermal Response of
Laser-Irradiated Tissue, 1995, ch. 5): the azimuth is expanded in Fourier modes m, the polar angle
inside the binder discretised with Gauss–Legendre nodes μ_j, split at the critical angle of total
internal reflection. An operator on radiance has the
matrix F^m diag(2π μ w) for a kernel f^m (L_out^m(μ) = 2π ∫ f^m(μ, μ') L_in^m(μ') μ' dμ'). A thin
layer Δτ starts with single scattering, f_R = a p(cos Θ) Δτ / (μ μ') (p per steradian, normalised
to 1) plus the direct beam exp(−Δτ/μ); doubling R ← R + T (1 − R R)⁻¹ R T, T ← T (1 − R R)⁻¹ T
up to the optical thickness; the substrate (m = 0 only) and the interface's internal reflection
are added the same way. Outside: f_air = T_F(θi) T_F(θo) f_inside / n² (radiance changes with n²,
Fresnel transmittance the same from both sides), the coherent part the Fresnel reflectance.

The BSDF's Δφ (from the forward side of the plane of incidence) is the difference of the
propagation azimuths: the mirror and the forward-scattered directions keep the horizontal
direction of travel."""

from __future__ import annotations

import json
import math
from typing import Any

import numpy as np

from rtt_fusion import __version__
from rtt_fusion import material as mt
from rtt_fusion._types import FloatArray


def fresnel(cos_i: Any, eta: float) -> FloatArray:
    """Unpolarised Fresnel reflectance for light arriving with cos_i; eta = n(arriving side) /
    n(other side); 1 for total internal reflection."""
    c = np.asarray(cos_i, dtype=float)
    sin2 = eta**2 * (1 - c**2)
    ct = np.sqrt(np.clip(1 - sin2, 0.0, None))
    with np.errstate(divide="ignore", invalid="ignore"):
        rs = (eta * c - ct) / (eta * c + ct)
        rp = (c - eta * ct) / (c + eta * ct)
    return np.asarray(np.where(sin2 >= 1, 1.0, 0.5 * (rs**2 + rp**2)))


def _phase_modes(
    p_of: Any, mu_o: FloatArray, mu_i: FloatArray, sign: float, modes: int
) -> FloatArray:
    """Fourier modes p^m(μo, μi) = (1/2π) ∫ p(cos Θ) cos(mΔφ) dΔφ with
    cos Θ = sign μo μi + sin θo sin θi cos Δφ (sign −1: reflection, +1: transmission)."""
    n_phi = 4 * modes + 4
    phi = 2 * math.pi * np.arange(n_phi) / n_phi
    so, si = np.sqrt(1 - mu_o**2), np.sqrt(1 - mu_i**2)
    cos_t = sign * np.outer(mu_o, mu_i)[:, :, None] + np.outer(so, si)[:, :, None] * np.cos(phi)
    p = p_of(np.clip(cos_t, -1.0, 1.0))  # (o, i, φ)
    spec = np.fft.rfft(p, axis=2).real / n_phi  # (1/2π)∫ p cos(mφ) dφ
    return np.asarray(np.moveaxis(spec[:, :, : modes + 1], 2, 0))  # (m, o, i)


def _layer_operators(
    albedo: float, tau: float, p_of: Any, mu: FloatArray, w: FloatArray, modes: int
) -> tuple[FloatArray, FloatArray]:
    """Reflection and transmission operators (m, n, n) of a homogeneous slab of optical
    thickness tau by single scattering of a thin layer and doubling."""
    n = mu.size
    d = np.diag(2 * math.pi * mu * w)
    steps = max(0, math.ceil(math.log2(max(tau, 1e-30) / 1e-6)))
    dtau = tau / 2**steps
    inv = 1.0 / np.outer(mu, mu)
    pr = _phase_modes(p_of, mu, mu, -1.0, modes)
    pt = _phase_modes(p_of, mu, mu, +1.0, modes)
    direct = np.diag(np.exp(-dtau / mu))
    r = np.array([albedo * pr[m] * dtau * inv @ d for m in range(modes + 1)])
    t = np.array([direct + albedo * pt[m] * dtau * inv @ d for m in range(modes + 1)])
    eye = np.eye(n)
    for _ in range(steps):
        a = np.linalg.inv(eye - r @ r)
        r, t = r + t @ a @ r @ t, t @ a @ t
    return r, t


def _tabulated_phase(mu: FloatArray, p: FloatArray) -> Any:
    def p_of(c: Any) -> Any:
        return np.interp(c, mu, p)

    return p_of


def _isotropic_phase(c: Any) -> Any:
    return np.full_like(c, 1 / (4 * math.pi))


def _nodes(count: int, n: float) -> tuple[FloatArray, FloatArray]:
    """Gauss–Legendre nodes on (0, 1), split at the critical cosine √(1 − 1/n²) (Prahl 1995): the
    internal reflection jumps to 1 there, which one rule over (0, 1) integrates badly."""
    if n <= 1.0 + 1e-9:
        x, wx = np.polynomial.legendre.leggauss(count)
        return (x + 1) / 2, wx / 2
    mc = math.sqrt(1 - 1 / n**2)
    low = count // 2
    x1, w1 = np.polynomial.legendre.leggauss(low)
    x2, w2 = np.polynomial.legendre.leggauss(count - low)
    mu = np.concatenate([(x1 + 1) / 2 * mc, mc + (x2 + 1) / 2 * (1 - mc)])
    w = np.concatenate([w1 / 2 * mc, w2 / 2 * (1 - mc)])
    return mu, w


def coating(
    binder: mt.RefractiveIndex,
    particles: mt.ParticleScatter | None,
    fraction: float,
    thickness: float,
    substrate: float,
    theta_in: Any,
    theta_edges: Any,
    phi_edges: Any,
    nodes: int = 24,
    modes: int | None = None,
    sub: int = 3,
) -> mt.Bsdf:
    """The BSDF of the coating at the particles' wavelengths (or 0.55 µm without particles):
    binder `binder`, volume fraction `fraction` of `particles`, `thickness` (mm), Lambertian
    substrate albedo `substrate`. Opaque: what is not reflected is absorbed."""
    if not 0 <= fraction < 1 or thickness < 0 or not 0 <= substrate <= 1:
        raise ValueError("fraction in [0, 1), thickness ≥ 0 and substrate albedo in [0, 1]")
    lam = particles.wavelength if particles is not None else np.array([0.55])
    th = np.asarray(theta_in, dtype=float)
    te, pe = np.asarray(theta_edges, dtype=float), np.asarray(phi_edges, dtype=float)
    m_count = nodes if modes is None else modes
    eye = np.eye(nodes)
    # bins: sub × sub points uniform in sin²θ and Δφ
    s2 = np.sin(te) ** 2
    frac = (np.arange(sub) + 0.5) / sub
    u = (s2[:-1, None] + np.diff(s2)[:, None] * frac[None, :]).reshape(-1)
    dphi = (pe[:-1, None] + np.diff(pe)[:, None] * frac[None, :]).reshape(-1)
    k_bins, p_bins = te.size - 1, pe.size - 1
    mu_out_air = np.sqrt(1 - u)
    cosines = np.cos(np.outer(np.arange(m_count + 1), dphi))  # (m, φ)
    weight_m = np.where(np.arange(m_count + 1) == 0, 1.0, 2.0)
    brdf = np.zeros((th.size, lam.size, k_bins, p_bins))
    coherent = np.zeros((th.size, lam.size))
    for li, wl in enumerate(lam):
        nk = complex(binder.at(wl))
        n_b = nk.real
        mu_a = 4 * math.pi * nk.imag / (wl * 1e-3)  # binder absorption, 1/mm
        if particles is not None and fraction > 0:
            density = fraction / particles.volume
            mu_s = density * float(particles.sigma_sca[li])
            mu_a += density * float(particles.sigma_abs[li])
            p_of = _tabulated_phase(particles.mu, particles.phase[li])
        else:
            mu_s = 0.0
            p_of = _isotropic_phase

        mu, w = _nodes(nodes, n_b)
        d = np.diag(2 * math.pi * mu * w)
        d_inv = np.diag(1 / (2 * math.pi * mu * w))
        mu_t = float(mu_s + mu_a)
        tau = mu_t * thickness
        albedo = float(mu_s) / mu_t if mu_t > 0 else 0.0
        r, t = _layer_operators(albedo, tau, p_of, mu, w, m_count)
        # the Lambertian substrate (mode 0) under the layer
        r_ls = r.copy()
        sub_op = (substrate / math.pi) * np.ones((nodes, nodes)) @ d
        r_ls[0] = r[0] + t[0] @ np.linalg.inv(eye - sub_op @ r[0]) @ sub_op @ t[0]
        # the interface's internal reflection (total for μ below the critical cosine)
        gamma = np.diag(fresnel(mu, n_b))
        kernel = np.array(
            [r_ls[m] @ np.linalg.inv(eye - gamma @ r_ls[m]) @ d_inv for m in range(m_count + 1)]
        )
        mu_out = np.sqrt(np.clip(1 - (1 - mu_out_air**2) / n_b**2, 0.0, 1.0))
        t_out = 1 - fresnel(mu_out_air, 1 / n_b)
        for j, ti in enumerate(th):
            mu_in_air = math.cos(ti)
            mu_in = math.sqrt(max(1 - (1 - mu_in_air**2) / n_b**2, 0.0))
            t_in = 1 - float(fresnel(mu_in_air, 1 / n_b))
            coherent[j, li] = float(fresnel(mu_in_air, 1 / n_b))
            # f^m(μo, μi) at the refracted cosines (linear between the Gauss nodes)
            col = np.array(
                [
                    [np.interp(mu_in, mu, kernel[m][o, :]) for o in range(nodes)]
                    for m in range(m_count + 1)
                ]
            )  # (m, o)
            f_m = np.array([np.interp(mu_out, mu, col[m]) for m in range(m_count + 1)])  # (m, θo)
            f = np.einsum("m,mk,mp->kp", weight_m, f_m, cosines)  # (θo sub, φ sub)
            f = f * t_in * t_out[:, None] / n_b**2
            brdf[j, li] = np.clip(f.reshape(k_bins, sub, p_bins, sub).mean(axis=(1, 3)), 0.0, None)
    scattered = np.einsum("jlkp,kp->jl", brdf, mt.bin_weights(te, pe))
    return mt.Bsdf(
        lam,
        th,
        te,
        pe,
        coherent,
        np.zeros_like(coherent),
        np.clip(1 - coherent - scattered, 0.0, None),
        brdf=brdf,
        provenance={
            "producer": "coating",
            "rtt_fusion": __version__,
            "parameters": json.dumps(
                {
                    "fraction": fraction,
                    "thickness_mm": thickness,
                    "substrate": substrate,
                    "particles": particles.provenance.get("producer", "") if particles else "",
                    "nodes": nodes,
                    "modes": m_count,
                }
            ),
        },
    )
