"""A coating of particles in a binder on a substrate, as a BSDF (Raytatouille Fusion ADR 0011,
stage M4a): radiative transfer in the plane-parallel layer by the adding–doubling method.

The layer: binder of refractive index n + ik (k absorbs: 4πk/λ per length), particles of a volume
fraction f (number density f / V, V the particle volume) that scatter and absorb independently
(dilute: no dependent scattering), thickness d. Above it a smooth interface to vacuum (Fresnel,
unpolarised; total internal reflection traps light) or a rough one (GGX microfacets, Walter et
al. 2007: its four operators like the layer's, each direction's flux exact from an integral over
the microfacet normals, the light single scattering loses given back – a lossless interface),
below it a substrate: Lambertian albedo, smooth n,k or any opaque BSDF.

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


def fresnel_into(cos_i: Any, n1: float, n2: complex) -> FloatArray:
    """Unpolarised Fresnel reflectance from a medium of real index n1 into one of complex index
    n2 = n + ik (an absorbing substrate), for light arriving with cos_i (Born/Wolf 1.5; 14.2)."""
    c = np.asarray(cos_i, dtype=float)
    ct = np.sqrt(1 - (n1 / n2) ** 2 * (1 - c**2) + 0j)
    rs = (n1 * c - n2 * ct) / (n1 * c + n2 * ct)
    rp = (n2 * c - n1 * ct) / (n2 * c + n1 * ct)
    return np.asarray(0.5 * (np.abs(rs) ** 2 + np.abs(rp) ** 2))


def _substrate(
    substrate: Any, wl: float, n_b: float, mu: FloatArray, w: FloatArray, modes: int
) -> tuple[FloatArray, FloatArray]:
    """The substrate seen from the binder: its specular reflectance at the nodes (n) and the
    operators of its diffuse part (modes + 1, n, n). A number is a Lambertian albedo, a
    RefractiveIndex a smooth surface (Fresnel from the binder), a Bsdf its table (taken as given:
    measured or computed for light from vacuum – the binder's index changes it, which is left
    out)."""
    n = mu.size
    d = np.diag(2 * math.pi * mu * w)
    ops = np.zeros((modes + 1, n, n))
    if isinstance(substrate, mt.RefractiveIndex):
        return fresnel_into(mu, n_b, complex(substrate.at(wl))), ops
    if isinstance(substrate, mt.Bsdf):
        b = mt.resample(substrate, wavelength=[wl])
        theta = np.arccos(np.clip(mu, 0.0, 1.0))
        spec = np.interp(theta, b.theta_in, b.reflectance[:, 0])
        if b.brdf is not None:
            # f(θo, θi, Δφ): linear in θi between the table's rows, constant in a bin of θo and Δφ;
            # its modes (1/2π) ∫ f cos(mΔφ) dΔφ over ±Δφ = (1/π) Σ_p f_p ∫_bin cos(mΔφ) dΔφ
            k = np.clip(
                np.searchsorted(b.theta_edges, theta, side="right") - 1, 0, b.theta_edges.size - 2
            )
            rows = np.array(
                [
                    np.interp(theta, b.theta_in, b.brdf[:, 0, kk, p])
                    for kk in range(b.theta_edges.size - 1)
                    for p in range(b.phi_edges.size - 1)
                ]
            )
            table = rows.reshape(
                b.theta_edges.size - 1, b.phi_edges.size - 1, n
            )  # (θo bin, φ bin, μi)
            lo, hi = b.phi_edges[:-1], b.phi_edges[1:]
            for m in range(modes + 1):
                share = (
                    (hi - lo) / math.pi
                    if m == 0
                    else (np.sin(m * hi) - np.sin(m * lo)) / (m * math.pi)
                )
                f_m = np.einsum("kpi,p->ki", table, share)[k, :]  # (μo, μi)
                ops[m] = f_m @ d
        return np.asarray(spec, dtype=float), ops
    albedo = float(substrate)
    ops[0] = (albedo / math.pi) * np.ones((n, n)) @ d
    return np.zeros(n), ops


def _specular(
    c: Any, tau: float, mu: FloatArray, spec_sub: FloatArray, substrate: Any, wl: float, n_b: float
) -> FloatArray:
    """The unscattered light in the binder that a specular substrate sends back up at the cosines
    c, with its multiple reflections between the substrate and the top surface:
    e^(−2τ/μ) R_s / (1 − R_int e^(−2τ/μ) R_s)."""
    c = np.asarray(c, dtype=float)
    through = np.exp(-2 * tau / np.maximum(c, 1e-12))
    if isinstance(substrate, mt.RefractiveIndex):
        rs = fresnel_into(c, n_b, complex(substrate.at(wl)))
    else:
        rs = np.interp(c, mu, spec_sub)
    return np.asarray(through * rs / (1 - fresnel(c, n_b) * through * rs))


def ggx_interface(ki: Any, ko: Any, n_from: float, n_other: float, alpha: float) -> FloatArray:
    """Radiance BSDF (1/sr) of a rough dielectric interface (GGX microfacets, Smith masking;
    Walter et al., EGSR 2007) for light propagating along ki (from the side of index n_from)
    into ko – reflected if ko leaves on the same side, else transmitted. Normal along +z; the
    transmission carries (n_o/n_i)² as radiance does (∫ f cos = flux share × (n_o/n_i)²)."""
    i = -np.asarray(ki, dtype=float)  # towards where the light came from
    o = np.asarray(ko, dtype=float)
    i, o = np.broadcast_arrays(i, o)
    refl = np.sign(i[..., 2]) == np.sign(o[..., 2])
    n_o = np.where(refl, n_from, n_other)
    h = np.where(refl[..., None], i + o, -(n_from * i + n_o[..., None] * o))
    norm = np.linalg.norm(h, axis=-1, keepdims=True)
    h = h / np.where(norm > 0, norm, 1.0)
    h = h * np.where(h[..., 2:3] < 0, -1.0, 1.0)
    ih, oh = np.sum(i * h, axis=-1), np.sum(o * h, axis=-1)
    a2 = alpha * alpha
    d = a2 / (math.pi * (h[..., 2] ** 2 * (a2 - 1) + 1) ** 2)

    def g1(v: FloatArray, vh: FloatArray) -> FloatArray:
        vz2 = np.maximum(v[..., 2] ** 2, 1e-300)
        lam = np.sqrt(1 + a2 * np.clip(1 - vz2, 0.0, None) / vz2)
        return np.asarray(np.where(vh * v[..., 2] > 0, 2 / (1 + lam), 0.0))

    g = g1(i, ih) * g1(o, oh)
    f_r = fresnel(np.abs(ih), n_from / n_other)
    cos_io = np.maximum(np.abs(i[..., 2] * o[..., 2]), 1e-300)
    reflected = f_r * d * g / (4 * cos_io)
    with np.errstate(divide="ignore", invalid="ignore"):
        den = (n_from * ih + n_o * oh) ** 2
        transmitted = np.abs(ih * oh) / cos_io * n_o**2 * (1 - f_r) * d * g / den
    transmitted = np.where((ih * oh < 0) & (den > 0), transmitted, 0.0) * (n_o / n_from) ** 2
    return np.asarray(np.where(refl, reflected, np.nan_to_num(transmitted)))


def _interface_modes(
    mu_o: FloatArray,
    z_o: float,
    mu_i: FloatArray,
    z_i: float,
    n_from: float,
    n_other: float,
    alpha: float,
    modes: int,
) -> FloatArray:
    """Fourier modes (m, o, i) of ggx_interface over Δφ (the propagation azimuths' difference)
    for light propagating with cosines mu_i (z sign z_i) into mu_o (z sign z_o)."""
    n_phi = 2 * math.ceil(max(4 * modes + 4, 128, 8 * math.pi / alpha) / 2)  # lobes ~α wide
    phi = 2 * math.pi * np.arange(n_phi) / n_phi
    si, so = np.sqrt(1 - mu_i**2), np.sqrt(1 - mu_o**2)
    ki = np.stack([si, np.zeros_like(si), z_i * mu_i], axis=-1)[None, :, None, :]
    out = np.empty((modes + 1, mu_o.size, mu_i.size))
    rows = max(1, 40_000 // max(1, mu_i.size * n_phi // 8))  # a few MB at a time (8 GB machines)
    for lo in range(0, mu_o.size, rows):
        sl = slice(lo, lo + rows)
        ko = np.stack(
            [
                so[sl, None] * np.cos(phi)[None, :],
                so[sl, None] * np.sin(phi)[None, :],
                np.broadcast_to(z_o * mu_o[sl, None], (so[sl].size, n_phi)),
            ],
            axis=-1,
        )[:, None, :, :]
        f = ggx_interface(ki, ko, n_from, n_other, alpha)  # (o, i, φ)
        spec = np.fft.rfft(f, axis=2).real / n_phi
        out[:, sl, :] = np.moveaxis(spec[:, :, : modes + 1], 2, 0)
    return out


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


def _cells(mu: FloatArray, w: FloatArray, count: int) -> tuple[FloatArray, FloatArray]:
    """count cosines spread over each node's cell and their weights (n, count; a row sums to 1):
    the cells' edges are the cumulative weights, which separate the Gauss nodes
    (Chebyshev–Markov–Stieltjes); uniform in θ within a cell, weighted by sin θ (= dμ), so that a
    lobe near the normal, narrow in μ, is still met. Averaging a kernel over the cell keeps the
    flux of a lobe narrower than the nodes' spacing."""
    edges = np.clip(np.concatenate([[0.0], np.cumsum(w)]), 0.0, 1.0)
    t_hi, t_lo = np.arccos(edges[:-1]), np.arccos(edges[1:])
    frac = (np.arange(count) + 0.5) / count
    theta = t_lo[:, None] + (t_hi - t_lo)[:, None] * frac[None, :]
    weight = np.sin(theta)
    weight = weight / np.maximum(weight.sum(axis=1, keepdims=True), 1e-300)
    return np.asarray(np.cos(theta)), np.asarray(weight)


def interface_flux(
    mu_i: Any, n_from: float, n_other: float, alpha: float, count: int = 96
) -> tuple[FloatArray, FloatArray]:
    """The shares of the flux arriving with cosines mu_i that ggx_interface reflects and
    transmits (single scattering on the microfacets: the rest is lost), integrated over the
    microfacet normals h in the variable of their distribution D(h) cos θ_h (smooth for any α)."""
    mu_i = np.atleast_1d(np.asarray(mu_i, dtype=float))
    xi = (np.arange(count) + 0.5) / count
    phi = 2 * math.pi * (np.arange(count) + 0.5) / count
    t = np.arctan(alpha * np.sqrt(xi / (1 - xi)))  # θ_h with uniform D(h) cos θ_h dω
    h = np.stack(
        [
            np.sin(t)[:, None] * np.cos(phi)[None, :],
            np.sin(t)[:, None] * np.sin(phi)[None, :],
            np.broadcast_to(np.cos(t)[:, None], (count, count)),
        ],
        axis=-1,
    ).reshape(-1, 3)
    a2 = alpha * alpha

    def g1(vz: FloatArray, vh: FloatArray) -> FloatArray:
        vz2 = np.maximum(vz**2, 1e-300)
        lam = np.sqrt(1 + a2 * np.clip(1 - vz2, 0.0, None) / vz2)
        return np.asarray(np.where(vh * vz > 0, 2 / (1 + lam), 0.0))

    eta = n_from / n_other
    reflected, transmitted = np.zeros(mu_i.size), np.zeros(mu_i.size)
    for k, c_i in enumerate(mu_i):
        i = np.array([math.sqrt(max(1 - c_i * c_i, 0.0)), 0.0, c_i])
        ih = h @ i
        front = ih > 0
        weight = np.where(front, ih / (c_i * h[:, 2]), 0.0) * g1(np.full(ih.size, c_i), ih)
        f = fresnel(np.abs(ih), eta)
        o_r = 2 * ih[:, None] * h - i
        gr = g1(o_r[:, 2], np.sum(o_r * h, axis=1))
        reflected[k] = np.mean(weight * f * gr * (o_r[:, 2] > 0))
        root = 1 - eta**2 * (1 - ih**2)
        o_t = -eta * i + (eta * ih - np.sqrt(np.clip(root, 0.0, None)))[:, None] * h
        gt = g1(o_t[:, 2], np.sum(o_t * h, axis=1))
        transmitted[k] = np.mean(np.where(root > 0, weight * (1 - f) * gt * (o_t[:, 2] < 0), 0.0))
    return reflected, transmitted


def _rough_top(
    r_ls: FloatArray,
    mu: FloatArray,
    w: FloatArray,
    n_b: float,
    alpha: float,
    modes: int,
    th: FloatArray,
    mu_out_air: FloatArray,
    u: FloatArray,
    dphi: FloatArray,
    weight_m: FloatArray,
    cosines: FloatArray,
    theta_edges: FloatArray,
    phi_edges: FloatArray,
    sub: int,
) -> FloatArray:
    """The BRDF bins (θi, θo, Δφ) of the layer r_ls under a rough top surface: the surface's own
    reflection plus T_up (1 − R_ls R_int)⁻¹ R_ls T_down, mode by mode."""
    n = mu.size
    d = np.diag(2 * math.pi * mu * w)
    eye = np.eye(n)
    k_bins, p_bins = theta_edges.size - 1, phi_edges.size - 1
    s2_edges = np.sin(theta_edges) ** 2
    c = 6
    cells, cw = _cells(mu, w, c)
    flat = cells.reshape(-1)
    mu_in_air = np.cos(th)
    # kernels averaged over the nodes' cells (on the integrated side; both for the internal one)
    r_int = _interface_modes(flat, -1.0, flat, +1.0, n_b, 1.0, alpha, modes)
    r_int = np.einsum("mocid,oc,id->moi", r_int.reshape(modes + 1, n, c, n, c), cw, cw)
    t_up = _interface_modes(mu_out_air, +1.0, flat, +1.0, n_b, 1.0, alpha, modes)
    t_up = np.einsum("mkid,id->mki", t_up.reshape(modes + 1, mu_out_air.size, n, c), cw)
    t_down = _interface_modes(flat, -1.0, mu_in_air, -1.0, 1.0, n_b, alpha, modes)
    t_down = np.einsum("mocj,oc->moj", t_down.reshape(modes + 1, n, c, th.size), cw)
    # every column carries the exact flux of its direction (interface_flux), and what single
    # scattering on the microfacets loses goes back to reflection and transmission in proportion
    # (the interface is lossless; white furnace)
    r_in, t_in = interface_flux(mu, n_b, 1.0, alpha)
    r_air, t_air = interface_flux(mu_in_air, 1.0, n_b, alpha)
    e_in, e_air = np.maximum(r_in + t_in, 1e-300), np.maximum(r_air + t_air, 1e-300)
    d_diag = 2 * math.pi * mu * w
    w_air = math.pi * np.repeat(np.diff(s2_edges) / sub, sub)  # flux weights of the θo points

    def scaled(op: FloatArray, have: FloatArray, want: FloatArray) -> FloatArray:
        factor = np.where(have > 1e-14, want / np.where(have > 1e-14, have, 1.0), 1.0)
        return np.asarray(op * factor[None, None, :])

    r_int = scaled(r_int, d_diag @ r_int[0], r_in / e_in)
    t_up = scaled(t_up, w_air @ t_up[0], t_in / e_in / n_b**2)
    t_down = scaled(t_down, d_diag @ t_down[0], t_air / e_air * n_b**2)
    bins = mt.bin_weights(theta_edges, phi_edges)
    f_m = np.zeros((modes + 1, mu_out_air.size, th.size))
    for m in range(modes + 1):
        up = np.linalg.solve(eye - r_ls[m] @ (r_int[m] @ d), r_ls[m] @ t_down[m])  # (node, θi)
        f_m[m] = t_up[m] @ d @ up
    out = np.zeros((th.size, k_bins, p_bins))
    so = np.sqrt(u)
    for j, ti in enumerate(th):
        ki = np.array([math.sin(ti), 0.0, -math.cos(ti)])
        ko = np.stack(
            [
                so[:, None] * np.cos(dphi)[None, :],
                so[:, None] * np.sin(dphi)[None, :],
                np.broadcast_to(mu_out_air[:, None], (so.size, dphi.size)),
            ],
            axis=-1,
        )
        below = np.einsum("m,mk,mp->kp", weight_m, f_m[:, :, j], cosines)
        top = (
            ggx_interface(ki, ko, 1.0, n_b, alpha)
            .reshape(k_bins, sub, p_bins, sub)
            .mean(axis=(1, 3))
        )
        have = float(np.sum(top * bins))
        top = top * (r_air[j] / e_air[j] / have if have > 1e-14 else 1.0)
        out[j] = np.clip(below.reshape(k_bins, sub, p_bins, sub).mean(axis=(1, 3)) + top, 0.0, None)
    return out


def coating(
    binder: mt.RefractiveIndex,
    particles: mt.ParticleScatter | None,
    fraction: float,
    thickness: float,
    substrate: float | mt.RefractiveIndex | mt.Bsdf,
    theta_in: Any,
    theta_edges: Any,
    phi_edges: Any,
    nodes: int = 24,
    modes: int | None = None,
    sub: int = 3,
    roughness: float = 0.0,
) -> mt.Bsdf:
    """The BSDF of the coating at the particles' wavelengths (without particles: a BSDF
    substrate's, else 0.55 µm):
    binder `binder`, volume fraction `fraction` of `particles`, `thickness` (mm) on a substrate –
    a Lambertian albedo, a smooth surface of a RefractiveIndex (e.g. a metal: Fresnel from the
    binder) or an opaque Bsdf. Opaque: what is not reflected is absorbed.

    Light that is not scattered between the top surface and a specular substrate stays specular:
    that part, T_top² R_s e^(−2τ/μ) / (1 − R_int R_s e^(−2τ/μ)) in the binder, is taken out of the
    diffuse part and added to the coherent reflectance (no thin-film interference: incoherent).

    `roughness` > 0: the top surface is rough, GGX microfacets of that α (ggx_interface): its
    reflection, the transmission both ways and the internal reflection (total included) are
    operators like the layer's, all of the light scatters (no coherent part). Single scattering on
    the microfacets loses some light at large α and grazing angles (the model's, not the
    method's); narrow lobes need more nodes (α ≳ 0.1 with the default 24)."""
    if isinstance(substrate, mt.RefractiveIndex):
        described: float | str = "smooth n,k"
    elif isinstance(substrate, mt.Bsdf):
        described = f"bsdf {substrate.provenance.get('producer', '')}"
    else:
        described = float(substrate)
        if not 0 <= described <= 1:
            raise ValueError("the substrate albedo must lie in [0, 1]")
    if not 0 <= fraction < 1 or thickness < 0:
        raise ValueError("fraction in [0, 1), thickness ≥ 0 and substrate albedo in [0, 1]")
    if not 0 <= roughness <= 1:
        raise ValueError("roughness: α in [0, 1]")
    # the particles' wavelengths, else a BSDF substrate's (its colour), else 0.55 µm
    if particles is not None:
        lam = particles.wavelength
    elif isinstance(substrate, mt.Bsdf):
        lam = np.asarray(substrate.wavelength, dtype=float)
    else:
        lam = np.array([0.55])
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
        d_inv = np.diag(1 / (2 * math.pi * mu * w))
        mu_t = float(mu_s + mu_a)
        tau = mu_t * thickness
        albedo = float(mu_s) / mu_t if mu_t > 0 else 0.0
        r, t = _layer_operators(albedo, tau, p_of, mu, w, m_count)
        # the substrate under the layer: specular (the same in every mode) and diffuse
        spec_sub, sub_ops = _substrate(substrate, float(wl), n_b, mu, w, m_count)
        r_ls = np.array(
            [
                r[m]
                + t[m]
                @ np.linalg.inv(eye - (np.diag(spec_sub) + sub_ops[m]) @ r[m])
                @ (np.diag(spec_sub) + sub_ops[m])
                @ t[m]
                for m in range(m_count + 1)
            ]
        )
        if roughness > 0:
            brdf[:, li] = _rough_top(
                r_ls,
                mu,
                w,
                n_b,
                roughness,
                m_count,
                th,
                mu_out_air,
                u,
                dphi,
                weight_m,
                cosines,
                te,
                pe,
                sub,
            )
            continue
        # the interface's internal reflection (total for μ below the critical cosine)
        r_int = fresnel(mu, n_b)
        gamma = np.diag(r_int)
        # the unscattered, specular part: direct beam down, specular substrate, direct beam up
        delta = np.diag(_specular(mu, tau, mu, spec_sub, substrate, float(wl), n_b))
        kernel = np.array(
            [
                (r_ls[m] @ np.linalg.inv(eye - gamma @ r_ls[m]) - delta) @ d_inv
                for m in range(m_count + 1)
            ]
        )
        mu_out = np.sqrt(np.clip(1 - (1 - mu_out_air**2) / n_b**2, 0.0, 1.0))
        t_out = 1 - fresnel(mu_out_air, 1 / n_b)
        for j, ti in enumerate(th):
            mu_in_air = math.cos(ti)
            mu_in = math.sqrt(max(1 - (1 - mu_in_air**2) / n_b**2, 0.0))
            t_in = 1 - float(fresnel(mu_in_air, 1 / n_b))
            r_top = float(fresnel(mu_in_air, 1 / n_b))
            spec_in = _specular(np.array([mu_in]), tau, mu, spec_sub, substrate, float(wl), n_b)
            coherent[j, li] = r_top + (1 - r_top) ** 2 * float(spec_in[0])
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
                    "substrate": described,
                    "particles": particles.provenance.get("producer", "") if particles else "",
                    "nodes": nodes,
                    "modes": m_count,
                    "roughness": roughness,
                }
            ),
        },
    )
