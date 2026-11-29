"""Material data for the path tracer chain (Raytatouille Fusion ADR 0011): spectra and BSDFs.

From refractive index and topography through a rigorous scattering simulation (SpeckleBem for
rough surfaces, hp-FEM for particles in coatings) to the path tracer: these are the values that
travel between the blocks as port data (`rtt_fusion.portdata`) and that are exchanged as `.bsdf`
files (measured data use the same format).

Units and conventions (docs/konventionen.md): vacuum wavelength in µm, angles in rad.

BSDF geometry (stage M1: isotropic, unpolarised, radiometric). Local frame: z is the normal on
the front side. Light arrives from the direction (sin θi, 0, cos θi) (pointing away from the
surface, towards where the light comes from). An outgoing direction has the polar angle θo from
+z (reflection) or from −z (transmission) and the azimuth Δφ ∈ [0, π] measured from the plane of
incidence on the *forward* side: Δφ = 0 contains the mirror and the straight-through direction,
Δφ = π the retro direction. The BSDF is symmetric in ±Δφ.

The data on a grid of incidence angles θi,j and wavelengths λk:

- `reflectance`, `transmittance`: the coherent (specular) part – the zeroth order, a mirror
  reflection and a refraction into the medium of index `index_behind`;
- `brdf`, `btdf`: the diffuse part in 1/sr, the mean value in each bin of a (θo, Δφ) grid (edges
  `theta_edges`, `phi_edges`); the scattered power is Σ f · `bin_weights`;
- `absorptance`;
- energy balance: R + T + scattered + A = 1 at every (θi, λ) (`balance`, `check`).

Producers record what they did in `provenance` (block type, versions, parameters, realisations).
"""

from __future__ import annotations

import json
import math
import tempfile
import zipfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from rtt_fusion import __version__, portdata
from rtt_fusion._types import FloatArray

#: version of the BSDF data (fields and conventions above)
BSDF_VERSION = 1
#: name of the handle inside a `.bsdf` file
_HANDLE = "handle.json"


def _vector(name: str, v: Any, increasing: bool = True) -> FloatArray:
    a = np.asarray(v, dtype=float)
    if a.ndim != 1 or a.size == 0 or not np.all(np.isfinite(a)):
        raise ValueError(f"{name}: a non-empty vector of finite numbers is needed")
    if increasing and np.any(np.diff(a) <= 0):
        raise ValueError(f"{name}: the values must increase")
    return a


@dataclass(frozen=True)
class Spectrum:
    """Values over the vacuum wavelength (µm): linear between the points, constant outside."""

    wavelength: FloatArray
    value: FloatArray

    def __post_init__(self) -> None:
        w = _vector("wavelength", self.wavelength)
        if w[0] <= 0:
            raise ValueError("wavelength: values above 0 are needed")
        v = _vector("value", self.value, increasing=False)
        if v.shape != w.shape:
            raise ValueError("value: one per wavelength")
        object.__setattr__(self, "wavelength", w)
        object.__setattr__(self, "value", v)

    def at(self, wavelength: Any) -> FloatArray:
        """The values at the wavelengths (µm)."""
        return np.asarray(
            np.interp(np.asarray(wavelength, dtype=float), self.wavelength, self.value)
        )


def bin_weights(theta_edges: Any, phi_edges: Any) -> FloatArray:
    """∫ cos θ dω over each (θo, Δφ) bin, both mirror halves (±Δφ): (Δφ₂ − Δφ₁)(sin²θ₂ − sin²θ₁).
    They add up to π over the hemisphere."""
    s2 = np.sin(np.asarray(theta_edges, dtype=float)) ** 2
    return np.asarray(np.outer(np.diff(s2), np.diff(np.asarray(phi_edges, dtype=float))))


@dataclass(frozen=True)
class Bsdf:
    """Isotropic, unpolarised BSDF on a grid of incidence angles and wavelengths (module doc).

    Attributes:
        wavelength: λk in µm, increasing (L values).
        theta_in: θi,j in rad, increasing, in [0, π/2) (J values).
        theta_edges: edges of the θo bins, from 0 to π/2 (K + 1 values).
        phi_edges: edges of the Δφ bins, from 0 to π (P + 1 values).
        reflectance, transmittance, absorptance: (J, L), coherent R and T, absorption A.
        brdf, btdf: (J, L, K, P) in 1/sr, or None (no diffuse reflection / transmission).
        index_behind: real refractive index behind the surface (needed with transmission).
        provenance: what produced the data.
    """

    wavelength: FloatArray
    theta_in: FloatArray
    theta_edges: FloatArray
    phi_edges: FloatArray
    reflectance: FloatArray
    transmittance: FloatArray
    absorptance: FloatArray
    brdf: FloatArray | None = None
    btdf: FloatArray | None = None
    index_behind: Spectrum | None = None
    provenance: dict[str, str] = field(default_factory=dict)
    version: int = BSDF_VERSION

    def __post_init__(self) -> None:
        if self.version != BSDF_VERSION:
            raise ValueError(f"BSDF data of version {self.version}; this is version {BSDF_VERSION}")
        lam = _vector("wavelength", self.wavelength)
        th = _vector("theta_in", self.theta_in)
        te = _vector("theta_edges", self.theta_edges)
        pe = _vector("phi_edges", self.phi_edges)
        if lam[0] <= 0:
            raise ValueError("wavelength: values above 0 are needed")
        if th[0] < 0 or th[-1] >= math.pi / 2:
            raise ValueError("theta_in: angles in [0, π/2) are needed")
        if te.size < 2 or te[0] != 0 or not math.isclose(te[-1], math.pi / 2, rel_tol=1e-12):
            raise ValueError("theta_edges: from 0 to π/2")
        if pe.size < 2 or pe[0] != 0 or not math.isclose(pe[-1], math.pi, rel_tol=1e-12):
            raise ValueError("phi_edges: from 0 to π")
        for name, v in (
            ("wavelength", lam),
            ("theta_in", th),
            ("theta_edges", te),
            ("phi_edges", pe),
        ):
            object.__setattr__(self, name, v)
        plane = (th.size, lam.size)
        for name in ("reflectance", "transmittance", "absorptance"):
            a = np.asarray(getattr(self, name), dtype=float)
            if a.shape != plane or np.any(~np.isfinite(a)) or np.any(a < 0):
                raise ValueError(f"{name}: (J, L) = {plane} values ≥ 0 are needed")
            object.__setattr__(self, name, a)
        cube = (*plane, te.size - 1, pe.size - 1)
        for name in ("brdf", "btdf"):
            v = getattr(self, name)
            if v is None:
                continue
            a = np.asarray(v, dtype=float)
            if a.shape != cube or np.any(~np.isfinite(a)) or np.any(a < 0):
                raise ValueError(f"{name}: (J, L, K, P) = {cube} values ≥ 0 are needed")
            object.__setattr__(self, name, a)
        through = np.any(self.transmittance > 0) or self.btdf is not None
        if through and self.index_behind is None:
            raise ValueError("index_behind: transmission needs the index behind the surface")

    def bin_weights(self) -> FloatArray:
        """∫ cos θ dω of the (θo, Δφ) bins, (K, P)."""
        return bin_weights(self.theta_edges, self.phi_edges)

    def scattered_reflectance(self) -> FloatArray:
        """Diffusely reflected power per incident power, (J, L)."""
        if self.brdf is None:
            return np.zeros_like(self.reflectance)
        return np.asarray(np.einsum("jlkp,kp->jl", self.brdf, self.bin_weights()))

    def scattered_transmittance(self) -> FloatArray:
        """Diffusely transmitted power per incident power, (J, L)."""
        if self.btdf is None:
            return np.zeros_like(self.transmittance)
        return np.asarray(np.einsum("jlkp,kp->jl", self.btdf, self.bin_weights()))

    def balance(self) -> FloatArray:
        """R + T + scattered + A at every (θi, λ); 1 for consistent data, (J, L)."""
        return np.asarray(
            self.reflectance
            + self.transmittance
            + self.absorptance
            + self.scattered_reflectance()
            + self.scattered_transmittance()
        )

    def check(self, tol: float = 0.01) -> None:
        """ValueError if the energy balance misses 1 by more than `tol` anywhere."""
        dev = np.abs(self.balance() - 1.0)
        worst = float(dev.max())
        if worst > tol:
            j, k = np.unravel_index(int(dev.argmax()), dev.shape)
            angle = math.degrees(float(self.theta_in[j]))
            lam = float(self.wavelength[k])
            raise ValueError(
                f"energy balance off by {worst:.3g} (tolerance {tol:g}) at θi = {angle:.4g}°, "
                f"λ = {lam:.4g} µm"
            )


# ---------------------------------------------------------------------------------- analytic


def _values(v: float | Spectrum, wavelength: FloatArray) -> FloatArray:
    if isinstance(v, Spectrum):
        return v.at(wavelength)
    return np.full(wavelength.shape, float(v))


def _provenance(kind: str, **params: Any) -> dict[str, str]:
    return {
        "producer": kind,
        "rtt_fusion": __version__,
        "parameters": json.dumps(params, sort_keys=True),
    }


def lambert(
    albedo: float | Spectrum,
    wavelength: Any,
    theta_in: Any,
    theta_edges: Any,
    phi_edges: Any,
) -> Bsdf:
    """Lambertian reflector: f = albedo / π, the rest absorbed."""
    lam = _vector("wavelength", wavelength)
    th = _vector("theta_in", theta_in)
    rho = _values(albedo, lam)
    if np.any(rho < 0) or np.any(rho > 1):
        raise ValueError("albedo: values in 0 … 1 are needed")
    k, p = len(theta_edges) - 1, len(phi_edges) - 1
    brdf = np.broadcast_to((rho / math.pi)[None, :, None, None], (th.size, lam.size, k, p)).copy()
    zero = np.zeros((th.size, lam.size))
    return Bsdf(
        lam,
        th,
        np.asarray(theta_edges, dtype=float),
        np.asarray(phi_edges, dtype=float),
        zero,
        zero.copy(),
        np.broadcast_to(1 - rho, zero.shape).copy(),
        brdf=brdf,
        provenance=_provenance("analytic.lambert", albedo=rho.tolist()),
    )


def ggx_conductor(
    f0: float | Spectrum,
    roughness: float,
    wavelength: Any,
    theta_in: Any,
    theta_edges: Any,
    phi_edges: Any,
    sub: int = 8,
) -> Bsdf:
    """Rough metal as the path tracer's material "metal": GGX microfacets with α = roughness²,
    Schlick's Fresnel term with the head-on reflectance f0 and the separable Smith shadowing
    (Walter et al. 2007; Schlick 1994). Each bin holds the mean of f over the bin with respect to
    cos θ dω (sub × sub points, uniform in sin²θ and Δφ), so the table reflects exactly the power
    the bins receive; what single scattering loses is counted as absorption."""
    if not 0 < roughness <= 1:
        raise ValueError("roughness: a value in (0, 1] is needed")
    lam = _vector("wavelength", wavelength)
    th = _vector("theta_in", theta_in)
    te = np.asarray(theta_edges, dtype=float)
    pe = np.asarray(phi_edges, dtype=float)
    r0 = _values(f0, lam)
    alpha = roughness * roughness
    s2 = np.sin(te) ** 2
    frac = (np.arange(sub) + 0.5) / sub
    u = (s2[:-1, None] + np.diff(s2)[:, None] * frac[None, :]).reshape(-1)  # sin²θo, (K·sub)
    phi = (pe[:-1, None] + np.diff(pe)[:, None] * frac[None, :]).reshape(-1)  # Δφ, (P·sub)
    sin_o, cos_o = np.sqrt(u), np.sqrt(1 - u)
    # outgoing directions; azimuth π − Δφ (Δφ = 0: the mirror side)
    wo = np.stack(
        [
            -sin_o[:, None] * np.cos(phi)[None, :],
            sin_o[:, None] * np.sin(phi)[None, :],
            np.broadcast_to(cos_o[:, None], (u.size, phi.size)),
        ],
        axis=-1,
    )

    def g1(c: FloatArray) -> FloatArray:
        c = np.abs(c)
        return np.asarray(2 * c / (c + np.sqrt(alpha**2 + (1 - alpha**2) * c * c)))

    k, p = te.size - 1, pe.size - 1
    brdf = np.zeros((th.size, lam.size, k, p))
    for j, t in enumerate(th):
        wi = np.array([math.sin(t), 0.0, math.cos(t)])
        h = wo + wi
        h /= np.linalg.norm(h, axis=-1, keepdims=True)
        d = alpha**2 / (math.pi * (h[..., 2] ** 2 * (alpha**2 - 1) + 1) ** 2)
        ih = np.clip(h @ wi, 0.0, 1.0)
        geo = d * g1(wo[..., 2]) * g1(np.array(wi[2])) / (4 * wo[..., 2] * wi[2])
        for li, f0_l in enumerate(r0):
            f = (f0_l + (1 - f0_l) * (1 - ih) ** 5) * geo
            brdf[j, li] = f.reshape(k, sub, p, sub).mean(axis=(1, 3))
    zero = np.zeros((th.size, lam.size))
    probe = Bsdf(lam, th, te, pe, zero, zero.copy(), zero.copy(), brdf=brdf)
    return Bsdf(
        lam,
        th,
        te,
        pe,
        zero,
        zero.copy(),
        1 - probe.scattered_reflectance(),
        brdf=brdf,
        provenance=_provenance("analytic.ggx_conductor", f0=r0.tolist(), roughness=roughness),
    )


# --------------------------------------------------------------------- rough surfaces (M3a)


@dataclass(frozen=True)
class RefractiveIndex:
    """Complex refractive index n + i k over the vacuum wavelength (µm), linear between the
    points, constant outside. k ≥ 0 absorbs (docs/konventionen.md: Im ε ≥ 0)."""

    wavelength: FloatArray
    n: FloatArray
    k: FloatArray

    def __post_init__(self) -> None:
        w = _vector("wavelength", self.wavelength)
        n = _vector("n", self.n, increasing=False)
        k = _vector("k", self.k, increasing=False)
        if w[0] <= 0 or n.shape != w.shape or k.shape != w.shape:
            raise ValueError("RefractiveIndex: wavelengths above 0 and one n and k per wavelength")
        if np.any(n <= 0) or np.any(k < 0):
            raise ValueError("RefractiveIndex: n > 0 and k ≥ 0 are needed")
        for name, v in (("wavelength", w), ("n", n), ("k", k)):
            object.__setattr__(self, name, v)

    def at(self, wavelength: Any) -> Any:
        """n + i k at the wavelengths (µm)."""
        lam = np.asarray(wavelength, dtype=float)
        return np.interp(lam, self.wavelength, self.n) + 1j * np.interp(
            lam, self.wavelength, self.k
        )

    def permittivity(self, wavelength: Any) -> Any:
        return self.at(wavelength) ** 2

    def reflectance(self, wavelength: Any, theta: float) -> FloatArray:
        """Fresnel reflectance of the smooth interface from vacuum, unpolarised (Born/Wolf 1.5)."""
        eps = self.permittivity(wavelength)
        c = math.cos(theta)
        root = np.sqrt(eps - math.sin(theta) ** 2 + 0j)
        rs = (c - root) / (c + root)
        rp = (eps * c - root) / (eps * c + root)
        return np.asarray(0.5 * (np.abs(rs) ** 2 + np.abs(rp) ** 2))

    def absorbing(self, wavelength: Any) -> bool:
        """Whether light that enters is absorbed close to the surface (k > 1e-4)."""
        return bool(
            np.any(np.interp(np.asarray(wavelength, dtype=float), self.wavelength, self.k) > 1e-4)
        )


@dataclass(frozen=True)
class Topography:
    """A rough surface, isotropic: either statistics – `kind` "gaussian" or "exponential"
    autocorrelation, `rms` height and `correlation` length (mm) – or a measured `heights` map (mm)
    with the `pitch` of its points (mm). `psd` is the two-dimensional power spectral density over
    the spatial frequency |f| (1/mm), normalised to ∫ S d²f = rms²."""

    kind: str = "gaussian"
    rms: float = 0.0
    correlation: float = 0.0
    heights: FloatArray | None = None
    pitch: float = 0.0
    # the radially averaged spectrum of a height map: frequencies and values (set from heights)
    spectrum_f: FloatArray | None = None
    spectrum_s: FloatArray | None = None

    def __post_init__(self) -> None:
        if self.heights is not None:
            h = np.asarray(self.heights, dtype=float)
            if h.ndim != 2 or min(h.shape) < 8 or not self.pitch > 0:
                raise ValueError(
                    "heights: a map of at least 8 × 8 points and a pitch > 0 are needed"
                )
            if self.spectrum_f is None or self.spectrum_s is None:
                f, s = _radial_psd(h, float(self.pitch))
                object.__setattr__(self, "spectrum_f", f)
                object.__setattr__(self, "spectrum_s", s)
            object.__setattr__(self, "heights", h)
            object.__setattr__(self, "kind", "map")
            object.__setattr__(self, "rms", float(np.std(h)))
            return
        if self.kind not in ("gaussian", "exponential"):
            raise ValueError("kind: gaussian or exponential (or a height map)")
        if not self.rms >= 0 or not self.correlation > 0:
            raise ValueError("rms ≥ 0 and correlation > 0 are needed")

    def psd(self, f: Any) -> FloatArray:
        """S(|f|) in mm⁴ for |f| in 1/mm (Church, Jenkinson, Zavada 1979: Gaussian
        π σ² ℓ² exp(−(π ℓ f)²), exponential 2π σ² ℓ² / (1 + (2π ℓ f)²)^(3/2))."""
        f = np.abs(np.asarray(f, dtype=float))
        if self.kind == "map":
            assert self.spectrum_f is not None and self.spectrum_s is not None
            return np.asarray(np.interp(f, self.spectrum_f, self.spectrum_s, right=0.0))
        s2, ell = self.rms**2, self.correlation
        if self.kind == "gaussian":
            return np.asarray(math.pi * s2 * ell**2 * np.exp(-((math.pi * ell * f) ** 2)))
        return np.asarray(2 * math.pi * s2 * ell**2 / (1 + (2 * math.pi * ell * f) ** 2) ** 1.5)


def _radial_psd(h: FloatArray, pitch: float) -> tuple[FloatArray, FloatArray]:
    """Periodogram of a height map with a Hann window, averaged over rings of |f|: S(f_k) =
    |FFT(h w)|² Δ² / (N_x N_y ⟨w²⟩), so that Σ S Δf² is the mean square height."""
    nx, ny = h.shape
    w = np.outer(np.hanning(nx), np.hanning(ny))
    spec = np.abs(np.fft.fft2((h - h.mean()) * w)) ** 2 * pitch**2 / (nx * ny * np.mean(w**2))
    fx, fy = np.fft.fftfreq(nx, pitch), np.fft.fftfreq(ny, pitch)
    radius = np.hypot(*np.meshgrid(fx, fy, indexing="ij"))
    step = 1.0 / (max(nx, ny) * pitch)
    ring = np.round(radius / step).astype(int)
    counts = np.bincount(ring.ravel())
    sums = np.bincount(ring.ravel(), weights=spec.ravel())
    keep = counts > 0
    f = np.arange(counts.size)[keep] * step
    return np.asarray(f), np.asarray(sums[keep] / counts[keep])


def rayleigh_rice_brdf(
    nk: RefractiveIndex, topo: Topography, wavelength: float, theta_i: Any, theta_s: Any, dphi: Any
) -> Any:
    """Diffuse BRDF (1/sr, unpolarised) of a slightly rough surface by the Rayleigh–Rice
    perturbation theory (Church, Jenkinson, Zavada 1979; Stover, Optical Scattering, ch. 5):
    f = (16π²/λ⁴) cos θi cos θs Q S(f), Q the mean of the four polarisation factors Q_ss, Q_sp,
    Q_ps, Q_pp over the incident polarisation, f the spatial frequency
    ((sin θs cos Δφ − sin θi)/λ, sin θs sin Δφ / λ). Δφ = 0 on the side of the mirror direction.
    Valid for σ ≪ λ; λ in µm."""
    ti, ts, ph = (np.asarray(v, dtype=float) for v in (theta_i, theta_s, dphi))
    lam = wavelength * 1e-3  # mm
    eps = complex(nk.permittivity(wavelength))
    si, ci, ss, cs = np.sin(ti), np.cos(ti), np.sin(ts), np.cos(ts)
    ri, rs = np.sqrt(eps - si**2 + 0j), np.sqrt(eps - ss**2 + 0j)
    a_i, a_s = ci + ri, cs + rs  # s denominators
    b_i, b_s = eps * ci + ri, eps * cs + rs  # p denominators
    cp, sp = np.cos(ph), np.sin(ph)
    q_ss = np.abs((eps - 1) * cp / (a_i * a_s)) ** 2
    q_sp = np.abs((eps - 1) * rs * sp / (a_i * b_s)) ** 2
    q_ps = np.abs((eps - 1) * ri * sp / (b_i * a_s)) ** 2
    q_pp = np.abs((eps - 1) * (ri * rs * cp - eps * si * ss) / (b_i * b_s)) ** 2
    q = 0.5 * (q_ss + q_sp + q_ps + q_pp)
    f = np.hypot(ss * cp - si, ss * sp) / lam
    return 16 * math.pi**2 / lam**4 * ci * cs * q * topo.psd(f)


def rayleigh_rice(
    nk: RefractiveIndex,
    topo: Topography,
    wavelength: Any,
    theta_in: Any,
    theta_edges: Any,
    phi_edges: Any,
    sub: int = 4,
) -> Bsdf:
    """The BSDF of a slightly rough interface from vacuum: coherent reflection R_F exp(−(4πσ cos θi
    / λ)²) (Debye–Waller), the Rayleigh–Rice BRDF averaged over each bin (sub × sub points uniform
    in sin²θ and Δφ), and either coherent transmission 1 − R_F into the medium (n real enough) or
    absorption (k > 1e-4). Where the approximation sends out more than the smooth surface reflects
    (σ not ≪ λ), the scattered part is scaled down to keep the energy balance; the provenance
    records the largest such factor."""
    lam = _vector("wavelength", wavelength)
    th = _vector("theta_in", theta_in)
    te, pe = np.asarray(theta_edges, dtype=float), np.asarray(phi_edges, dtype=float)
    s2 = np.sin(te) ** 2
    frac = (np.arange(sub) + 0.5) / sub
    u = (s2[:-1, None] + np.diff(s2)[:, None] * frac[None, :]).reshape(-1)
    phi = (pe[:-1, None] + np.diff(pe)[:, None] * frac[None, :]).reshape(-1)
    theta_s = np.arcsin(np.sqrt(u))
    k, p = te.size - 1, pe.size - 1
    brdf = np.zeros((th.size, lam.size, k, p))
    refl = np.zeros((th.size, lam.size))
    trans = np.zeros_like(refl)
    absorbing = nk.absorbing(lam)
    for li, w in enumerate(lam):
        for j, t in enumerate(th):
            f = rayleigh_rice_brdf(nk, topo, float(w), t, theta_s[:, None], phi[None, :])
            brdf[j, li] = f.reshape(k, sub, p, sub).mean(axis=(1, 3))
            r_f = float(nk.reflectance([w], float(t))[0])
            refl[j, li] = r_f * math.exp(
                -((4 * math.pi * topo.rms * math.cos(t) / (w * 1e-3)) ** 2)
            )
            trans[j, li] = 0.0 if absorbing else 1.0 - r_f
    weights = bin_weights(te, pe)
    scattered = np.einsum("jlkp,kp->jl", brdf, weights)
    room = np.clip(1 - refl - trans, 0.0, None)
    scale = np.where(scattered > room, room / np.where(scattered > 0, scattered, 1.0), 1.0)
    brdf *= scale[:, :, None, None]
    absorptance = np.clip(1 - refl - trans - scattered * scale, 0.0, None)
    index = None if absorbing else Spectrum(lam, np.real(nk.at(lam)))
    return Bsdf(
        lam,
        th,
        te,
        pe,
        refl,
        trans,
        absorptance,
        brdf=brdf,
        index_behind=index,
        provenance=_provenance(
            "rayleigh_rice",
            rms_mm=topo.rms,
            topography=topo.kind,
            correlation_mm=topo.correlation,
            scattered_scaled_by=float(scale.min()),
        ),
    )


# --------------------------------------------------------------------- particles (M4a)


@dataclass(frozen=True)
class ParticleScatter:
    """How one particle (orientation-averaged, unpolarised) scatters in its host, over the vacuum
    wavelength (µm): cross sections (mm²) and the phase function p(μ) per steradian over the cosine
    μ of the scattering angle (`mu`, increasing from −1 to 1), normalised to 2π ∫ p dμ = 1. `volume`
    (mm³) turns a volume fraction into a number density; `n_host` is the index it was computed
    in."""

    wavelength: FloatArray
    sigma_sca: FloatArray
    sigma_abs: FloatArray
    mu: FloatArray
    phase: FloatArray
    volume: float
    n_host: FloatArray
    provenance: dict[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        lam = _vector("wavelength", self.wavelength)
        mu = _vector("mu", self.mu)
        if not (math.isclose(mu[0], -1.0) and math.isclose(mu[-1], 1.0)):
            raise ValueError("mu: from −1 to 1")
        for name in ("sigma_sca", "sigma_abs", "n_host"):
            a = np.asarray(getattr(self, name), dtype=float)
            if a.shape != lam.shape or np.any(a < 0):
                raise ValueError(f"{name}: one value ≥ 0 per wavelength")
            object.__setattr__(self, name, a)
        ph = np.asarray(self.phase, dtype=float)
        if ph.shape != (lam.size, mu.size) or np.any(ph < 0):
            raise ValueError("phase: (wavelengths, mu) values ≥ 0")
        if not self.volume > 0:
            raise ValueError("volume: > 0")
        object.__setattr__(self, "wavelength", lam)
        object.__setattr__(self, "mu", mu)
        object.__setattr__(self, "phase", ph)

    def asymmetry(self) -> FloatArray:
        """g = ⟨cos θ⟩ per wavelength."""
        return np.asarray(2 * math.pi * np.trapezoid(self.phase * self.mu, self.mu, axis=1))


def mie_coefficients(m: complex, x: float) -> tuple[Any, Any, Any]:
    """Mie coefficients a_n, b_n of a sphere (Bohren & Huffman 1983, ch. 4; e^(−iωt), m = n + ik
    relative to the host): (n, a, b), up to x + 4 x^(1/3) + 2 terms. Riccati–Bessel functions by
    upward recurrence for ψ(x), ξ(x) and the logarithmic derivative D_n(mx) by downward
    recurrence."""
    nmax = int(x + 4 * x ** (1 / 3) + 2)
    mx = m * x
    nmx = int(max(nmax, abs(mx)) + 16)
    d = np.zeros(nmx + 1, dtype=complex)  # D_n(mx) downward
    for k in range(nmx, 0, -1):
        d[k - 1] = k / mx - 1 / (d[k] + k / mx)
    n = np.arange(1, nmax + 1)
    psi = np.zeros(nmax + 1)
    chi = np.zeros(nmax + 1)
    psi[0], chi[0] = math.sin(x), math.cos(x)
    psi_m1, chi_m1 = math.cos(x), -math.sin(x)
    a = np.zeros(nmax, dtype=complex)
    b = np.zeros(nmax, dtype=complex)
    for k in range(1, nmax + 1):
        prev2_psi = psi_m1 if k == 1 else psi[k - 2]
        prev2_chi = chi_m1 if k == 1 else chi[k - 2]
        psi[k] = (2 * k - 1) / x * psi[k - 1] - prev2_psi
        chi[k] = (2 * k - 1) / x * chi[k - 1] - prev2_chi
        xi, xi1 = psi[k] - 1j * chi[k], psi[k - 1] - 1j * chi[k - 1]
        da = d[k] / m + k / x
        db = d[k] * m + k / x
        a[k - 1] = (da * psi[k] - psi[k - 1]) / (da * xi - xi1)
        b[k - 1] = (db * psi[k] - psi[k - 1]) / (db * xi - xi1)
    return n, a, b


def mie_particle(
    particle: RefractiveIndex,
    n_host: float,
    radius: float,
    wavelength: Any,
    n_mu: int = 721,
) -> ParticleScatter:
    """A sphere of `radius` (mm) in a host of real index n_host by the Mie series."""
    lam = _vector("wavelength", wavelength)
    mu = np.linspace(-1.0, 1.0, n_mu)
    sca, ab, phase = [], [], []
    for w in lam:
        k = 2 * math.pi * n_host / (w * 1e-3)  # 1/mm in the host
        n, a, b = mie_coefficients(complex(particle.at(w)) / n_host, k * radius)
        c_sca = 2 * math.pi / k**2 * float(np.sum((2 * n + 1) * (np.abs(a) ** 2 + np.abs(b) ** 2)))
        c_ext = 2 * math.pi / k**2 * float(np.sum((2 * n + 1) * np.real(a + b)))
        pi_ = np.zeros((n.size, mu.size))
        tau = np.zeros_like(pi_)
        pi_[0], tau[0] = 1.0, mu
        if n.size > 1:
            pi_[1] = 3 * mu
            tau[1] = 2 * mu * pi_[1] - 3 * pi_[0]
        for j in range(2, n.size):
            nn = j + 1
            pi_[j] = ((2 * nn - 1) * mu * pi_[j - 1] - nn * pi_[j - 2]) / (nn - 1)
            tau[j] = nn * mu * pi_[j] - (nn + 1) * pi_[j - 1]
        f = ((2 * n + 1) / (n * (n + 1)))[:, None]
        s1 = np.sum(f * (a[:, None] * pi_ + b[:, None] * tau), axis=0)
        s2 = np.sum(f * (a[:, None] * tau + b[:, None] * pi_), axis=0)
        p = (np.abs(s1) ** 2 + np.abs(s2) ** 2) / (2 * k**2 * c_sca)
        sca.append(c_sca)
        ab.append(max(c_ext - c_sca, 0.0))
        phase.append(p / (2 * math.pi * np.trapezoid(p, mu)))  # exact normalisation on the grid
    return ParticleScatter(
        lam,
        np.array(sca),
        np.array(ab),
        mu,
        np.array(phase),
        4 / 3 * math.pi * radius**3,
        np.full(lam.size, n_host),
        provenance=_provenance("mie", radius_mm=radius, n_host=n_host),
    )


def birefringent_particle(
    principal: Any,
    n_host: float,
    radius: float,
    wavelength: Any,
    n_mu: int = 721,
) -> ParticleScatter:
    """A sphere of an anisotropic material (principal indices `principal`: three RefractiveIndex,
    e.g. (n_o, n_o, n_e) for a uniaxial crystal) of `radius` (mm), averaged over its orientations –
    approximated by three isotropic Mie spheres, one per principal index, with equal weights:
    cross sections averaged, phase functions weighted by their scattering.

    Exact for a sphere in the Rayleigh limit (its polarisability tensor is diagonal in the
    principal frame with the isotropic values, and the orientation average of |α ê|² is the mean of
    the three); beyond it an estimate that grows worse with the size and the birefringence – the
    rigorous result comes from hp-FEM (adapters.hpfem.particle_scatter)."""
    indices = list(principal)
    if len(indices) != 3:
        raise ValueError("principal: three refractive indices (n_o, n_o, n_e for uniaxial)")
    parts = [mie_particle(n, n_host, radius, wavelength, n_mu) for n in indices]
    sca = np.mean([p.sigma_sca for p in parts], axis=0)
    ab = np.mean([p.sigma_abs for p in parts], axis=0)
    phase = (
        np.sum([p.phase * p.sigma_sca[:, None] for p in parts], axis=0)
        / (3 * np.maximum(sca, 1e-300))[:, None]
    )
    lam = parts[0].wavelength
    return ParticleScatter(
        lam,
        sca,
        ab,
        parts[0].mu,
        phase,
        4 / 3 * math.pi * radius**3,
        np.full(lam.size, n_host),
        provenance=_provenance(
            "mie.birefringent",
            radius_mm=radius,
            n_host=n_host,
            principal=[[complex(n.at(float(w))).real for w in lam] for n in indices],
        ),
    )


# ------------------------------------------------------------------------- grids and mixtures


def _lerp_axis(a: FloatArray, old: FloatArray, new: FloatArray, axis: int) -> FloatArray:
    """Linear interpolation of `a` along `axis` from the grid `old` to `new` (constant outside)."""
    if old.size == 1:
        return np.asarray(np.repeat(np.take(a, [0], axis=axis), new.size, axis=axis))
    i = np.clip(np.searchsorted(old, new, side="right") - 1, 0, old.size - 2)
    w = np.clip((new - old[i]) / (old[i + 1] - old[i]), 0.0, 1.0)
    shape = [1] * a.ndim
    shape[axis] = new.size
    lo, hi = np.take(a, i, axis=axis), np.take(a, i + 1, axis=axis)
    return np.asarray(lo * (1 - w).reshape(shape) + hi * w.reshape(shape))


def _overlaps(old: FloatArray, new: FloatArray) -> FloatArray:
    """Lengths of the overlaps of the intervals of `old` (rows) with those of `new` (columns)."""
    lo = np.maximum(old[:-1, None], new[None, :-1])
    hi = np.minimum(old[1:, None], new[None, 1:])
    return np.asarray(np.clip(hi - lo, 0.0, None))


def resample(
    bsdf: Bsdf,
    wavelength: Any = None,
    theta_in: Any = None,
    theta_edges: Any = None,
    phi_edges: Any = None,
) -> Bsdf:
    """`bsdf` on other grids (None: keep that grid). Along λ and θi linear (constant outside); the
    bins are averaged over their overlaps in (sin²θo, Δφ), the measure in which cos θ dω is
    uniform – so the power each incidence sends out is kept exactly."""
    lam = bsdf.wavelength if wavelength is None else _vector("wavelength", wavelength)
    th = bsdf.theta_in if theta_in is None else _vector("theta_in", theta_in)
    te = bsdf.theta_edges if theta_edges is None else _vector("theta_edges", theta_edges)
    pe = bsdf.phi_edges if phi_edges is None else _vector("phi_edges", phi_edges)

    def plane(a: FloatArray) -> FloatArray:
        return _lerp_axis(_lerp_axis(a, bsdf.theta_in, th, 0), bsdf.wavelength, lam, 1)

    s_old, s_new = np.sin(bsdf.theta_edges) ** 2, np.sin(te) ** 2
    rows = _overlaps(s_old, s_new) / np.diff(s_new)[None, :]  # (K_old, K_new)
    cols = _overlaps(bsdf.phi_edges, pe) / np.diff(pe)[None, :]  # (P_old, P_new)

    def cube(f: FloatArray | None) -> FloatArray | None:
        if f is None:
            return None
        g = plane(f)
        return np.asarray(np.einsum("jlkp,kq,pr->jlqr", g, rows, cols))

    return Bsdf(
        lam,
        th,
        te,
        pe,
        plane(bsdf.reflectance),
        plane(bsdf.transmittance),
        plane(bsdf.absorptance),
        brdf=cube(bsdf.brdf),
        btdf=cube(bsdf.btdf),
        index_behind=bsdf.index_behind,
        provenance={**bsdf.provenance, "resampled": "true"},
    )


def mix(a: Bsdf, b: Bsdf, weight: float) -> Bsdf:
    """(1 − weight) a + weight b, on the grids of `a` (`b` resampled). Both must refract into the
    same medium if both transmit coherently or diffusely."""
    if not 0 <= weight <= 1:
        raise ValueError("weight: a value in 0 … 1 is needed")
    c = resample(b, a.wavelength, a.theta_in, a.theta_edges, a.phi_edges)
    index = a.index_behind or c.index_behind
    if a.index_behind is not None and c.index_behind is not None:
        if not np.allclose(a.index_behind.at(a.wavelength), c.index_behind.at(a.wavelength)):
            raise ValueError("the mixed BSDFs refract into media of different index")

    def blend(x: FloatArray | None, y: FloatArray | None) -> FloatArray | None:
        if x is None and y is None:
            return None
        xs = np.zeros_like(y) if x is None else x
        ys = np.zeros_like(x) if y is None else y
        return np.asarray((1 - weight) * xs + weight * ys)

    def plain(x: FloatArray, y: FloatArray) -> FloatArray:
        return np.asarray((1 - weight) * x + weight * y)

    return Bsdf(
        a.wavelength,
        a.theta_in,
        a.theta_edges,
        a.phi_edges,
        plain(a.reflectance, c.reflectance),
        plain(a.transmittance, c.transmittance),
        plain(a.absorptance, c.absorptance),
        brdf=blend(a.brdf, c.brdf),
        btdf=blend(a.btdf, c.btdf),
        index_behind=index,
        provenance={
            "producer": "mix",
            "rtt_fusion": __version__,
            "parameters": json.dumps(
                {
                    "weight": weight,
                    "a": a.provenance.get("producer", ""),
                    "b": b.provenance.get("producer", ""),
                },
                sort_keys=True,
            ),
        },
    )


# --------------------------------------------------------------------------------------- files


def save(bsdf: Bsdf, path: str | Path) -> None:
    """Writes `bsdf` as a `.bsdf` file: a zip of its port data (handle plus `.npy` arrays)."""
    with tempfile.TemporaryDirectory() as tmp:
        handle = portdata.write(bsdf, tmp)
        with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
            z.writestr(_HANDLE, json.dumps(handle))
            for f in sorted(Path(tmp).iterdir()):
                z.write(f, f.name)


def load(path: str | Path) -> Bsdf:
    """Reads a `.bsdf` file (ValueError if it holds no BSDF of this version)."""
    with tempfile.TemporaryDirectory() as tmp, zipfile.ZipFile(path) as z:
        for name in z.namelist():
            if "/" in name or "\\" in name or name.startswith("."):
                raise ValueError(f"{path}: unexpected entry {name!r}")
        z.extractall(tmp)
        handle = json.loads((Path(tmp) / _HANDLE).read_text())
        value = portdata.read(handle, tmp)
    if not isinstance(value, Bsdf):
        raise ValueError(f"{path}: no BSDF inside")
    return value
