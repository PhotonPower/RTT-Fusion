"""Adapter for CliffordBem (boundary elements for particles), stage R4.

Interface: docs/schnittstelle.md. Representation S (plane waves) at two port planes in front of
(z_front) and behind (z_back) the particle; the particle is a closed body with its centre at
`center_mm` in the RTT frame.

Conversions (only here):

- units: CliffordBem lengths in µm (L = 1 µm), ω = k₀ = 2π/λ[µm]; ports in mm;
- incident plane waves (phase 1 at the front-port origin (0, 0, z_front)) → one
  `AngularSpectrumField` with focus at that origin in body coordinates (CliffordBem docs/python.md:
  E = Σ a_j exp(i k k̂_j·(x − x_f)), time factor e^(−iωt) as in Raytatouille);
- scattered field → plane waves: the far field E∞ (E_s ≈ E∞ e^(ikr)/r, CliffordBem `far_field_E`,
  consistent with σ_ext = 4π/k·Im(p*·E∞(d))) gives the exact angular spectrum of the radiated
  field in a half space beyond the body (Weyl): E_s(r) = (ik/2π) ∫ E∞(k̂) e^(ik k̂·(r − c)) dΩ over
  the hemisphere of propagation; discretised with Gauss-Legendre in cos θ and a uniform φ grid.
  Each output wave carries amplitude (ik/2π)·w_j·E∞(k̂_j)·e^(ik k̂_j·(P₀ − c)) with P₀ the port
  origin; evanescent waves are left out (ports ≥ about a wavelength from the body).

Outputs: "front" = backscattered waves (direction −1); "back" = incident waves propagated to the
back port plus forward-scattered waves (direction +1). Light may also come in at the back port
(direction −1, L5): then "back" holds the backscattered waves (direction +1) and "front" the
transmitted and forward-scattered ones (direction −1), with "front_scattered" alone.

Many incidences (L4, `apply_many`): one BEM operator per wavelength anyway; with recycling the
Krylov subspace of earlier solves is reused (CliffordBem `use_recycling`), results equal to the
solver tolerance.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from rtt_fusion import __version__
from rtt_fusion._types import ComplexArray
from rtt_fusion.convert import far_field_to_spectrum, hemisphere
from rtt_fusion.ports import PlaneWaves, Port

ADAPTER_VERSION = "0.1.0"
UM_PER_MM = 1000.0


def _cb() -> Any:
    import cliffordbem

    return cliffordbem


@dataclass(frozen=True)
class Structure:
    """Particle and ports.

    Attributes:
        mesh: CliffordBem `TriangleMesh` in µm, centred on the particle centre.
        eps_particle: relative permittivity of the particle.
        n_background: real refractive index around the particle (and at the ports).
        center_mm: particle centre in the RTT frame (mm).
        z_front_mm, z_back_mm: port planes (mm), in front of and behind the particle.
        tol: GMRES tolerance of the BEM solve.
    """

    mesh: Any
    eps_particle: complex
    n_background: float
    center_mm: tuple[float, float, float]
    z_front_mm: float
    z_back_mm: float
    tol: float = 1e-8


@dataclass
class Handle:
    structure: Structure
    wavelengths_um: tuple[float, ...]
    content_hash: str
    _problems: dict[float, Any] = field(default_factory=dict, repr=False)
    _recycling: set[float] = field(default_factory=set, repr=False)


def describe() -> dict[str, Any]:
    cb = _cb()
    return {
        "name": "CliffordBem",
        "version": str(cb.__version__),
        "adapter_version": ADAPTER_VERSION,
        "method": "boundary elements in Cl3(C), H-matrices, GMRES",
        "representation": "S",
        "ports": [
            {"name": "front", "plane": "z_front", "in": "+z", "out": "-z (backscattered)"},
            {"name": "back", "plane": "z_back", "out": "+z (incident + forward scattered)"},
        ],
        "linear": True,
        "reciprocal": True,
        "operator": False,
        "deterministic": {"cpu": "OpenMP reductions: in tolerance"},
        "conventions_of_solver": [
            "lengths in um (L = 1 um), omega = k0 = 2 pi / lambda[um]",
            "incident field: AngularSpectrumField, focus = front-port origin",
            "far field E_s ~ E_inf exp(ikr)/r -> plane waves via the Weyl expansion",
        ],
        "validity": [
            "ports outside the smallest slab containing the body; evanescent waves left out",
            "flat triangles: about 1-3 % in cross sections at 720-2000 triangles (Mie)",
        ],
    }


def prepare(structure: Structure, wavelengths_um: list[float] | tuple[float, ...]) -> Handle:
    s = structure
    points = np.asarray(s.mesh.points, dtype=np.float64)
    zmin = s.center_mm[2] + points[:, 2].min() / UM_PER_MM
    zmax = s.center_mm[2] + points[:, 2].max() / UM_PER_MM
    if not (s.z_front_mm < zmin and s.z_back_mm > zmax):
        raise ValueError("ports must lie in front of and behind the body")
    if not wavelengths_um:
        raise ValueError("at least one wavelength is required")
    h = hashlib.sha256()
    h.update(
        f"rtt_fusion {__version__} cbem-adapter {ADAPTER_VERSION} {_cb().__version__}".encode()
    )
    h.update(points.tobytes())
    h.update(np.asarray(s.mesh.triangles, dtype=np.int64).tobytes())
    h.update(
        repr(
            (complex(s.eps_particle), s.n_background, s.center_mm, s.z_front_mm, s.z_back_mm, s.tol)
        ).encode()
    )
    h.update(np.asarray(wavelengths_um, dtype=np.float64).tobytes())
    return Handle(s, tuple(float(w) for w in wavelengths_um), h.hexdigest())


def front_port(handle: Handle, wavelength_um: float, direction: int = 1) -> Port:
    s = handle.structure
    return Port(s.z_front_mm, direction, complex(s.n_background), wavelength_um)


def back_port(handle: Handle, wavelength_um: float) -> Port:
    s = handle.structure
    return Port(s.z_back_mm, 1, complex(s.n_background), wavelength_um)


def _problem(handle: Handle, wavelength_um: float) -> Any:
    if wavelength_um not in handle.wavelengths_um:
        raise ValueError("wavelength was not prepared")
    if wavelength_um not in handle._problems:
        cb = _cb()
        s = handle.structure
        omega = 2 * np.pi / wavelength_um
        handle._problems[wavelength_um] = cb.ScatteringProblem(
            s.mesh,
            cb.Medium(eps=complex(s.eps_particle)),
            omega,
            outer=cb.Medium(eps=s.n_background**2),
        )
    return handle._problems[wavelength_um]


@dataclass(frozen=True)
class Scattering:
    """BEM solution of one incidence (body coordinates in µm).

    Attributes:
        field: the CliffordBem incident field (AngularSpectrumField).
        rhs: incident trace b; h: total trace; h_scat = h − b.
        k_um: wavenumber in the background (1/µm).
    """

    field: Any
    rhs: ComplexArray
    h: ComplexArray
    k_um: float

    @property
    def h_scat(self) -> ComplexArray:
        return np.asarray(self.h - self.rhs)


def _incident_side(handle: Handle, p: Port) -> str:
    """ "front" (front port, direction +1) or "back" (back port, direction −1)."""
    s = handle.structure
    if complex(p.index) == complex(s.n_background):
        if p.direction == 1 and p.z == s.z_front_mm:
            return "front"
        if p.direction == -1 and p.z == s.z_back_mm:
            return "back"
    raise ValueError(
        "incident waves must be on the front port with direction +1 or on the back port with "
        "direction -1"
    )


def scatter(handle: Handle, incident: PlaneWaves) -> Scattering:
    """Solve the BEM for plane waves incident on the front port (+z) or the back port (−z)."""
    cb = _cb()
    s = handle.structure
    p = incident.port
    _incident_side(handle, p)
    problem = _problem(handle, p.wavelength_um)
    k_um = s.n_background * 2 * np.pi / p.wavelength_um
    kz = p.kz(incident.kx, incident.ky)
    if np.any(np.abs(np.imag(kz)) > 0):
        raise ValueError("incident waves must propagate")
    k_mm = k_um * UM_PER_MM
    dirs = np.column_stack([incident.kx, incident.ky, p.direction * np.real(kz)]) / k_mm
    amps = np.column_stack([incident.field[:, 0], incident.field[:, 1], incident.ez()])
    origin = (np.array([0.0, 0.0, p.z]) - np.asarray(s.center_mm)) * UM_PER_MM
    medium = cb.Medium(eps=s.n_background**2)
    fld = cb.AngularSpectrumField(medium, 2 * np.pi / p.wavelength_um, dirs, amps, focus=origin)
    b = np.asarray(fld.project(s.mesh, medium))
    r = problem.solve_rhs(b, cb.SolveOptions(tol=s.tol))
    return Scattering(fld, b, np.asarray(r.h), k_um)


def scattered_plane_waves(
    handle: Handle, sol: Scattering, port: Port, n_theta: int = 48, n_phi: int = 96
) -> PlaneWaves:
    """Scattered field at a port as plane waves (`rtt_fusion.convert.far_field_to_spectrum`)."""
    cb = _cb()
    s = handle.structure
    dirs, w = hemisphere(n_theta, n_phi, port.direction == 1)
    e_um = np.asarray(
        cb.far_field_E(s.mesh, sol.h_scat, sol.k_um, s.n_background**2, dirs), dtype=np.complex128
    )
    # E∞ with r in µm → r in mm: E∞/r is invariant, so E∞[mm] = E∞[µm]·1e-3
    return far_field_to_spectrum(port, np.asarray(s.center_mm), dirs, w, e_um / UM_PER_MM)


def apply(
    handle: Handle, incident: PlaneWaves, n_theta: int = 48, n_phi: int = 96
) -> dict[str, PlaneWaves]:
    """Plane waves on the front port → backscattered (front) and transmitted + scattered (back);
    on the back port (direction −1) the same mirrored: backscattered (back), transmitted +
    scattered (front) and "front_scattered"."""
    side = _incident_side(handle, incident.port)
    sol = scatter(handle, incident)
    p = incident.port
    front_out = front_port(handle, p.wavelength_um, -1)
    back_out = back_port(handle, p.wavelength_um)
    near, far = (front_out, back_out) if side == "front" else (back_out, front_out)
    reflected = scattered_plane_waves(handle, sol, near, n_theta, n_phi)
    far_s = scattered_plane_waves(handle, sol, far, n_theta, n_phi)
    dz = handle.structure.z_back_mm - handle.structure.z_front_mm  # path between the ports
    inc_far = np.asarray(incident.field) * np.exp(1j * p.kz(incident.kx, incident.ky) * dz)[:, None]
    through = PlaneWaves(
        far_s.port,
        np.concatenate([incident.kx, far_s.kx]),
        np.concatenate([incident.ky, far_s.ky]),
        np.concatenate([inc_far, far_s.field]).astype(np.complex128),
    )
    # the far side mixes the incident waves (discrete or with their own weights) and the
    # scattered spectrum, so it carries no common solid-angle weights; "*_scattered" carries them.
    other = "back" if side == "front" else "front"
    return {side: reflected, other: through, f"{other}_scattered": far_s}


def apply_many(
    handle: Handle,
    incidents: list[PlaneWaves],
    n_theta: int = 48,
    n_phi: int = 96,
    recycle: bool = True,
) -> list[dict[str, PlaneWaves]]:
    """`apply` for many incidences (L4). With `recycle` the BEM solves of a wavelength reuse
    their Krylov subspace (CliffordBem recycling, switched on for that wavelength from then on);
    results equal `apply` to the solver tolerance."""
    if recycle:
        for wl in {inc.port.wavelength_um for inc in incidents}:
            if wl not in handle._recycling:
                _problem(handle, wl).use_recycling()
                handle._recycling.add(wl)
    return [apply(handle, inc, n_theta, n_phi) for inc in incidents]


def estimate(handle: Handle) -> dict[str, float]:
    n = len(handle.structure.mesh.triangles)
    return {"seconds": 4e-3 * n * np.log(max(n, 2)), "memory_bytes": 2e4 * n * np.log(max(n, 2))}


# ------------------------------------------------- particles in a coating (ADR 0011 of Raytatouille
# Fusion, stage M4a): orientation-averaged cross sections and phase function


def particle_mesh(shape: str, radius_um: float, level: int = 3, path: str = "") -> Any:
    """A CliffordBem mesh in µm: "sphere" (curved elements, `level` of the icosphere) or "gmsh" (a
    file at `path`, read with curved elements)."""
    cb = _cb()
    if shape == "sphere":
        return cb.quadratic_icosphere(int(level), float(radius_um))
    if shape == "gmsh":
        return cb.read_gmsh_quadratic(path)
    raise ValueError("shape: sphere or gmsh")


def particle_scatter(
    mesh: Any,
    particle: Any,
    n_host: float,
    wavelengths_um: Any,
    orientations: int = 26,
    n_mu: int = 61,
    n_phi: int = 12,
    tol: float = 1e-6,
) -> Any:
    """`material.ParticleScatter` of a particle (CliffordBem mesh in µm, refractive index
    `particle`: material.RefractiveIndex) in a host of real index n_host, averaged over the
    orientations of a Lebedev rule (1, 6, 14 or 26 incidence directions, both polarisations):
    σ_ext from the optical theorem (CliffordBem), dσ/dΩ = |E∞|² for unit amplitude (E∞ = vector
    part / √ε), σ_sca = ∫ dσ/dΩ dΩ (Gauss–Legendre in cos θ around the incidence, uniform in φ),
    σ_abs = σ_ext − σ_sca. Same time factor e^(−iωt) and n + ik as here.

    Accuracy: σ_sca and the phase function follow the mesh closely (curved icosphere level 3:
    0.1 %); σ_abs is a difference, so for a weak absorber its error is the mesh error times
    σ_ext/σ_abs (level 3, σ_abs ≈ σ_ext / 50: about 7 %). A lossless particle (k = 0) gets
    σ_abs = 0 exactly."""
    from rtt_fusion import material as mt

    cb = _cb()
    curved = isinstance(mesh, cb.QuadraticMesh)
    lam = np.asarray(wavelengths_um, dtype=float)
    dirs, weights = (np.asarray(a) for a in cb.lebedev(int(orientations)))
    x, wx = np.polynomial.legendre.leggauss(n_mu)
    phi = 2 * np.pi * (np.arange(n_phi) + 0.5) / n_phi
    outer = cb.Medium(eps=n_host**2)
    sca, ab, phases = [], [], []
    for w in lam:
        omega = 2 * np.pi / w
        eps_p = complex(particle.at(w)) ** 2
        problem = (cb.CurvedScatteringProblem if curved else cb.ScatteringProblem)(
            mesh, cb.Medium(eps=eps_p), omega, outer=outer
        )
        k = n_host * omega
        intensity = np.zeros(n_mu)
        ext = 0.0
        for d, wq in zip(dirs, weights, strict=True):
            d = d / np.linalg.norm(d)
            helper = np.array([1.0, 0, 0]) if abs(d[0]) < 0.9 else np.array([0, 1.0, 0])
            e1 = np.cross(d, helper)
            e1 /= np.linalg.norm(e1)
            e2 = np.cross(d, e1)
            s = (
                x[:, None, None] * d
                + np.sqrt(1 - x**2)[:, None, None]
                * (np.cos(phi)[None, :, None] * e1 + np.sin(phi)[None, :, None] * e2)
            ).reshape(-1, 3)
            for pol in (e1, e2):
                p = pol.astype(complex)
                res = problem.solve_plane_wave(d, p, cb.SolveOptions(tol=tol))
                if curved:
                    b = cb.plane_wave_trace_curved(mesh, outer, omega, d, p)
                    h_scat = np.asarray(res.h) - np.asarray(b)
                    far = np.array(
                        [cb.far_field_curved(mesh, h_scat, k, si).vector_part() for si in s]
                    ) / np.sqrt(n_host**2)
                else:
                    b = cb.plane_wave_trace(mesh, outer, omega, d, p)
                    h_scat = np.asarray(res.h) - np.asarray(b)
                    far = np.asarray(cb.far_field_E(mesh, h_scat, k, n_host**2, s))
                dsdo = np.sum(np.abs(far) ** 2, axis=1).reshape(n_mu, n_phi).mean(axis=1)
                intensity += 0.5 * wq * dsdo
                ext += 0.5 * wq * float(res.sigma_ext)
        sigma_sca = 2 * np.pi * float(wx @ intensity)  # µm²
        mu = np.linspace(-1.0, 1.0, 181)
        p_mu = np.interp(mu, x, intensity / sigma_sca)
        p_mu /= 2 * np.pi * np.trapezoid(p_mu, mu)
        sca.append(sigma_sca * 1e-6)  # mm²
        # a lossless particle absorbs nothing: σ_ext − σ_sca would only carry the mesh error, which
        # multiple scattering in a coating turns into a visible loss
        lossless = complex(particle.at(w)).imag == 0
        ab.append(0.0 if lossless else max(ext - sigma_sca, 0.0) * 1e-6)
        phases.append(p_mu)

    def attr(name: str) -> Any:
        v = getattr(mesh, name)
        return v() if callable(v) else v

    volume = float(attr("volume") if curved else cb.signed_volume(mesh)) * 1e-9  # µm³ → mm³
    return mt.ParticleScatter(
        lam,
        np.array(sca),
        np.array(ab),
        np.linspace(-1.0, 1.0, 181),
        np.array(phases),
        volume,
        np.full(lam.size, n_host),
        provenance={
            "producer": "cliffordbem",
            "rtt_fusion": __version__,
            "adapter": ADAPTER_VERSION,
            "parameters": json.dumps(
                {
                    "orientations": orientations,
                    "n_mu": n_mu,
                    "n_phi": n_phi,
                    "curved": curved,
                    "unknowns": int(attr("unknowns")) if curved else 0,
                }
            ),
            "cliffordbem": str(getattr(cb, "__version__", "")),
        },
    )
