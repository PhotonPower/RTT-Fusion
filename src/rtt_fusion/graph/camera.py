"""Block `analysis.camera_noise`: the signal of a camera with its noise (issue #174), so that a
workflow gives a detection limit and not only the systematic error of a noise-free image.

Input `irradiance`: an irradiance image (`imaging.Image`, W/mm²; a detector, a sweep's collected
output). The linear camera model of EMVA Standard 1288 (Release 4.0 Linear, `docs/quellen.md`
emva1288; equation numbers below from there) per pixel:

- photons μ_p = A E t_exp λ/(h c) (Eq. 3) with A the pixel area (from the image grid, or
  `pixel_mm`), E the irradiance at the pixel centre (the image samples the irradiance at the pixel
  centres, it is not integrated over the pixel), λ the parameter `wavelength_um` (an image adds
  the intensities of its coherence groups and keeps no wavelength, so there is one λ and one
  quantum efficiency η for all of them);
- electrons μ_e = η μ_p (Eq. 2) plus the dark signal μ_I t_exp (Eq. 29 with μ_d.0 = 0: an offset
  belongs to `offset_dn`);
- light and dark electrons Poisson distributed (Eq. 13, 30): one Poisson draw of mean
  η μ_p + μ_I t_exp, clipped at the full-well capacity (saturation, noted in the image's `note`);
- read noise normal with σ_r (the signal-independent part of the dark noise σ_d, Sec. 2.4), so
  σ_d² = σ_r² + μ_I t_exp;
- `unit` "electrons": the charge with read noise (continuous, no ADC); "DN": the digital value
  y = round(offset + K · electrons), clipped to 0 … 2^bits − 1, with the system gain
  K = 1/`electrons_per_dn` (Eq. 5; quantisation noise 1/12 DN², Eq. 14);
- `frames` > 1: the mean of that many independent frames (the variance falls by `frames`).

So the variance of one frame is σ_y² = K² (σ_d² + μ_e) + σ_q² (Eq. 14) below saturation.

`noise` "sample": one realisation from `seed` – deterministic: the generator is seeded with
`seed` and a hash of the input image (values and extent), so every position of a sweep (another
image) draws independently and reproducibly, while the same image and seed give the same
realisation. An image that does not change over a sweep therefore keeps its noise: for repeated
independent exposures of one image vary `seed` (e.g. `meta.replicates` over `<block>.seed`).
`noise` "expectation": no random numbers – the expected value (clipped at the full well and the
ADC range, in DN not rounded) on `image`; this is what error propagation without sampling uses
together with `sigma`.

Outputs:
- `image`: the camera signal as an `Image` in e⁻ or DN (`Image.unit`; `Image.power` has no
  meaning then),
- `sigma`: the standard deviation of `image` per pixel from the linear model (Eq. 14 divided by
  `frames`; a saturated pixel keeps only read and quantisation noise) – the same in both modes,
- `report`: mean photons and electrons, signal-to-noise ratio (Eq. 20/21 for the averaged image),
  saturated share, and the detection limit: the absolute sensitivity threshold μ_p.min (Eq. 26,
  SNR = 1), for `frames` averaged frames from η μ = sqrt((σ_d² + σ_q²/K² + η μ)/frames), with the
  irradiance it takes at this exposure.

Not modelled (EMVA Sec. 4): spatial nonuniformities (PRNU, DSNU), defect pixels, a spectral
quantum efficiency.

A block of its own between a detector and an evaluation, not a part of `analysis.camera_image`:
that type turns light into an irradiance image (it has a light input and no evaluator here); the
noise acts on any irradiance image, whichever block made it.
"""

from __future__ import annotations

import hashlib
import math
from typing import Any

import numpy as np

from rtt_fusion._types import FloatArray
from rtt_fusion.graph.execute import Context, Evaluator, ExecutionError
from rtt_fusion.graph.imaging import Image
from rtt_fusion.graph.model import Category, Node, NodeType, ParamSpec, data_in, data_out
from rtt_fusion.graph.registry import NodeTypeRegistry

#: Planck constant (J s) and speed of light (m/s), exact in the SI since 2019
PLANCK = 6.62607015e-34
LIGHT_SPEED = 299_792_458.0
UNITS = ("electrons", "DN")
UNIT_LABEL = {"electrons": "e⁻", "DN": "DN"}
MODES = ("sample", "expectation")

TYPE = NodeType(
    "analysis.camera_noise",
    Category.ANALYSIS,
    (
        data_in("irradiance", "result", "irradiance"),
        data_out("image", "result", "image"),
        data_out("sigma", "result", "sigma"),
        data_out("report", "result", "report"),
    ),
    (
        ParamSpec("exposure_s", "number", 1e-3, unit="s", minimum=0.0, label="exposure time"),
        ParamSpec(
            "wavelength_um",
            "number",
            0.55,
            unit="µm",
            minimum=1e-6,
            description="photon energy h c/λ (the image keeps no wavelength)",
        ),
        ParamSpec(
            "pixel_mm",
            "numbers",
            [],
            unit="mm",
            description="pixel size [p] or [pu, pv]; empty: the pixel of the image grid",
        ),
        ParamSpec(
            "quantum_efficiency",
            "number",
            0.6,
            minimum=0.0,
            maximum=1.0,
            group="sensor",
            description="total quantum efficiency η (fill factor included)",
        ),
        ParamSpec(
            "full_well_e",
            "number",
            10_000.0,
            unit="e⁻",
            minimum=1.0,
            group="sensor",
            description="full-well capacity: the charge is clipped there",
        ),
        ParamSpec(
            "read_noise_e",
            "number",
            5.0,
            unit="e⁻ rms",
            minimum=0.0,
            group="sensor",
            description="read noise σ_r (normal)",
        ),
        ParamSpec(
            "dark_current_e_s",
            "number",
            10.0,
            unit="e⁻/s",
            minimum=0.0,
            group="sensor",
            description="dark current μ_I (Poisson, like the light)",
        ),
        ParamSpec("unit", "choice", "electrons", options=UNITS, group="output"),
        ParamSpec("bits", "integer", 12, minimum=1, maximum=32, group="output", label="bit depth"),
        ParamSpec(
            "electrons_per_dn",
            "number",
            0.0,
            unit="e⁻/DN",
            minimum=0.0,
            group="output",
            description="1/K; 0: the full well fills the ADC range above the offset",
        ),
        ParamSpec(
            "offset_dn",
            "number",
            0.0,
            unit="DN",
            minimum=0.0,
            group="output",
            description="dark offset; a few σ_d/K keep the noise at zero light above 0 DN",
        ),
        ParamSpec(
            "frames",
            "integer",
            1,
            minimum=1,
            maximum=100_000,
            description="independent frames averaged",
        ),
        ParamSpec(
            "noise",
            "choice",
            "sample",
            options=MODES,
            description="sample: one realisation from the seed; expectation: no random numbers",
        ),
        ParamSpec("seed", "integer", 0, minimum=0, description="seed of the realisation"),
    ),
    description="Camera signal with shot, dark, read and quantisation noise and saturation "
    "(linear model of EMVA 1288) from an irradiance image; a detection limit",
)


def _first(values: Any) -> Any:
    if isinstance(values, list):
        return values[0] if values else None
    return values


def _number(node: Node, name: str) -> float:
    default = next(p.default for p in TYPE.params if p.name == name)
    raw = node.params.get(name, default)
    try:
        value = float(raw)
    except (TypeError, ValueError) as e:
        raise ExecutionError("exec.param", f"{name}: a number is required", node.id) from e
    if not math.isfinite(value) or value < 0:
        raise ExecutionError("exec.param", f"{name}: a finite number ≥ 0 is required", node.id)
    return value


def _choice(node: Node, name: str, options: tuple[str, ...]) -> str:
    default = next(p.default for p in TYPE.params if p.name == name)
    value = str(node.params.get(name, default) or default)
    if value not in options:
        raise ExecutionError("exec.param", f"{name}: one of {list(options)}", node.id)
    return value


def _pixel_area(node: Node, image: Image) -> float:
    raw = node.params.get("pixel_mm") or []
    sizes = [float(x) for x in (raw if isinstance(raw, list | tuple) else [raw])]
    if not sizes:
        return image.pixel_area
    if len(sizes) > 2 or any(not (s > 0 and math.isfinite(s)) for s in sizes):
        raise ExecutionError("exec.param", "pixel_mm: [p] or [pu, pv], > 0", node.id)
    return sizes[0] * sizes[-1]


def _seed(image: Image, seed: int) -> list[int]:
    """`seed` and a hash of the image: entropy for an independent, reproducible draw per image."""
    h = hashlib.sha256(np.ascontiguousarray(image.values, dtype=float).tobytes())
    h.update(np.asarray(image.extent, dtype=float).tobytes())
    digest = h.digest()
    return [seed] + [int.from_bytes(digest[i : i + 4], "little") for i in range(0, 32, 4)]


class _Camera:
    """The parameters of the block, checked."""

    def __init__(self, node: Node, image: Image) -> None:
        self.exposure = _number(node, "exposure_s")
        self.wavelength_um = _number(node, "wavelength_um")
        if self.wavelength_um <= 0:
            raise ExecutionError("exec.param", "wavelength_um: > 0", node.id)
        self.area = _pixel_area(node, image)
        self.eta = _number(node, "quantum_efficiency")
        if self.eta > 1:
            raise ExecutionError("exec.param", "quantum_efficiency: 0 … 1", node.id)
        self.full_well = _number(node, "full_well_e")
        if self.full_well <= 0:
            raise ExecutionError("exec.param", "full_well_e: > 0", node.id)
        self.read = _number(node, "read_noise_e")
        self.dark = _number(node, "dark_current_e_s") * self.exposure
        self.unit = _choice(node, "unit", UNITS)
        self.mode = _choice(node, "noise", MODES)
        self.frames = int(node.params.get("frames", 1) or 1)
        if self.frames < 1:
            raise ExecutionError("exec.param", "frames: ≥ 1", node.id)
        self.seed = int(node.params.get("seed", 0) or 0)
        if self.seed < 0:
            raise ExecutionError("exec.param", "seed: ≥ 0", node.id)
        bits = int(node.params.get("bits", 12) or 12)
        if not 1 <= bits <= 32:
            raise ExecutionError("exec.param", "bits: 1 … 32", node.id)
        self.max_dn = float(2**bits - 1)
        self.offset = _number(node, "offset_dn")
        if self.unit == "DN" and self.offset >= self.max_dn:
            raise ExecutionError("exec.param", "offset_dn: below 2^bits − 1", node.id)
        per_dn = _number(node, "electrons_per_dn")
        #: e⁻ per DN (1/K); in electrons 1 and no quantisation
        self.per_dn = (
            1.0
            if self.unit == "electrons"
            else (per_dn if per_dn > 0 else self.full_well / (self.max_dn - self.offset))
        )
        #: quantisation variance in e⁻² (σ_q²/K²)
        self.quantisation = self.per_dn**2 / 12 if self.unit == "DN" else 0.0

    def photons(self, irradiance: FloatArray) -> FloatArray:
        """μ_p = A E t λ/(h c) per pixel (E in W/mm², A in mm²)."""
        energy = PLANCK * LIGHT_SPEED / (self.wavelength_um * 1e-6)
        return np.asarray(irradiance * self.area * self.exposure / energy, dtype=float)

    def to_output(self, electrons: FloatArray, rounded: bool = True) -> tuple[FloatArray, Any]:
        """Electrons → the output unit (DN: offset, gain, rounding unless an expectation is
        asked for, ADC range) and the mask of the pixels outside the ADC range."""
        if self.unit == "electrons":
            return electrons, np.zeros(electrons.shape, dtype=bool)
        dn = self.offset + electrons / self.per_dn
        if rounded:
            dn = np.round(dn)
        outside = (dn < 0.0) | (dn > self.max_dn)
        return np.asarray(np.clip(dn, 0.0, self.max_dn), dtype=float), outside

    def frame(self, mean_e: FloatArray, rng: np.random.Generator) -> tuple[FloatArray, Any]:
        """One frame in the output unit and the mask of clipped pixels."""
        # beyond this mean a Poisson draw is above the full well for all practical purposes: the
        # cap keeps huge irradiances within the generator's range without changing the result
        cap = self.full_well + 40.0 * math.sqrt(self.full_well) + 40.0
        charge = rng.poisson(np.minimum(mean_e, cap)).astype(float)
        clipped = charge > self.full_well
        charge = np.minimum(charge, self.full_well)
        if self.read > 0:
            charge = charge + rng.normal(0.0, self.read, size=charge.shape)
        out, outside = self.to_output(charge)
        return out, clipped | outside

    def variance(self, mean_e: FloatArray) -> FloatArray:
        """Variance of the output (its unit²) per pixel: Eq. 14 over `frames`; a saturated pixel
        keeps read and quantisation noise only."""
        shot = np.where(mean_e < self.full_well, mean_e, 0.0)
        var_e = shot + self.read**2 + self.quantisation
        return np.asarray(var_e / self.per_dn**2 / self.frames, dtype=float)


def _signal(ctx: Context, node: Node, image: Image, socket: str) -> Any:
    cam = _Camera(node, image)
    values = np.asarray(image.values, dtype=float)
    if not np.all(np.isfinite(values)):
        raise ExecutionError("exec.data", "the image has values that are not finite", node.id)
    photons = cam.photons(np.maximum(values, 0.0))
    signal_e = cam.eta * photons
    mean_e = signal_e + cam.dark
    unit = UNIT_LABEL[cam.unit]
    if socket == "sigma":
        sigma = np.sqrt(cam.variance(mean_e))
        return Image(sigma, image.extent, image.ray_power, list(image.groups), "", unit)
    out: Any
    clipped: Any
    if cam.mode == "sample":
        rng = np.random.default_rng(_seed(image, cam.seed))
        total = np.zeros_like(values)
        clipped = np.zeros(values.shape, dtype=bool)
        for k in range(cam.frames):
            ctx.report(k / cam.frames, f"frame {k + 1}/{cam.frames}")
            frame, hit = cam.frame(mean_e, rng)
            total += frame
            clipped |= hit
        out = total / cam.frames
    else:
        out, clipped = cam.to_output(np.minimum(mean_e, cam.full_well), rounded=False)
        clipped = clipped | (mean_e >= cam.full_well)
    share = float(clipped.mean()) if clipped.size else 0.0
    if socket == "report":
        return _report(cam, photons, share)
    notes = [image.note] if image.note else []
    if share > 0:
        notes.append(
            f"{share:.3g} of the pixels clipped (full well {cam.full_well:.6g} e⁻"
            + (f" or ADC range 0 … {cam.max_dn:.0f} DN" if cam.unit == "DN" else "")
            + ")"
        )
    return Image(
        np.asarray(out, dtype=float),
        image.extent,
        image.ray_power,
        list(image.groups),
        "; ".join(notes),
        unit,
    )


def _report(cam: _Camera, photons: FloatArray, share: float) -> dict[str, Any]:
    """Mean signal, signal-to-noise ratio and the absolute sensitivity threshold (SNR = 1)."""
    dark_var = cam.read**2 + cam.dark  # σ_d² (Eq. 30 with σ_d.0 = σ_r)
    noise_floor = dark_var + cam.quantisation  # σ_d² + σ_q²/K² in e⁻²
    n = cam.frames

    def snr(s: float) -> float:
        s = min(s, cam.full_well)
        var = (s + noise_floor) / n
        return float(s / math.sqrt(var)) if var > 0 else math.inf

    # η μ_p.min from (η μ)² n = σ² + η μ (Eq. 26 for one frame)
    threshold_e = (1 + math.sqrt(1 + 4 * n * noise_floor)) / (2 * n)
    threshold_photons = threshold_e / cam.eta if cam.eta > 0 else math.inf
    per_photon = cam.photons(np.ones(1))[0]  # photons per W/mm²
    mean_photons = float(photons.mean()) if photons.size else 0.0
    mean_signal = cam.eta * mean_photons
    peak_signal = cam.eta * float(photons.max()) if photons.size else 0.0
    return {
        "unit": UNIT_LABEL[cam.unit],
        "electrons_per_dn": cam.per_dn if cam.unit == "DN" else None,
        "frames": n,
        "pixel_area_mm2": cam.area,
        "photons_mean": mean_photons,
        "signal_electrons_mean": mean_signal,
        "signal_electrons_peak": peak_signal,
        "dark_electrons": cam.dark,
        "dark_noise_electrons": math.sqrt(dark_var),
        "snr_mean": snr(mean_signal),
        "snr_peak": snr(peak_signal),
        "saturated_share": share,
        "threshold_photons": threshold_photons,
        "threshold_irradiance_w_mm2": (
            threshold_photons / per_photon if per_photon > 0 else math.inf
        ),
    }


def camera_noise(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> Any:
    image = _first(inputs.get("irradiance"))
    if image is None:
        raise ExecutionError("exec.data", "no image connected", node.id)
    if not isinstance(image, Image):
        raise ExecutionError(
            "exec.data", f"an image is expected, not a {type(image).__name__}", node.id
        )
    if image.unit:
        raise ExecutionError(
            "exec.data", f"the image holds {image.unit}, not an irradiance (W/mm²)", node.id
        )
    if socket not in ("image", "sigma", "report"):
        raise ExecutionError("exec.socket_unknown", f"no output {socket!r}", node.id)
    return _signal(ctx, node, image, socket)


camera_noise.representations = frozenset()  # type: ignore[attr-defined]  # no light

EVALUATORS: dict[str, Evaluator] = {"analysis.camera_noise": camera_noise}


def register(registry: NodeTypeRegistry) -> dict[str, Evaluator]:
    registry.add(TYPE)
    return dict(EVALUATORS)
