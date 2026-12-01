"""Block `material.curing`: a curing model from the curing light to the shrinkage of a
light-curing polymer – adhesive, lacquer, printing resin (issue #178, stage S2): dose →
conversion → shrinkage, pointwise over the sample.

Input `irradiance`: the irradiance of the curing light on the sample (`imaging.Image`, W/mm²; a
detector of the curing path). Per pixel, with E ≥ 0 (negative values are clipped to 0):

- dose D = E t (`exposure_s` t), in mJ/cm² (1 W/mm² · 1 s = 1 J/mm² = 10⁵ mJ/cm², the unit of
  photopolymer data sheets). Reciprocal by default: only the dose counts, not the irradiance
  (the final shrinkage depended on the dose in Lewoczko-Adamczyk et al. 2017, `docs/quellen.md`
  lewoczko2017, cited from #178, not read). With `intensity_exponent` a ≠ 1 the effective dose
  D = E_ref (E/E_ref)^a t, E_ref = `reference_irradiance_mw_cm2` (a phenomenological failure of
  reciprocity; a < 1: a weak light over a long time cures more than a strong one over a short time
  at the same E t);
- conversion p = 0 for D ≤ D₀ and p = p_max (1 − exp(−(D − D₀)/D_c)) above, with the threshold
  dose D₀ (`threshold_dose_mj_cm2`; e.g. inhibitor used up), the characteristic dose D_c
  (`characteristic_dose_mj_cm2`) and the final conversion p_max (`max_conversion`). This is the
  solution of first-order kinetics dp/dt = k (p_max − p) with a rate k = E/D_c proportional to the
  irradiance (k = (E_ref/D_c)(E/E_ref)^a with the exponent), started once D₀ is reached – an
  assumption, not a material law;
- linear free shrinkage s = s_max p/p_max, linear in the conversion (attributed to Bogetti and
  Gillespie, second-hand, `docs/quellen.md` bogetti-gillespie): s_max (`final_shrinkage`) is the
  shrinkage at the end of the cure (p = p_max), linear, or volumetric (`shrinkage_kind`) and then
  s_max = S_V/3 (small strains: the volume change of the eigenstrain −s I is −3 s). s > 0 shrinks,
  as in `hpfem.thermoelastic` (`docs/konventionen.md`).

Outputs:
- `conversion`: p as an `Image` on the grid of the input (`unit` "1"),
- `shrinkage`: s as an `Image` (`unit` "1") – the input `shrinkage` of `hpfem.thermoelastic` (the
  top layer's s(r), the ring mean about the model's axis),
- `report`: irradiance and dose range, conversion and shrinkage (min, mean, max), the share of
  the sample below the threshold and the exposure that brings the peak irradiance to 95 % of
  p_max.

A form model: without data of the resin (conversion curve, final shrinkage) its numbers are
placeholders. Not modelled: the attenuation of the light in depth (the whole layer sees the
surface's dose), oxygen inhibition (beyond a uniform threshold dose), dark curing after the
exposure, a dependence of p_max on irradiance or temperature, the heat of the light and of the
reaction, and the transition liquid → solid (growing modulus, stress relaxation): the shrinkage
counted from the liquid state goes into a linear-elastic solid, so displacements are usable,
stresses overestimated. A time course is a sweep over `exposure_s` (quasi-static).
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

from rtt_fusion._types import FloatArray
from rtt_fusion.graph.execute import Context, Evaluator, ExecutionError
from rtt_fusion.graph.imaging import Image
from rtt_fusion.graph.model import Category, Node, NodeType, ParamSpec, data_in, data_out
from rtt_fusion.graph.registry import NodeTypeRegistry

#: mJ/cm² per J/mm² (and mW/cm² per W/mm²): 10³ mJ/J · 10² mm²/cm²
MJ_CM2_PER_J_MM2 = 1e5
KINDS = ("linear", "volumetric")
#: the unit of a dimensionless image (`Image.unit`)
DIMENSIONLESS = "1"

TYPE = NodeType(
    "material.curing",
    Category.DATA,
    (
        data_in("irradiance", "result", "irradiance"),
        data_out("conversion", "result", "conversion"),
        data_out("shrinkage", "result", "shrinkage"),
        data_out("report", "result", "report"),
    ),
    (
        ParamSpec("exposure_s", "number", 10.0, unit="s", minimum=0.0, label="exposure time"),
        ParamSpec(
            "characteristic_dose_mj_cm2",
            "number",
            100.0,
            unit="mJ/cm²",
            minimum=0.0,
            label="characteristic dose D_c",
            description="p reaches (1 − 1/e) p_max at D₀ + D_c (placeholder: use the resin's data)",
        ),
        ParamSpec(
            "threshold_dose_mj_cm2",
            "number",
            0.0,
            unit="mJ/cm²",
            minimum=0.0,
            label="threshold dose D₀",
            description="no conversion below it (e.g. inhibitor used up first)",
        ),
        ParamSpec(
            "max_conversion",
            "number",
            1.0,
            minimum=0.0,
            maximum=1.0,
            label="final conversion p_max",
            description="conversion under an unlimited dose; 1: p counted from the end state",
        ),
        ParamSpec(
            "final_shrinkage",
            "number",
            0.01,
            label="final shrinkage s_max",
            description="free shrinkage at p = p_max (dimensionless; > 0 shrinks; placeholder)",
        ),
        ParamSpec(
            "shrinkage_kind",
            "choice",
            "linear",
            options=KINDS,
            description="final_shrinkage linear, or volumetric S_V (then s_max = S_V/3)",
        ),
        ParamSpec(
            "intensity_exponent",
            "number",
            1.0,
            minimum=0.0,
            group="reciprocity",
            label="intensity exponent a",
            description="effective dose E_ref (E/E_ref)^a t; 1: reciprocal (only E t counts)",
        ),
        ParamSpec(
            "reference_irradiance_mw_cm2",
            "number",
            100.0,
            unit="mW/cm²",
            minimum=0.0,
            group="reciprocity",
            label="reference irradiance E_ref",
            description="irradiance at which the effective dose is E t (unused for a = 1)",
        ),
    ),
    description="Curing of a light-curing polymer: dose → conversion (first order) → linear "
    "free shrinkage, pointwise from the irradiance image of the curing light (form model)",
)


def _first(values: Any) -> Any:
    if isinstance(values, list):
        return values[0] if values else None
    return values


def _number(node: Node, name: str, positive: bool = False) -> float:
    default = next(p.default for p in TYPE.params if p.name == name)
    raw = node.params.get(name, default)
    try:
        value = float(raw)
    except (TypeError, ValueError) as e:
        raise ExecutionError("exec.param", f"{name}: a number is required", node.id) from e
    if not math.isfinite(value):
        raise ExecutionError("exec.param", f"{name}: a finite number is required", node.id)
    if positive and value <= 0:
        raise ExecutionError("exec.param", f"{name}: > 0 is required", node.id)
    return value


class CuringLaw:
    """The parameters of the block, checked, and the law dose → conversion → shrinkage."""

    def __init__(self, node: Node) -> None:
        self.exposure_s = _number(node, "exposure_s")
        self.dose_c = _number(node, "characteristic_dose_mj_cm2", positive=True)
        self.dose_0 = _number(node, "threshold_dose_mj_cm2")
        self.p_max = _number(node, "max_conversion", positive=True)
        self.exponent = _number(node, "intensity_exponent", positive=True)
        self.e_ref = _number(node, "reference_irradiance_mw_cm2", positive=self.exponent != 1)
        final = _number(node, "final_shrinkage")
        default = next(p.default for p in TYPE.params if p.name == "shrinkage_kind")
        kind = str(node.params.get("shrinkage_kind", default) or default)
        if kind not in KINDS:
            raise ExecutionError("exec.param", f"shrinkage_kind: one of {list(KINDS)}", node.id)
        for name, value in (("exposure_s", self.exposure_s), ("threshold_dose", self.dose_0)):
            if value < 0:
                raise ExecutionError("exec.param", f"{name}: ≥ 0 is required", node.id)
        if self.p_max > 1:
            raise ExecutionError("exec.param", "max_conversion: 0 … 1", node.id)
        #: linear free shrinkage at p = p_max
        self.s_max = final / 3 if kind == "volumetric" else final

    def effective_irradiance(self, irradiance: FloatArray) -> FloatArray:
        """E_ref (E/E_ref)^a in mW/cm² of an irradiance in W/mm² (≥ 0): the dose rate."""
        e = np.asarray(irradiance, dtype=float) * MJ_CM2_PER_J_MM2
        if self.exponent != 1:
            e = self.e_ref * (e / self.e_ref) ** self.exponent
        return np.asarray(e, dtype=float)

    def dose(self, irradiance: FloatArray) -> FloatArray:
        """Effective dose (mJ/cm²) of an irradiance (W/mm², ≥ 0) over the exposure time."""
        return np.asarray(self.effective_irradiance(irradiance) * self.exposure_s, dtype=float)

    def conversion(self, dose: FloatArray) -> FloatArray:
        """p = p_max (1 − exp(−(D − D₀)/D_c)) above the threshold D₀, 0 below."""
        excess = np.maximum(np.asarray(dose, dtype=float) - self.dose_0, 0.0)
        return np.asarray(-self.p_max * np.expm1(-excess / self.dose_c), dtype=float)

    def shrinkage(self, conversion: FloatArray) -> FloatArray:
        """s = s_max p/p_max (linear)."""
        return np.asarray(self.s_max * np.asarray(conversion) / self.p_max, dtype=float)

    def exposure_for(self, irradiance: float, share: float) -> float:
        """Exposure (s) that brings `irradiance` (W/mm²) to `share` of p_max."""
        rate = float(self.effective_irradiance(np.array([irradiance]))[0])
        need = self.dose_0 - self.dose_c * math.log1p(-share)
        return need / rate if rate > 0 else math.inf


def _stats(a: FloatArray) -> dict[str, float]:
    return {"min": float(a.min()), "mean": float(a.mean()), "max": float(a.max())}


def _report(
    law: CuringLaw, irradiance: FloatArray, dose: FloatArray, p: FloatArray, s: FloatArray
) -> dict[str, Any]:
    peak = float(irradiance.max())
    return {
        "model": "first order in the dose, shrinkage linear in the conversion (form model)",
        "exposure_s": law.exposure_s,
        "reciprocal": law.exponent == 1,
        "irradiance_mw_cm2": _stats(irradiance * MJ_CM2_PER_J_MM2),
        "dose_mj_cm2": _stats(dose),
        "conversion": _stats(p),
        "shrinkage": _stats(s),
        "final_shrinkage": law.s_max,
        "below_threshold_share": float(np.mean(dose <= law.dose_0)),
        "exposure_95_s": law.exposure_for(peak, 0.95),
    }


def curing(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> Any:
    image = _first(inputs.get("irradiance"))
    if image is None:
        raise ExecutionError("exec.data", "no irradiance image connected", node.id)
    if not isinstance(image, Image):
        raise ExecutionError(
            "exec.data", f"an image is expected, not a {type(image).__name__}", node.id
        )
    if image.unit:
        raise ExecutionError(
            "exec.data", f"the image holds {image.unit}, not an irradiance (W/mm²)", node.id
        )
    if socket not in ("conversion", "shrinkage", "report"):
        raise ExecutionError("exec.socket_unknown", f"no output {socket!r}", node.id)
    values = np.asarray(image.values, dtype=float)
    if values.size == 0 or not np.all(np.isfinite(values)):
        raise ExecutionError("exec.data", "the image is empty or not finite", node.id)
    law = CuringLaw(node)
    irradiance = np.maximum(values, 0.0)
    dose = law.dose(irradiance)
    p = law.conversion(dose)
    if socket == "conversion":
        return Image(p, image.extent, note=image.note, unit=DIMENSIONLESS)
    s = law.shrinkage(p)
    if socket == "shrinkage":
        return Image(s, image.extent, note=image.note, unit=DIMENSIONLESS)
    return _report(law, irradiance, dose, p, s)


curing.representations = frozenset()  # type: ignore[attr-defined]  # no light

EVALUATORS: dict[str, Evaluator] = {"material.curing": curing}


def register(registry: NodeTypeRegistry) -> dict[str, Evaluator]:
    registry.add(TYPE)
    return dict(EVALUATORS)
