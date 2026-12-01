"""Phases of the Fresnel coefficients in the ray image along whole paths (R).

The Michelson of `tests/test_layered_sample.py` (vacuum, ideal beam splitter, ideal reference
mirror) with a sample in the test arm whose top surface S1 sits where the test mirror was. An
unpolarised source: the image is the incoherent sum of two orthogonal input polarisations, so the
complex reflection coefficients of the sample enter the fringes – whole paths, node-wise and as
fields (H) alike.

Reference cases (independent of the code under test):

- F1 the fringe phase of a metal sample: four phase steps with the reference mirror (λ/8 each,
  the reference arm's path 2·λ/8 longer per step) give the phase ψ of the fringe term at the
  image centre; a metal (ñ = n + ik) against a dielectric (n = 1.5) at the same place shifts it
  by arg(r_metal/r_dielectric) and scales its modulation by |r_metal/r_dielectric|, with
  r = (1 − ñ)/(1 + ñ) at normal incidence from vacuum (Fresnel; time factor e^(−iωt), so an
  absorbing medium has Im ñ > 0; Byrnes Convention A: r_s = (1 − ñ)/(1 + ñ), r_p = −r_s with p
  turned with the wave, the same physical field for both polarisations).
- F2 internal against external reflection: the light reflected at the bottom S2 of a layer
  (n = 1.5) on a substrate of n = 1.0 (r = +0.2) and of n = 2.0 (r = −1/7): ψ differs by π, the
  modulation by the factor 1.4 (same path through the layer).
- F3 the layered sample of #175 L2 (a 0.1 mm layer of n = 1.5 on the metal 1.2 + 7.0i, both
  reflections): whole paths equal node-wise over the whole image (before: 0.1342 at the centre of
  the layer path against 0.1147 node-wise – the metal's reflection phase was dropped).
- F4 rule: paths whose polarisation maps agree up to a positive factor (ideal mirrors, the plain
  Michelson; to |1 − γ| ≤ 2.5e-6, γ the normalised Frobenius product of two maps) keep the scalar
  bundles – one coherence group, the image as node-wise.

Total internal reflection is not tested: it needs a retro-reflecting prism (two reflections, a
lateral offset of the returning beam) in the Michelson; its phase comes from the same complex
Fresnel coefficients of Raytatouille's polarisation ray tracing as the metal's.
"""

from __future__ import annotations

import cmath
import json
import math
import warnings
from typing import Any

import numpy as np
import pytest
from test_layered_sample import LAMBDA_MM, SYSTEM, _close, image, layered

from rtt_fusion.graph import builtin_registry, graph_from_raytatouille
from rtt_fusion.graph.backend_rtt import EVALUATORS, _jones_maps_agree
from rtt_fusion.graph.execute import Executor
from rtt_fusion.graph.imaging import Image

rt = pytest.importorskip("raytatouille")

DIELECTRIC = "CONST:1.5"
#: aluminium and gold near 633 nm (rounded), as constant complex indices n + ik
METALS = {"aluminium": complex(1.2, 7.0), "gold": complex(0.2, 3.4)}


def r_normal(n: complex) -> complex:
    """Fresnel reflection coefficient from vacuum into ñ at normal incidence (s, Convention A)."""
    return (1 - n) / (1 + n)


def _centre(im: Image) -> float:
    ny, nx = im.values.shape
    return float(im.values[ny // 2 - 1 : ny // 2 + 1, nx // 2 - 1 : nx // 2 + 1].mean())


def fringe(d: dict[str, Any], **kw: Any) -> tuple[float, float]:
    """(phase ψ, modulation B) of the fringe term I = A + B cos(ψ − j π/2) at the image centre
    from four phase steps of the reference mirror (drive j·λ/8: its arm 2·j·λ/8 longer)."""
    i0, i1, i2, i3 = (_centre(image(d, reference=j * LAMBDA_MM / 8, **kw)) for j in range(4))
    return math.atan2(i1 - i3, i0 - i2), 0.5 * math.hypot(i1 - i3, i0 - i2)


def _wrap(phase: float) -> float:
    return (phase + math.pi) % (2 * math.pi) - math.pi


# ------------------------------------------------------------------------------------ F1


@pytest.mark.parametrize("metal", sorted(METALS))
@pytest.mark.parametrize("mode", ["paths", "nodes"])
def test_f1_the_reflection_phase_of_a_metal(metal: str, mode: str) -> None:
    n = METALS[metal]
    expected = r_normal(n) / r_normal(complex(1.5))
    psi_d, b_d = fringe(layered(("top",), layer=DIELECTRIC), mode=mode)
    psi_m, b_m = fringe(layered(("top",), layer=f"CONST:{n.real},{n.imag}"), mode=mode)
    # aluminium 0.276 rad, gold 0.570 rad (0 before: √weight dropped the phase); measured
    # deviations 8.8e-12 and 3.5e-11 rad, modulation 3.1e-11 and 5.4e-11
    assert abs(_wrap(psi_m - psi_d - cmath.phase(expected))) < 1e-8
    assert b_m / b_d == pytest.approx(abs(expected), rel=1e-8)


def test_f1_the_reflection_phase_of_a_metal_in_the_field_image() -> None:
    pytest.importorskip("fieldtracing")
    n = METALS["gold"]
    expected = r_normal(n) / r_normal(complex(1.5))
    psi_d, b_d = fringe(layered(("top",), layer=DIELECTRIC), fields=True)
    psi_m, b_m = fringe(layered(("top",), layer=f"CONST:{n.real},{n.imag}"), fields=True)
    psi_rays, _ = fringe(layered(("top",), layer=f"CONST:{n.real},{n.imag}"))
    # measured 2.0e-10 rad, modulation 1.9e-10
    assert abs(_wrap(psi_m - psi_d - cmath.phase(expected))) < 1e-8
    assert b_m / b_d == pytest.approx(abs(expected), rel=1e-8)
    # the same absolute fringe phase as the ray image (both arms equally long)
    assert abs(_wrap(psi_m - psi_rays)) < 1e-8  # measured 1.0e-12 rad


# ------------------------------------------------------------------------------------ F2


def test_f2_internal_against_external_reflection() -> None:
    def lower(substrate: str) -> tuple[float, float]:
        return fringe(layered(("layer",), layer=DIELECTRIC, substrate=substrate))

    psi_internal, b_internal = lower("CONST:1.0")  # r = (1.5 − 1)/(1.5 + 1) = +0.2
    psi_external, b_external = lower("CONST:2.0")  # r = (1.5 − 2)/(1.5 + 2) = −1/7
    # measured 2.8e-14 rad, modulation 1.1e-14 (before: no phase difference)
    assert abs(_wrap(psi_internal - psi_external - math.pi)) < 1e-8
    assert b_internal / b_external == pytest.approx(1.4, rel=1e-8)


# ------------------------------------------------------------------------------------ F3


@pytest.mark.parametrize("paths", [("layer",), ("top", "layer")])
def test_f3_the_layered_sample_along_whole_paths_as_node_wise(paths: tuple[str, ...]) -> None:
    d = layered(paths)
    # measured 1.2e-10 and 1.1e-10 of the peak
    _close(image(d, mode="nodes"), image(d, mode="paths"), 1e-9)


# ------------------------------------------------------------------------------------ F4


def test_f4_agreeing_polarisation_maps_keep_the_scalar_bundles() -> None:
    d = json.loads(SYSTEM.read_text(encoding="utf-8"))

    def run(mode: str) -> Image:
        g = graph_from_raytatouille(d)
        shared = {
            "system": rt.System.from_json(json.dumps(d)),
            "rings": 8,
            "pixels": [32, 24],
            "rtt_execution": mode,
        }
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            im: Image = Executor(g, builtin_registry(), dict(EVALUATORS), shared).evaluate(
                "camera", "image"
            )
        return im

    paths = run("paths")
    assert [k.polarisation for k in paths.groups] == [0]  # one scalar group
    _close(run("nodes"), paths, 1e-12)
    # a dielectric sample at normal incidence: r = −0.2, the ideal mirror's map up to a factor
    top = image(layered(("top",), layer=DIELECTRIC))
    assert len(top.groups) == 1
    assert len(image(layered(("top",), layer="CONST:1.2,7.0")).groups) == 2


def test_f4_the_rule_on_given_maps() -> None:
    m = np.zeros((3, 3, 2), dtype=complex)
    m[:, 0, 0] = m[:, 1, 1] = 1.0
    assert _jones_maps_agree([m, 0.3 * m])
    assert not _jones_maps_agree([m, -m])  # a sign is a phase of π
    assert not _jones_maps_agree([m, 1j * m])
    turned = m.copy()
    turned[:, 0, 0] = 0.5  # s and p reflected differently
    assert not _jones_maps_agree([m, turned])
    assert _jones_maps_agree([np.zeros((0, 3, 2), dtype=complex)])
    # tolerance: |1 − γ| ≤ 2.5e-6 (a phase of 2e-6 rad passes, 5e-6 rad not)
    assert _jones_maps_agree([m, np.exp(2e-6j) * m])
    assert not _jones_maps_agree([m, np.exp(5e-6j) * m])
