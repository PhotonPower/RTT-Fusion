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
- F5 the rule per pixel: a Michelson with the same glass singlet (n 1.5168, R ±51.68 mm, 4 mm
  thick) in each arm – the maps vary over the pupil (s and p are transmitted differently at
  oblique incidence, |1 − γ| 5e-4 against the first ray) but agree where the two arms meet: one
  scalar group. Its image against the polarised one (forced) differs only by the interpolation of
  the ray image, which falls as the ray spacing squared (rings 8 → 16: by a factor ≥ 3); one lens
  moved by 5 mm along its arm gives two polarised groups.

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

from rtt_fusion.graph import backend_rtt, builtin_registry, graph_from_raytatouille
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


# ------------------------------------------------------------------------------------ F5


def test_f5_the_rule_per_pixel_on_given_maps() -> None:
    """Maps varying over the rays, the same in both paths where they land: agree per pixel."""
    n = 5
    m = np.zeros((n, 3, 2), dtype=complex)
    m[:, 0, 0] = 1.0
    m[:, 1, 1] = 1.0 + 0.05 * np.arange(n)  # s/p ratio varies over the pupil
    at = np.stack([np.arange(n, dtype=float), np.zeros(n), np.zeros(n)], axis=1)
    assert not _jones_maps_agree([m, 2.0 * m])  # without positions: against the first ray
    assert _jones_maps_agree([m, 2.0 * m], [at, at])
    assert _jones_maps_agree([m, 2.0 * m[::-1]], [at, at[::-1]])  # the order does not matter
    assert not _jones_maps_agree([m, m[::-1]], [at, at])  # other maps where they meet
    assert not _jones_maps_agree([m, -m], [at, at])
    assert _jones_maps_agree([m, m, m], [at, at + 1e-9, at])


def _lens_arms(move_mm: float = 0.0) -> dict[str, Any]:
    """The Michelson with the same glass singlet in each arm, 20 mm from the beam splitter; the
    test arm's lens moved by `move_mm` along its arm."""
    d: dict[str, Any] = json.loads(SYSTEM.read_text(encoding="utf-8"))
    ap = {"type": "circular", "radius": 12.5}

    def lens(
        name: str, position: list[float], rotation: list[float], ids: list[str]
    ) -> dict[str, Any]:
        def conic(r: float) -> dict[str, Any]:
            return {"base": {"type": "conic", "radius": r}}

        return {
            "type": "lens",
            "name": name,
            "pose": {"position": position, "rotation_deg": rotation},
            "material": "CONST:1.5168",
            "surfaces": [
                {"id": ids[0], "shape": conic(51.68), "aperture": ap},
                {
                    "id": ids[1],
                    "pose": {"position": [0.0, 0.0, 4.0]},
                    "shape": conic(-51.68),
                    "aperture": ap,
                },
            ],
        }

    d["root"]["children"][1:1] = [
        lens("reference lens", [0.0, 0.0, 70.0], [0.0, 0.0, 0.0], "RA RB".split()),
        lens("test lens", [0.0, 20.0 + move_mm, 50.0], [-90.0, 0.0, 0.0], "TA TB".split()),
    ]

    def arm(name: str, split: tuple[str, str], mirror: str, a: str, b: str) -> dict[str, Any]:
        events = [
            ("BS", split[0]),
            (a, "refract"),
            (b, "refract"),
            (mirror, "reflect"),
            (b, "refract"),
            (a, "refract"),
            ("BS", split[1]),
            ("DET", "transmit"),
        ]
        return {"name": name, "events": [{"surface": s, "kind": k} for s, k in events]}

    d["paths"] = [
        arm("reference arm", ("transmit", "reflect"), "M1", "RA", "RB"),
        arm("test arm", ("reflect", "transmit"), "M2", "TA", "TB"),
    ]
    return d


def _lens_image(d: dict[str, Any], rings: int) -> Image:
    shared = {
        "system": rt.System.from_json(json.dumps(d)),
        "rings": rings,
        "pixels": [32, 24],
        "rtt_execution": "paths",
    }
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        im: Image = Executor(
            graph_from_raytatouille(d), builtin_registry(), dict(EVALUATORS), shared
        ).evaluate("camera", "image")
    return im


def test_f5_equal_arms_with_lenses_stay_scalar(monkeypatch: pytest.MonkeyPatch) -> None:
    d = _lens_arms()
    scalar = {rings: _lens_image(d, rings) for rings in (8, 16)}
    assert [k.polarisation for k in scalar[8].groups] == [0]
    monkeypatch.setattr(backend_rtt, "_jones_maps_agree", lambda *_: False)
    polarised = {rings: _lens_image(d, rings) for rings in (8, 16)}
    assert len(polarised[8].groups) == 2
    error = {
        rings: float(np.max(np.abs(scalar[rings].values - polarised[rings].values)))
        / float(np.max(polarised[rings].values))
        for rings in (8, 16)
    }
    assert error[16] < 3e-5  # the interpolation of the ray image
    assert error[16] < error[8] / 3  # falls as the ray spacing squared


def test_f5_unequal_arms_with_lenses_go_polarised() -> None:
    assert len(_lens_image(_lens_arms(5.0), 8).groups) == 2
