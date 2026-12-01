"""Camera noise block `analysis.camera_noise` (issue #174).

References, independent of the block: the linear camera model of EMVA Standard 1288 (Release 4.0
Linear) –
- CN1 a uniform image: mean η μ_p + μ_I t and variance mean + σ_r² in electrons (Eq. 13, 14);
  in DN offset + mean K and K² (mean + σ_r²) + 1/12 (Eq. 5, 14), μ_p = A E t λ/(h c) (Eq. 3)
  computed here with the SI constants;
- CN2 photon transfer: the variance over the mean is a line of slope 1 in electrons (Eq. 15
  with K = 1) and intercept σ_r²;
- CN3 the mean of n independent frames: the variance falls by n;
- CN4 saturation: the charge is cut at the full well (mean = full well, only read noise left), the
  DN at 2^bits − 1; both noted;
- CN5 no light: dark signal μ_I t and variance μ_I t + σ_r² (Eq. 29, 30);
- CN6 determinism: the same seed and image give the same realisation, another seed or another
  image (a sweep position) an independent one;
- CN7 expectation mode: the model mean and standard deviation, no random numbers;
- CN8 detection limit: the threshold of the report is Eq. 26; the expected image at that
  irradiance has SNR 1 (Eq. 20);
- CN9 in the graph: source → detector → camera noise → display.

Statistical tolerances: 5 standard errors of the estimate, the mean's sqrt(σ²/M) and the
variance's sqrt(2/M) σ² (EMVA Eq. 19), M the number of pixels (fixed seeds, so the tests are
deterministic; the margin covers other seeds as well).
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

from rtt_fusion.graph import Graph, Node, builtin_registry, camera, display, optics
from rtt_fusion.graph.execute import Context, ExecutionError, Executor
from rtt_fusion.graph.imaging import Image

H = 6.62607015e-34  # J s
C = 299_792_458.0  # m/s
WAVELENGTH_UM = 0.5
PIXEL_MM = 0.01  # image grid pixel: 200 pixels over 2 mm
EXPOSURE_S = 1e-3
ETA = 0.5
READ_E = 5.0
DARK_E_S = 2000.0  # 2 e⁻ in 1 ms
N = 200


def irradiance_for(photons: float) -> float:
    """E (W/mm²) that brings `photons` onto one pixel in the exposure."""
    area = PIXEL_MM**2
    return photons * H * C / (WAVELENGTH_UM * 1e-6) / (area * EXPOSURE_S)


def uniform(photons: float, ny: int = N, nx: int = N) -> Image:
    half_u, half_v = nx * PIXEL_MM / 2, ny * PIXEL_MM / 2
    return Image(np.full((ny, nx), irradiance_for(photons)), (-half_u, half_u, -half_v, half_v))


def params(**kw: Any) -> dict[str, Any]:
    p: dict[str, Any] = {
        "exposure_s": EXPOSURE_S,
        "wavelength_um": WAVELENGTH_UM,
        "quantum_efficiency": ETA,
        "full_well_e": 100_000.0,
        "read_noise_e": READ_E,
        "dark_current_e_s": DARK_E_S,
        "seed": 7,
    }
    p.update(kw)
    return p


def run(image: Image, socket: str = "image", **kw: Any) -> Any:
    node = Node("cam", "analysis.camera_noise", params=params(**kw))
    g = Graph()
    g.add(node)
    return camera.camera_noise(Context(g), node, socket, {"irradiance": [image]})


def assert_mean_var(values: np.ndarray[Any, Any], mean: float, var: float) -> None:
    m = values.size
    assert values.mean() == pytest.approx(mean, abs=5 * math.sqrt(var / m))
    assert values.var() == pytest.approx(var, rel=5 * math.sqrt(2 / m))


def test_cn1_uniform_image_in_electrons_and_dn() -> None:
    mean = ETA * 2000 + DARK_E_S * EXPOSURE_S  # 1002 e⁻
    out = run(uniform(2000))
    assert out.unit == "e⁻" and out.note == "" and out.values.shape == (N, N)
    assert_mean_var(out.values, mean, mean + READ_E**2)
    # DN: 2 e⁻ per DN (K = 0.5), offset 100
    dn = run(uniform(2000), unit="DN", electrons_per_dn=2.0, offset_dn=100.0, bits=12)
    assert dn.unit == "DN" and np.all(dn.values == np.round(dn.values))
    assert_mean_var(dn.values, 100 + mean / 2, (mean + READ_E**2) / 4 + 1 / 12)


def test_cn2_photon_transfer_has_slope_one_in_electrons() -> None:
    bands = [1000.0, 2000.0, 4000.0, 8000.0]  # photons; η μ_p = 500 … 4000 e⁻
    values = np.concatenate([uniform(p, N, 100).values for p in bands], axis=1)
    image = Image(values, (-2.0, 2.0, -1.0, 1.0))  # 400 × 200 pixels of 0.01 mm
    out = run(image).values
    means = [out[:, 100 * k : 100 * (k + 1)].mean() for k in range(4)]
    variances = [out[:, 100 * k : 100 * (k + 1)].var() for k in range(4)]
    slope, intercept = np.polyfit(means, variances, 1)
    assert slope == pytest.approx(1.0, abs=0.05)
    # intercept σ_r² (the dark electrons are in the mean); its uncertainty is that of the
    # slope times the mean signal
    assert intercept == pytest.approx(READ_E**2, abs=0.05 * 2000)


def test_cn3_averaging_frames_divides_the_variance() -> None:
    mean = ETA * 2000 + DARK_E_S * EXPOSURE_S
    out = run(uniform(2000), frames=4)
    assert_mean_var(out.values, mean, (mean + READ_E**2) / 4)
    sigma = run(uniform(2000), "sigma", frames=4)
    assert sigma.values[0, 0] == pytest.approx(math.sqrt((mean + READ_E**2) / 4), rel=1e-12)


def test_cn4_saturation_clips_at_the_full_well() -> None:
    out = run(uniform(10_000), full_well_e=1000.0)  # 5002 e⁻ expected
    assert_mean_var(out.values, 1000.0, READ_E**2)
    assert "clipped" in out.note and "1000" in out.note
    assert run(uniform(10_000), "report", full_well_e=1000.0)["saturated_share"] == 1.0
    # DN: the full well (auto gain) or the ADC range cuts the signal at 2^bits − 1
    dn = run(uniform(10_000), unit="DN", bits=8, electrons_per_dn=1.0)
    assert dn.values.max() == 255.0 and np.all(dn.values == 255.0)
    assert "ADC range 0 … 255 DN" in dn.note
    # far beyond the generator's range of Poisson means: still the full well
    huge = Image(np.full((4, 4), 1e6), (-0.02, 0.02, -0.02, 0.02))
    assert np.allclose(run(huge, read_noise_e=0.0).values, 100_000.0)
    # below saturation nothing is noted
    assert run(uniform(2000), "report")["saturated_share"] == 0.0


def test_cn5_no_light_gives_dark_and_read_noise_only() -> None:
    dark = DARK_E_S * EXPOSURE_S
    out = run(uniform(0.0))
    assert_mean_var(out.values, dark, dark + READ_E**2)
    without_dark = run(uniform(0.0), dark_current_e_s=0.0)
    assert_mean_var(without_dark.values, 0.0, READ_E**2)


def test_cn6_seed_and_image_decide_the_realisation() -> None:
    a = run(uniform(2000)).values
    assert np.array_equal(a, run(uniform(2000)).values)
    b = run(uniform(2000), seed=8).values
    assert not np.array_equal(a, b)
    # another image (another position of a sweep): an independent draw, uncorrelated residuals
    c = run(uniform(2000 * (1 + 1e-9))).values
    r = np.corrcoef((a - a.mean()).ravel(), (c - c.mean()).ravel())[0, 1]
    assert abs(r) < 5 / N  # standard error of r: 1/sqrt(M)
    rb = np.corrcoef((a - a.mean()).ravel(), (b - b.mean()).ravel())[0, 1]
    assert abs(rb) < 5 / N


def test_cn7_expectation_mode_draws_nothing() -> None:
    image = uniform(2000, 8, 8)
    mean = ETA * 2000 + DARK_E_S * EXPOSURE_S
    exp1 = run(image, noise="expectation", seed=1)
    exp2 = run(image, noise="expectation", seed=2)
    assert np.array_equal(exp1.values, exp2.values)
    assert np.allclose(exp1.values, mean, rtol=1e-12)
    sigma = run(image, "sigma", noise="expectation", frames=9)
    assert np.allclose(sigma.values, math.sqrt(mean + READ_E**2) / 3, rtol=1e-12)
    dn = run(image, noise="expectation", unit="DN", electrons_per_dn=2.0, offset_dn=100.0)
    assert np.allclose(dn.values, 100 + mean / 2, rtol=1e-12)  # not rounded: a mean
    dn_sigma = run(image, "sigma", unit="DN", electrons_per_dn=2.0, offset_dn=100.0)
    assert np.allclose(dn_sigma.values, math.sqrt((mean + READ_E**2) / 4 + 1 / 12), rtol=1e-12)


def test_cn8_detection_limit() -> None:
    report = run(uniform(2000, 8, 8), "report", unit="DN", electrons_per_dn=2.0, offset_dn=100.0)
    dark = DARK_E_S * EXPOSURE_S
    floor = READ_E**2 + dark + 2.0**2 / 12  # σ_d² + σ_q²/K² (e⁻²)
    assert report["threshold_photons"] == pytest.approx(
        (math.sqrt(floor + 0.25) + 0.5) / ETA, rel=1e-12
    )  # Eq. 26
    signal = ETA * 2000
    assert report["snr_mean"] == pytest.approx(signal / math.sqrt(floor + signal), rel=1e-12)
    assert report["photons_mean"] == pytest.approx(2000, rel=1e-12)
    assert report["dark_noise_electrons"] == pytest.approx(math.sqrt(READ_E**2 + dark))
    # an image at the threshold irradiance has SNR 1 (expected signal over its σ), averaged too
    for frames in (1, 16):
        r = run(uniform(2000, 8, 8), "report", frames=frames)
        at = Image(np.full((8, 8), r["threshold_irradiance_w_mm2"]), (-0.04, 0.04, -0.04, 0.04))
        mean = run(at, noise="expectation", frames=frames).values[0, 0]
        sigma = run(at, "sigma", frames=frames).values[0, 0]
        assert (mean - dark) / sigma == pytest.approx(1.0, rel=1e-12)


def test_cn9_in_the_graph() -> None:
    reg = builtin_registry()
    ev = optics.register(reg)
    ev.update(camera.register(reg))
    ev.update(display.register(reg))
    g = Graph()
    e = irradiance_for(2000)
    g.add(
        Node(
            "src",
            "optics.collimated_source",
            params={"radius": 1.0, "rings": 10, "irradiance": e, "wavelengths_um": [0.5]},
        )
    )
    g.add(
        Node(
            "det",
            "optics.detector",
            params={
                "point": [0, 0, 5],
                "normal": [0, 0, -1],
                "half_size": [0.32, 0.32],
                "pixels": [64, 64],
            },
        )
    )
    g.add(Node("cam", "analysis.camera_noise", params=params(noise="expectation")))
    g.add(Node("show", "display.image"))
    g.connect(("src", "out"), ("det", "in"))
    g.connect(("det", "image"), ("cam", "irradiance"))
    g.connect(("cam", "image"), ("show", "in"))
    ex = Executor(g, reg, ev)
    irradiance = ex.evaluate("det", "image")
    assert np.allclose(irradiance.values, e, rtol=1e-6)  # the beam covers the window
    view = ex.evaluate("show", "view")
    assert view.unit == "e⁻"
    assert view.image is not None
    assert np.allclose(view.image.values, ETA * 2000 + DARK_E_S * EXPOSURE_S, rtol=1e-6)


def test_errors() -> None:
    node = Node("cam", "analysis.camera_noise", params=params())
    g = Graph()
    g.add(node)
    ctx = Context(g)
    with pytest.raises(ExecutionError, match="no image"):
        camera.camera_noise(ctx, node, "image", {})
    signal = run(uniform(2000, 4, 4))
    with pytest.raises(ExecutionError, match="not an irradiance"):
        camera.camera_noise(ctx, node, "image", {"irradiance": [signal]})
    bad = uniform(10, 4, 4)
    bad.values[0, 0] = np.nan
    with pytest.raises(ExecutionError, match="not finite"):
        camera.camera_noise(ctx, node, "image", {"irradiance": [bad]})
    with pytest.raises(ExecutionError, match="quantum_efficiency"):
        run(uniform(10, 4, 4), quantum_efficiency=1.5)
    with pytest.raises(ExecutionError, match="unit"):
        run(uniform(10, 4, 4), unit="volts")
