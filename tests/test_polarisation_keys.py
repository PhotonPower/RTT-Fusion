"""The polarisation groups of an interferometer with a replaced sample (#170).

A path through a block of another kind (a grating as the sample) carries the light of an
unpolarised source as two input polarisations (keys 0 and 1); a pure Raytatouille path did so
only for fields and carried rays as one scalar group – and the frame of the two polarisations
came from the axis least parallel to the beam, which switches between field points. The arms then
did not interfere (EHT with fg.grating: no fringes). Now both use one frame and the pure paths
go polarised as soon as a path holds a replaced block.

Reference cases (Michelson of tests/data, the test mirror replaced by an fg.grating table):

- a table J = −I (the ideal mirror) gives the image of the mirror – both arms interfering – for
  a field point on the axis, along x, along y and diagonal;
- a table J = −diag(a, b) (different reflection for the two polarisations): every polarisation
  interferes with its own partner of the reference arm, I = I_R + (a² + b²)/2 · I_T +
  (a + b)/2 · X, with I_R, I_T and X from the scalar tables J = −c I (c = 0, ½, 1).
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from rtt_fusion.graph import (
    Node,
    builtin_registry,
    graph_from_raytatouille,
    grating,
    replace_block,
)
from rtt_fusion.graph.backend_rtt import EVALUATORS, _input_polarisations
from rtt_fusion.graph.execute import Executor
from rtt_fusion.results import FIELD_REFERENCE, to_json

rt = pytest.importorskip("raytatouille")

SYSTEM = Path(__file__).parent / "data" / "michelson.rtt.json"
FIELDS: tuple[dict[str, Any], ...] = (
    {"points": [{}]},
    {"type": "angle_deg", "points": [{"x": 2.0}]},
    {"type": "angle_deg", "points": [{"y": 0.3}]},
    {"type": "angle_deg", "points": [{"x": 1.0, "y": 0.2}]},
)


def write_table(path: Path, jones: Any) -> str:
    lam = np.linspace(0.62, 0.645, 4)
    s = np.linspace(-0.12, 0.12, 9)
    j = np.zeros((1, 4, 9, 9, 2, 2), dtype=complex)
    j[...] = np.asarray(jones, dtype=complex)
    data = {
        "parameters": {
            "orders": [0],
            "side": "reflected",
            "period_um": 10.0,
            "n_in": 1.0,
            "n_out": 1.0,
        },
        "inputs": {"wavelengths_um": lam, "sigma_x": s, "sigma_y": s, "jones": j},
    }
    path.write_text(to_json(FIELD_REFERENCE, data), encoding="utf-8")
    return str(path)


def image(system: dict[str, Any], table: str | None) -> Any:
    g = graph_from_raytatouille(system)
    reg = builtin_registry()
    ev = dict(EVALUATORS)
    ev.update(grating.register(reg))
    if table is not None:
        replace_block(
            g, reg, "test_mirror", Node("test_mirror", "fg.grating", params={"table": table})
        )
    shared = {"system": rt.System.from_json(json.dumps(system)), "rings": 10, "pixels": [32, 32]}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return Executor(g, reg, ev, shared).evaluate("camera", "image")


def with_fields(fields: dict[str, Any]) -> dict[str, Any]:
    d: dict[str, Any] = json.loads(SYSTEM.read_text(encoding="utf-8"))
    d["fields"] = fields
    return d


def test_one_frame_for_every_field_point() -> None:
    """x̂ made transverse to the beam (ŷ only for a beam nearly along x), and k × that."""
    for k in ([0.0, 0.0, 1.0], [0.05, 0.0, 1.0], [0.0, 0.05, 1.0], [0.0, 1.0, 0.0]):
        x, y = _input_polarisations(k)
        assert x[0] > 0.99 and abs(float(np.dot(x, k))) < 1e-12
        assert np.allclose(y, np.cross(np.asarray(k) / np.linalg.norm(k), x))
    x, _ = _input_polarisations([1.0, 0.0, 0.1])
    assert abs(x[1]) > 0.99


@pytest.mark.parametrize("fields", FIELDS)
def test_a_mirror_table_in_one_arm_is_the_mirror(tmp_path: Path, fields: dict[str, Any]) -> None:
    d = with_fields(fields)
    mirror = image(d, None)
    table = image(d, write_table(tmp_path / "mirror.json", -np.eye(2)))
    assert mirror.values.sum() > 0
    assert np.abs(table.values - mirror.values).max() < 1e-9 * mirror.values.max()


def test_each_polarisation_interferes_with_its_partner(tmp_path: Path) -> None:
    d = with_fields(FIELDS[1])  # along x: the frame of the old rule began with y here
    i0, i_half, i1 = (
        image(d, write_table(tmp_path / f"c{c}.json", -c * np.eye(2))).values
        for c in (0.0, 0.5, 1.0)
    )
    # I(c) = I_R + c² I_T + c X
    i_t = 2 * i1 - 4 * i_half + 2 * i0
    x = i1 - i0 - i_t
    a, b = 1.0, 0.5
    expected = i0 + (a * a + b * b) / 2 * i_t + (a + b) / 2 * x
    got = image(d, write_table(tmp_path / "ab.json", -np.diag([a, b]))).values
    assert np.abs(x).max() > 0.1 * i1.max()  # the arms interfere
    assert np.abs(got - expected).max() < 1e-9 * i1.max()
