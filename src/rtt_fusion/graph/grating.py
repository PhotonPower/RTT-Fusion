"""Rigorous grating block in the working graph (stage R19, concept 4: sample -> FourierGrating).

`fg.grating` (formerly `fusion.grating`, loaded through `io.TYPE_ALIASES`; provided by the
FourierGrating plugin in Raytatouille Fusion, CAD ADR 0010 W4) takes the place of a mirror or a
plate (same sockets "in" and "out", so that `Graph.replace_node` keeps the links) and sends every
requested diffraction order on: a splitter whose channels are the orders (concept 3.1, fusion plan
7.1). The interaction is the tabulated one of stage R6 (`couplings.jones_table`): power-normalised
Jones matrices J_m over (λ, σ) from FourierGrating – either read from a stored table
(`raytatouille-result` file, runs without the solver) or, with `fouriergrating` (a FourierGrating
configuration file, as in `docs/konventionen.md`), built by the block itself around the incident
rays: λ ± 1.5 nm and the σ range of the rays plus a margin (`sigma_margin`), nodes every
`sigma_step` in σ, 4 per axis at least (cubic interpolation), cached per configuration and grid.
Building needs the solver in the environment.

Per ray and order m (local frame: x = grating vector, y = grooves, z = surface normal towards the
light's side of exit for "transmitted", towards the incident side for "reflected"):

- direction from the grating equation σ_m = σ + m·λ/Λ·x̂ (σ = n·k̂⊥, direction cosines),
- field E_m = P_m·E with the order's PRT matrix (`jones_table.prt_matrix`, P_m k_in = k_m),
- phase: the table refers to x = 0 (ADR 0025 point 1); a hit at x adds the phase layer's
  m·2π·x/Λ, i.e. OPL + m·λ·x/Λ,
- all orders keep the coherence key of the incident bundle (they interfere where they overlap).

Moving the sample (a z-scan, a tolerance): the input `drive` (along the normal, set by a meta
block) and the pose input (R26) move the Raytatouille surface the block replaced
(`backend_rtt._offsets`, `_rigid`); the table does not depend on where the periodic sample
stands – the light's path to the moved plane brings each order's phase k·dz·(cos θ_m + cos θ_in).

Rays whose order is evaporating or whose (λ, σ) lies outside the table or near a Rayleigh anomaly
(`jones_table.near_rayleigh_anomaly`) are dropped with a log line.

Fields (H, stage F2) go through the field operator (`grating_fields`). Plane-wave spectra (S,
stage R30c, `grating_spectra`): every wave through FourierGrating on its own – the operator per
spectral point of the field path, without the grid – and every order a spectrum of its own, the
incident one shifted by n·K with unchanged Δ²k (continuous spectra stay continuous, decision 1 of
docs/plan-s-spektren.md; discrete waves stay discrete), with the sampling carried along so that
S -> H works behind the block. With only a table a spectrum becomes rays at the port.
"""

from __future__ import annotations

import json
from collections.abc import Callable
from dataclasses import replace
from typing import Any

import numpy as np

from rtt_fusion._types import FloatArray
from rtt_fusion.couplings import jones_table as jt
from rtt_fusion.graph import embedded
from rtt_fusion.graph.execute import Context, Evaluator, ExecutionError
from rtt_fusion.graph.field import FieldBundle, FieldError, field_to_rays, field_tolerance
from rtt_fusion.graph.light import Plane, RayBundle, rotation_between, split_field
from rtt_fusion.graph.model import (
    Category,
    Node,
    NodeType,
    ParamSpec,
    PortFrame,
    PortSpec,
    data_in,
    light_in,
    light_out,
)
from rtt_fusion.graph.registry import NodeTypeRegistry
from rtt_fusion.graph.spectrum import (
    SpectrumBundle,
    field_to_spectrum,
    propagate,
    spectrum_to_field,
    spectrum_to_rays,
)
from rtt_fusion.results import load_json

#: the files the block may name and the parameters that hold their content (`graph.embedded`)
CONFIG, TABLE = embedded.FILE_PARAMS["fg.grating"]


def load_table(path: str) -> jt.JonesTable:
    """A Jones table from a `raytatouille-result` file (parameters: orders, side, period_um,
    n_in, n_out; inputs: wavelengths_um, sigma_x, sigma_y, jones), as written in stage R7."""
    with open(path, encoding="utf-8") as f:
        return table_from_document(json.load(f))


def table_from_document(doc: dict[str, Any]) -> jt.JonesTable:
    """A Jones table from the JSON document of a `raytatouille-result` file (`load_table`)."""
    _, d = load_json(json.dumps(doc))
    p, i = d["parameters"], d["inputs"]
    return jt.JonesTable(
        tuple(int(m) for m in p["orders"]),
        str(p["side"]),
        np.asarray(i["wavelengths_um"], dtype=float),
        np.asarray(i["sigma_x"], dtype=float),
        np.asarray(i["sigma_y"], dtype=float),
        float(p["period_um"]),
        float(p["n_in"]),
        float(p["n_out"]),
        np.asarray(i["jones"], dtype=complex),
    )


#: rays whose directions differ by at most this in σ are one plane wave (no table)
PLANE_WAVE = 1e-9


def _grid(values: FloatArray, margin: float, step: float) -> FloatArray:
    """At least 4 equidistant nodes around the values (cubic stencils inside)."""
    lo, hi = float(np.min(values)) - margin, float(np.max(values)) + margin
    n = max(4, int(np.ceil((hi - lo) / step)) + 1)
    return np.asarray(np.linspace(lo, hi, n), dtype=np.float64)


def _built_table(
    ctx: Context, node: Node, wavelength_um: float, sigma: FloatArray
) -> jt.JonesTable:
    """A Jones table from FourierGrating around the incident directions (cached)."""
    try:
        from rtt_fusion.adapters import fouriergrating as fga
    except ImportError as e:  # pragma: no cover - the adapter itself imports lazily
        raise ExecutionError("exec.solver", f"FourierGrating adapter: {e}", node.id) from e
    config = embedded.content(node, *CONFIG)
    if config is None:
        raise ExecutionError(
            "exec.param", "the grating needs a table or a FourierGrating configuration", node.id
        )
    for key in ("incidence", "wavelength_um", "output"):
        config.pop(key, None)  # the block sets the incidence itself
    side = str(node.params.get("side", "reflected"))
    orders = tuple(int(m) for m in node.params.get("orders", []) or (-1, 0, 1))
    margin = float(node.params.get("sigma_margin", 0.01))
    step = float(node.params.get("sigma_step", 0.01))
    if not step > 0.0 or margin < 0.0:
        raise ExecutionError(
            "exec.param", "the table's σ step must be > 0 and its margin ≥ 0", node.id
        )
    # one incidence direction (a plane wave, e.g. a field point of a Köhler illumination): the
    # Jones matrices exactly there, no table to interpolate
    plane = bool(np.ptp(sigma[:, 0]) <= PLANE_WAVE and np.ptp(sigma[:, 1]) <= PLANE_WAVE)
    if plane:
        s0 = (float(np.mean(sigma[:, 0])), float(np.mean(sigma[:, 1])))
        lam = np.array([wavelength_um])
        grid: list[Any] = ["plane", round(s0[0], 12), round(s0[1], 12)]
    else:
        sx = _grid(sigma[:, 0], margin, step)
        sy = _grid(sigma[:, 1], margin, step)
        lam = np.linspace(wavelength_um - 1.5e-3, wavelength_um + 1.5e-3, 4)
        grid = [sx.tolist(), sy.tolist()]
    key = "jones|" + json.dumps([config, side, orders, lam.tolist(), grid], sort_keys=True)
    # the operator store outlives the request (a provider's run, the engine's runs): the bild and
    # the pupil branch, a second run, use the same table
    cache = ctx.operators if ctx.operators is not None else ctx.shared.setdefault("operators", {})
    if key not in cache:
        try:
            handle = fga.prepare(fga.Structure(config), tuple(float(v) for v in lam))
            if plane:
                cache[key] = jt.point_table(handle, wavelength_um, *s0, orders, side)
            else:
                cache[key] = jt.build_table(handle, lam, sx, sy, orders, side)
        except ImportError as e:
            raise ExecutionError(
                "exec.solver", f"FourierGrating is not installed: {e}", node.id
            ) from e
        except (ValueError, RuntimeError, KeyError) as e:
            raise ExecutionError("exec.solver", f"FourierGrating: {e}", node.id) from e
        if plane:
            ctx.log.append(
                f"{node.id}: Jones matrices from FourierGrating at one incidence "
                f"(σ = {s0[0]:.6g}, {s0[1]:.6g}), orders {list(orders)}, {side}"
            )
        else:
            ctx.log.append(
                f"{node.id}: Jones table from FourierGrating, {len(lam)}×{len(sx)}×{len(sy)} "
                f"nodes, orders {list(orders)}, {side}"
            )
    table: jt.JonesTable = cache[key]
    return table


def _table(ctx: Context, node: Node) -> jt.JonesTable:
    """The block's Jones table: held (`table_data`) or read from its file (`table`)."""
    held = node.params.get("table_data")
    path = str(node.params.get("table", "") or "")
    if not held and not path:
        raise ExecutionError(
            "exec.param", "the grating needs a table or a FourierGrating configuration", node.id
        )
    key = "data:" + json.dumps(held, sort_keys=True) if held else path
    cache = ctx.shared.setdefault("jones_tables", {})
    if key not in cache:
        doc = embedded.content(node, *TABLE)
        assert doc is not None
        try:
            cache[key] = table_from_document(doc)
        except (KeyError, ValueError) as e:
            where = "held by the block" if held else path
            message = f"cannot read the table {where}: {e}"
            raise ExecutionError("exec.param", message, node.id) from e
    table: jt.JonesTable = cache[key]
    return table


def _inside(axis: Any, x: float) -> bool:
    a = np.asarray(axis)
    return bool(a.min() - 1e-12 <= x <= a.max() + 1e-12)


def _field_handle(ctx: Context, node: Node, wavelength_um: float) -> Any:
    """FourierGrating prepared for the block's configuration at one wavelength (cached)."""
    config = embedded.content(node, *CONFIG)
    if config is None:
        raise ExecutionError(
            "exec.param",
            "a field (H) needs the grating's FourierGrating configuration (a table is for rays)",
            node.id,
        )
    for k in ("incidence", "output", "sweep", "nearfield"):
        config.pop(k, None)
    cache = ctx.shared.setdefault("fg_grating_handles", {})
    key = (json.dumps(config, sort_keys=True), round(wavelength_um, 12))
    if key not in cache:
        try:
            from rtt_fusion.adapters import fouriergrating as fga

            cache[key] = fga.prepare(fga.Structure(config), (wavelength_um,))
        except (ValueError, KeyError) as e:
            raise ExecutionError("exec.param", f"grating configuration: {e}", node.id) from e
        except ImportError as e:
            raise ExecutionError(
                "exec.solver", f"FourierGrating is not installed: {e}", node.id
            ) from e
    return cache[key]


def grating_fields(ctx: Context, node: Node, fb: FieldBundle) -> list[FieldBundle]:
    """A field through the grating (stage F2): every order of the chosen side a field of its own
    (`couplings.grating_field`), in the plane `point`/`normal` with x = `grating_vector`; the
    light enters from the side it arrives on (as for rays)."""
    from rtt_fusion.couplings import grating_field as gf
    from rtt_fusion.graph.spectral import SpectralError

    point = np.asarray(node.params.get("point", [0.0, 0.0, 0.0]), dtype=float)
    normal = np.asarray(node.params.get("normal", [0.0, 0.0, 1.0]), dtype=float)
    normal = normal / np.linalg.norm(normal)
    toward_light = normal if float(np.asarray(fb.plane.normal) @ normal) < 0 else -normal
    plane = Plane.make(point, toward_light)
    log: list[str] = []
    try:
        target = gf.onto_plane(fb, plane, False, log)
        fr = gf.frame(target, node.params.get("grating_vector", [1.0, 0.0, 0.0]))
        field = gf.in_frame(target.field, fr.q)
    except FieldError as e:
        raise ExecutionError("exec.field", str(e), node.id) from e
    finally:
        ctx.log.extend(f"{node.id}: {line}" for line in log)
    handle = _field_handle(ctx, node, float(field.wavelength_um))
    side = "front" if str(node.params.get("side", "reflected")) == "reflected" else "back"
    wanted = {int(m) for m in node.params.get("orders", []) or []}
    # the transfer per direction for this configuration and order choice, kept for the run (the
    # other polarisation group, other fields of the same geometry)
    transfers = ctx.shared.setdefault("fg_grating_transfers", {}).setdefault(
        (handle.content_hash, tuple(sorted(wanted))), {}
    )
    log = []
    try:
        applied = gf.apply(
            handle,
            field,
            orders=(lambda n, m: n in wanted) if wanted else None,
            threshold=float(node.params.get("field_threshold", 1e-10)),
            grid_max=int(node.params.get("field_grid_max", 1024)),
            transfer=str(node.params.get("field_transfer", "exact")),
            log=log,
            cache=transfers,
        )
    except SpectralError as e:
        raise ExecutionError("exec.field", str(e), node.id) from e
    except (ValueError, RuntimeError) as e:
        raise ExecutionError("exec.solver", f"FourierGrating: {e}", node.id) from e
    ctx.log.extend(f"{node.id}: {line}" for line in log)
    if applied.dropped > 1e-12:
        ctx.log.append(
            f"{node.id}: {applied.dropped:.2e} of the field's spectrum left out (evanescent or "
            "below the threshold)"
        )
    origin = np.asarray(target.plane.origin)
    out_plane = (
        Plane(origin, -fr.z, fr.x, -fr.y) if side == "front" else Plane(origin, fr.z, fr.x, fr.y)
    )
    out: list[FieldBundle] = []
    for (s, (n, m)), f in sorted(applied.fields.items()):
        if s != side:
            continue
        label = f"{n}" if m == 0 else f"{n},{m}"
        out.append(FieldBundle(fb.key, out_plane, f, (*fb.path, f"{node.id}[{label}]"), fb.branch))
    return out


def parallel_plane(plane: Plane, point: Any, light: Any) -> Plane:
    """A plane through `point` with its normal along `light`, with the axes (u, v) of `plane`
    where the two are parallel (a spectrum moved there keeps its frame and its sampling)."""
    light = np.asarray(light, dtype=float)
    if float(np.asarray(plane.normal) @ light) > 1.0 - 1e-12:
        o = np.asarray(point, dtype=float)
        return Plane(o, light, np.asarray(plane.u), np.asarray(plane.v))
    return Plane.make(point, light, plane.v)


def spectrum_onto(
    sb: SpectrumBundle, point: Any, light: Any, log: list[str], tolerance: float | None = None
) -> SpectrumBundle:
    """A spectrum on the plane through `point` with its normal along `light` (a block's plane).
    Parallel planes, and spectra without a sampling: in the spectrum (`spectrum.propagate`, S4,
    exact per wave). A spectrum with a sampling on a tilted plane (a link's port plane is
    perpendicular to the light, the block's plane need not be): the waves would no longer lie on
    the grid of their sampling in the new frame, and S -> H behind the block would be lost; it is
    resampled through H instead (S -> H, the field onto the plane as fields are –
    `couplings.grating_field.onto_plane` –, H -> S), with a line in the log."""
    from rtt_fusion.couplings import grating_field as gf

    target = parallel_plane(sb.plane, point, light)
    if sb.support is None or float(np.asarray(sb.plane.normal) @ target.normal) > 1.0 - 1e-12:
        return propagate(sb, target, log)
    notes: list[str] = []
    fb = spectrum_to_field(sb, notes)
    front = Plane.make(point, -np.asarray(light, dtype=float))
    on = gf.onto_plane(fb, front, False, notes)
    out = field_to_spectrum(on, tolerance=tolerance, notes=notes)
    log.append(
        f"{sb.key.source}: the spectrum's plane is tilted against the block's – resampled "
        "through H onto it (S -> H -> S)"
    )
    log.extend(notes)
    return out


def grating_spectra(ctx: Context, node: Node, sb: SpectrumBundle) -> list[SpectrumBundle]:
    """A plane-wave spectrum through the grating (stage R30c): moved onto the grating's plane in
    the spectrum (`spectrum.propagate`, S4), every wave through FourierGrating on its own and
    every order of the chosen side a spectrum of its own, the incident one shifted by n·K
    (`couplings.grating_field.spectrum_through`; continuous stays continuous, decision 1)."""
    from rtt_fusion.couplings import grating_field as gf

    point = np.asarray(node.params.get("point", [0.0, 0.0, 0.0]), dtype=float)
    normal = np.asarray(node.params.get("normal", [0.0, 0.0, 1.0]), dtype=float)
    normal = normal / np.linalg.norm(normal)
    light = -normal if float(np.asarray(sb.plane.normal) @ normal) < 0 else normal
    log: list[str] = []
    try:
        moved = spectrum_onto(sb, point, light, log, field_tolerance(ctx.shared))
        handle = _field_handle(ctx, node, sb.wavelength_um)
        side = "front" if str(node.params.get("side", "reflected")) == "reflected" else "back"
        wanted = {int(m) for m in node.params.get("orders", []) or []}
        transfers = ctx.shared.setdefault("fg_grating_transfers", {}).setdefault(
            (handle.content_hash, tuple(sorted(wanted))), {}
        )
        by_order = gf.spectrum_through(
            handle,
            moved,
            node.params.get("grating_vector", [1.0, 0.0, 0.0]),
            side,
            orders=(lambda n, m: n in wanted) if wanted else None,
            cache=transfers,
            log=log,
            transfer=str(node.params.get("field_transfer", "exact")),
        )
    except FieldError as e:
        raise ExecutionError("exec.field", str(e), node.id) from e
    except (ValueError, RuntimeError) as e:
        raise ExecutionError("exec.solver", f"FourierGrating: {e}", node.id) from e
    finally:
        ctx.log.extend(f"{node.id}: {line}" for line in log)
    out: list[SpectrumBundle] = []
    for (n, m), b in sorted(by_order.items()):
        label = f"{n}" if m == 0 else f"{n},{m}"
        out.append(replace(b, path=(*sb.path, f"{node.id}[{label}]")))
    return out


def transmitting(node: Node, socket: str) -> Node:
    """The node as its socket sees it: `back_out` (the back port, #120) always gives the
    transmitted orders; `out` gives the orders of the side `side` chooses (one port, as before)."""
    if socket != "back_out" or node.params.get("side") == "transmitted":
        return node
    return replace(node, params={**node.params, "side": "transmitted"})


def grating(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> list[Any]:
    node = transmitting(node, socket)
    spectra = [b for b in inputs.get("in", []) if isinstance(b, SpectrumBundle)]
    if spectra:
        rest = [b for b in inputs.get("in", []) if not isinstance(b, SpectrumBundle)]
        if not embedded.has(node, *CONFIG[:2]):
            # a table describes rays: a spectrum at a table grating becomes rays at its port
            notes: list[str] = []
            try:
                rest += [spectrum_to_rays(sb, notes) for sb in spectra]
            except FieldError as e:
                raise ExecutionError("exec.field", str(e), node.id) from e
            finally:
                ctx.log.extend(f"{node.id}: {line}" for line in notes)
            ctx.log.append(f"{node.id}: spectrum converted to rays (the table is for rays)")
            return grating(ctx, node, socket, {"in": rest})
        from_spectra: list[Any] = [o for sb in spectra for o in grating_spectra(ctx, node, sb)]
        return from_spectra + (grating(ctx, node, socket, {"in": rest}) if rest else [])
    fields = [b for b in inputs.get("in", []) if isinstance(b, FieldBundle)]
    if fields:
        rays = [b for b in inputs.get("in", []) if isinstance(b, RayBundle)]
        if not embedded.has(node, *CONFIG[:2]):
            # a table describes rays: a field arriving at a table grating becomes rays at its port
            ctx.log.append(f"{node.id}: field converted to rays (the table is for rays)")
            try:
                rays += [field_to_rays(fb) for fb in fields]
            except FieldError as e:
                raise ExecutionError("exec.field", str(e), node.id) from e
            return grating(ctx, node, socket, {"in": rays})
        from_fields: list[Any] = [o for fb in fields for o in grating_fields(ctx, node, fb)]
        return from_fields + (grating(ctx, node, socket, {"in": rays}) if rays else [])
    built = embedded.has(node, *CONFIG[:2]) and not embedded.has(node, *TABLE[:2])
    held = None if built else _table(ctx, node)
    if held is not None and socket == "back_out" and held.side != "transmitted":
        raise ExecutionError(
            "exec.param",
            f"the table holds {held.side} orders; the back port needs a table of the transmitted "
            "orders (or a FourierGrating configuration)",
            node.id,
        )
    n_in0 = float(node.params.get("n_in", 1.0))

    def table_for(lam: float, d_loc: FloatArray) -> jt.JonesTable:
        if held is not None:
            return held
        return _built_table(ctx, node, lam, n_in0 * d_loc[:, :2])

    return rays_through(ctx, node, inputs.get("in", []), table_for, built)


#: a block's Jones table for one wavelength (µm) and the local unit directions of the live
#: incident rays (n × 3, z along the incident light)
TableFor = Callable[[float, FloatArray], jt.JonesTable]


def rays_through(
    ctx: Context, node: Node, bundles: list[Any], table_for: TableFor, built: bool
) -> list[RayBundle]:
    """Rays through a grating block with a Jones table (R19a; shared by `fg.grating` and
    `hpfem.grating`, R35): every requested order of the table a bundle of its own. `built`: the
    table is computed around the rays (its log line suggests a smaller σ margin and step)."""
    point = np.asarray(node.params.get("point", [0.0, 0.0, 0.0]), dtype=float)
    normal = np.asarray(node.params.get("normal", [0.0, 0.0, 1.0]), dtype=float)
    normal = normal / np.linalg.norm(normal)
    gvec = np.asarray(node.params.get("grating_vector", [1.0, 0.0, 0.0]), dtype=float)
    out: list[RayBundle] = []
    for b in bundles:
        if not isinstance(b, RayBundle) or not np.any(b.alive):
            continue  # no light (e.g. the blocked group behind a polariser): nothing to diffract
        d_mean = np.asarray(b.direction)[np.asarray(b.alive)].mean(axis=0)
        z = normal if float(d_mean @ normal) > 0 else -normal  # local z along the incident light
        x = gvec - z * float(gvec @ z)
        x = x / np.linalg.norm(x)
        y = np.cross(z, x)
        rot = np.stack([x, y, z])  # global -> local: v @ rot.T
        plane = Plane(point, z, x, y)
        moved, uv = plane.intersect(b)
        alive = np.asarray(moved.alive)
        if not np.any(alive):
            continue  # every ray misses the grating's plane
        d_loc = np.asarray(moved.direction) @ rot.T
        lam = b.wavelength_um
        table = table_for(lam, d_loc[alive])
        if abs(float(b.index) - table.n_in) > 1e-9:
            ctx.log.append(
                f"{node.id}: rays arrive in index {b.index}, the grating expects {table.n_in} on "
                "that side"
            )
        reflected = table.side == "reflected"
        orders = [int(m) for m in node.params.get("orders", []) or table.orders]
        unknown = [m for m in orders if m not in table.orders]
        if unknown:
            raise ExecutionError("exec.param", f"orders {unknown} not in the table", node.id)
        sigma = table.n_in * d_loc[:, :2]
        if not _inside(table.wavelengths_um, lam):
            raise ExecutionError(
                "exec.grating_range", f"wavelength {lam} µm outside the table", node.id
            )
        e_in = moved.field_direction()
        prt_in = (
            np.asarray(moved.prt)
            if moved.prt is not None
            else np.tile(np.eye(3, dtype=complex), (moved.size, 1, 1))
        )
        for m in orders:
            sig_m = sigma + np.array([m * lam / table.period_um, 0.0])
            rho = np.hypot(sig_m[:, 0], sig_m[:, 1])
            ok = alive & (rho < table.n_out)
            cz = np.sqrt(np.clip(table.n_out**2 - rho**2, 0.0, None))
            sign = -1.0 if reflected else 1.0
            d_out = np.stack([sig_m[:, 0], sig_m[:, 1], sign * cz], axis=-1) / table.n_out
            p_glob = np.zeros((moved.size, 3, 3), dtype=complex)
            cache: dict[tuple[float, float], Any] = {}
            dropped = 0
            fast = jt.prt_many(table, m, lam, sigma, ok)  # all rays in C++ (R12)
            if fast is not None:
                p_loc, valid = fast
                dropped = int(np.count_nonzero(ok & ~valid))
                ok = valid
                p_glob = np.einsum("ij,njk,kl->nil", rot.T, p_loc, rot)
            for k in np.flatnonzero(ok) if fast is None else ():
                key = (round(float(sigma[k, 0]), 12), round(float(sigma[k, 1]), 12))
                if key not in cache:
                    if not (
                        _inside(table.sigma_x, key[0]) and _inside(table.sigma_y, key[1])
                    ) or jt.near_rayleigh_anomaly(table, lam, *key):
                        cache[key] = None
                    else:
                        jm = jt.interpolate(table, m, lam, *key)
                        if not np.all(np.isfinite(jm)):
                            cache[key] = None
                        else:
                            p_loc = jt.prt_matrix(
                                jm,
                                key,
                                (key[0] + m * lam / table.period_um, key[1]),
                                table.n_in,
                                table.n_out,
                                reflected,
                            )
                            cache[key] = rot.T @ p_loc @ rot
                p = cache[key]
                if p is None:
                    ok[k] = False
                    dropped += 1
                    continue
                p_glob[k] = p
            if dropped:
                ctx.log.append(
                    f"{node.id}: order {m}: {dropped} rays outside the table or near a Rayleigh "
                    "anomaly"
                    + (
                        " – a smaller σ margin and σ step (the block's Ray path settings) keep the "
                        "table off an anomaly the rays themselves do not cross"
                        if built
                        else ""
                    )
                )
            if not np.any(ok):
                continue
            c, prt_out = split_prt(p_glob, e_in, prt_in)
            opl = np.asarray(moved.opl) + m * (lam * 1e-3) * uv[:, 0] / (table.period_um * 1e-3)
            out.append(
                moved.evolve(
                    direction=d_out @ rot,
                    opl=opl,
                    amplitude=np.asarray(moved.amplitude) * np.where(ok, c, 0.0),
                    alive=ok & (np.abs(c) > 0),
                    prt=prt_out,
                    index=table.n_out,
                    path=(*b.path, f"{node.id}[{m}]"),
                    source_frame=_carry(moved.source_frame, d_mean, (d_out @ rot)[ok].mean(axis=0)),
                )
            )
    return out


def split_prt(p: Any, e_in: Any, prt_in: Any) -> tuple[Any, Any]:
    """A ray's new field P·E as a complex scalar amplitude (for the ray image R) along a complex
    unit polarisation (`light.split_field`, R31; before R31 a real direction, which kept only the
    linear part of an elliptical field in the amplitude) and the rest in prt, so that
    a·prt·jones is the full field (for fields H): (c, prt_out) with the new amplitude a·c."""
    f_out = np.einsum("nij,nj->ni", p, e_in)
    c, _ = split_field(f_out)
    safe = np.where(np.abs(c) > 1e-300, c, 1.0)
    prt_out = np.einsum("nij,njk->nik", p, prt_in) / safe[:, None, None]
    return c, prt_out


def _carry(frame: Any, a: Any, b: Any) -> Any:
    """Source axes carried from direction a to b: reflection if the order runs back, else the
    smallest rotation (as for refraction)."""
    if frame is None:
        return None
    a = a / np.linalg.norm(a)
    b = b / np.linalg.norm(b)
    f = np.asarray(frame, dtype=float)
    if float(a @ b) < 0:
        n = (b - a) / np.linalg.norm(b - a)
        return f - 2.0 * np.outer(f @ n, n)
    return f @ rotation_between(a, b).T


#: the ports of a grating block (#120): light in at the front; out at the front the orders of
#: the side `side` chooses (one port, as a mirror), out at the back the transmitted orders – so a
#: transmission grating is a step of a branch between two neighbours
PORTS = (PortSpec("front", "in", "out", "front"), PortSpec("back", "", "back_out", "back"))
SCATTER = (("front", "front", "full", ()), ("front", "back", "full", ()))


def port_frames(n: Node) -> dict[str, PortFrame]:
    """Front and back port in the grating's plane: the front faces along `normal`, the back
    against it."""
    normal = np.asarray(n.params.get("normal", [0.0, 0.0, 1.0]), dtype=float)
    normal = normal / np.linalg.norm(normal)
    point = n.params.get("point", [0.0, 0.0, 0.0])
    origin = (float(point[0]), float(point[1]), float(point[2]))
    return {
        "front": PortFrame(origin, (float(normal[0]), float(normal[1]), float(normal[2]))),
        "back": PortFrame(origin, (-float(normal[0]), -float(normal[1]), -float(normal[2]))),
    }


#: the input a meta block's drive links into: the block moves along its normal (R19b, like a
#: mirror); its pose input (R26) moves it rigidly – both by moving the surface it replaced
DRIVE = data_in("drive", "drive", "drive")

TYPE = NodeType(
    "fg.grating",
    Category.SPLITTER,
    (
        light_in("in", "RHS", "front"),
        light_out("out", "RHS", "front", label="orders"),
        light_out("back_out", "RHS", "back", label="transmitted orders"),
        DRIVE,
    ),
    (
        ParamSpec(
            "drive",
            "number",
            0.0,
            unit="mm",
            description="shift along the surface normal (set by a meta block's drive, e.g. a "
            "z-scan): moves the replaced surface, the solution stays",
        ),
        ParamSpec(
            "table",
            "file",
            "",
            description="Jones table (raytatouille-result file); Check workflow stores it in the "
            "block (table_data) and clears the path",
        ),
        ParamSpec(
            "fouriergrating",
            "file",
            "",
            description="FourierGrating configuration: the block builds its table around the rays "
            "(R) or computes every plane wave of a field (H); Check workflow stores it in the "
            "block (config) and clears the path",
        ),
        ParamSpec(
            "config",
            "data",
            {},
            description="the FourierGrating configuration held by the block (before the file)",
        ),
        ParamSpec(
            "table_data",
            "data",
            {},
            description="the Jones table held by the block (before the file)",
        ),
        ParamSpec(
            "side",
            "choice",
            "reflected",
            options=("reflected", "transmitted"),
            description="the orders at out (with a configuration); back_out always gives the "
            "transmitted orders",
        ),
        ParamSpec(
            "orders", "numbers", [], description="orders to pass on; empty: all of the table"
        ),
        ParamSpec("n_in", "number", 1.0, description="index of the incident medium (R, built)"),
        ParamSpec(
            "sigma_step",
            "number",
            0.01,
            minimum=1e-5,
            group="Ray path",
            label="σ step of the table",
            description="spacing of the Jones table's nodes in the direction cosines σ = n·sin θ "
            "of the incident rays (cubic interpolation between them): smaller is more exact and "
            "needs more FourierGrating solves",
        ),
        ParamSpec(
            "sigma_margin",
            "number",
            0.01,
            minimum=0.0,
            group="Ray path",
            label="σ margin of the table",
            description="how far the table reaches beyond the σ range of the incident rays",
        ),
        ParamSpec("point", "point", [0.0, 0.0, 0.0], unit="mm"),
        ParamSpec("normal", "point", [0.0, 0.0, 1.0]),
        ParamSpec("grating_vector", "point", [1.0, 0.0, 0.0], description="local x, ⟂ grooves"),
        ParamSpec(
            "field_transfer",
            "choice",
            "exact",
            options=("exact", "interpolated"),
            group="Field path",
            description="exact: FourierGrating per plane wave; interpolated: from a verified "
            "sub-grid of the spectrum (1e-8), much faster for wide beams",
        ),
        ParamSpec(
            "field_threshold",
            "number",
            1e-10,
            group="Field path",
            description="plane waves below this share of the largest amplitude are left out (H)",
        ),
        ParamSpec(
            "field_grid_max",
            "integer",
            1024,
            group="Field path",
            description="at most this many grid points per axis for a field (H)",
        ),
    ),
    (("out", ("in",)), ("back_out", ("in",))),
    ports=PORTS,
    scatter=SCATTER,
    port_frames=lambda n: port_frames(n),
    description="Periodic sample (FourierGrating table): diffraction orders as channels",
    extra_sockets=(DRIVE,),  # documents whose blocks stored their sockets before
)

grating.representations = frozenset("RHS")  # type: ignore[attr-defined]

EVALUATORS: dict[str, Evaluator] = {"fg.grating": grating}


def register(registry: NodeTypeRegistry) -> dict[str, Evaluator]:
    registry.add(TYPE)
    return dict(EVALUATORS)
