"""Execution of graphs imported from Raytatouille (stage R15).

R15 runs the Raytatouille blocks of an imported graph as whole paths ("chain fusion"): a detector
block traces every path of the system that ends at it (`graph.meta["paths"]`, written by the
importer), for each field point and wavelength, and images the bundles coherently
(`imaging.coherent_image`). The other Raytatouille blocks only carry the structure; per-block
execution follows when solver blocks sit between them (R19). A muted block takes its paths out of
the computation (bypassing an element needs Raytatouille #380).

Rays: `rt.trace.make_rays` with a hexapolar pupil; for paths that it cannot aim (no stop, folded
and tilted paths) start rays on the same grid over the stop opening – or, without a stop, over the
entrance pupil diameter (`aperture.type = "epd"`) in front of the first surface – parallel along
the field angles. Amplitude √weight (Raytatouille's power-normalised weight), phase k₀·OPL with
Raytatouille's OPL (vacuum-equivalent). Each coherence group (field point × wavelength) carries
the power factor w_λ·w_field of the system (`wavelengths[].weight`, `fields.points[].weight`,
default 1; absolute, not normalised – #155): its amplitude is multiplied by √(w_λ·w_field), a
group of weight 0 is not traced. Several paths of a group interfere: they are traced with the
polarisation ray tracing and go as two input polarisations, so the phases of the Fresnel
coefficients (a metal, an internal reflection, total internal reflection) enter as node-wise and
in H – unless all their polarisation maps agree up to a positive factor (ideal mirrors and beam
splitters), where the scalar amplitude √weight gives the same image (`_coherent_paths_light`).

Fields (R18b): if the plan gives the link into the detector the representation H, the rays are
taken right after the last surface before the detector (recorded path, with Raytatouille's
power-normalised polarisation matrix P), turned into hybrid fields (`field.rays_to_field`,
Fieldtracing ADR 0004: U = sqrt(s/2)·sqrt(n_in cos γ_in dA_in/(n_out cos γ_out dA_out))·
exp(−iπμ/2)·P_T·jones with s = weight/(½‖P_T‖²_F)) and propagated to the detector by
Fieldtracing's planner (`field.field_image`). Raytatouille's source is unpolarised: two orthogonal
input polarisations are two coherence groups with half the power each. The refractive indices
come from the recorded OPL (ΔOPL/length of the first and the last segment), the parity of the ray
map from the reflections (direction against the surface axis before and after each event).
Executors of this backend may run R and H (`execute.WITH_FIELDS`); fieldtracing is needed for H.

Spectra (R30b): with S planned on the link into the detector, the fields after the last surface
become plane-wave spectra (H -> S on their plane, `spectrum.field_to_spectrum`) and the image is
the sum of the waves on the pixels (`spectrum.spectrum_image`) – along whole paths as node-wise
(there the executor converts on the link). With `execute.WITH_SPECTRA`.

Node-wise (R25, ADR ports, poses, branches): every Raytatouille block passes the light of each
branch along its own events (a *run*: the events of the block in a path of the system), the
source starts two input polarisations per field point and wavelength and per branch (aimed along
a system path that starts in the same block), the detector images what arrives. Bundles carry
their branch and position in it (`RayBundle.branch`), so a block passed twice takes the right run
and a block that replaced a Raytatouille block (R19b) acts in between, placed where the replaced
surface was. Rays lost on the way stay in the bundle, marked dead (the image triangulates over the
start grid); a ray that starts on or behind a run's first surface misses it (Raytatouille), as
along a whole path.
On an H link the bundle gets the medium behind its last surface. Chosen with
shared["rtt_execution"] = "nodes", or automatically when a branch of the model is no path of the
system; "paths" (and "auto" otherwise) keeps whole paths. Node-wise equals whole paths to rounding
(W43).

`shared` of the executor: "system" (raytatouille.System), optional "materials"
(MaterialLibrary), "rings" (pupil rings, default 30), "pixels" ([nx, ny], default [256, 256]),
"gaussian_waist" (Gaussian illumination exp(−ρ²/w²) with w relative to the pupil radius, e.g. a
laser; default uniform – a hard-edged beam, whose Fresnel diffraction H shows and R does not; a
source's own parameter `gaussian_waist` takes precedence for its system, #176).
The detector block's `half_size` ([hu, hv] mm) overrides the detector aperture as image window.
"""

from __future__ import annotations

import functools
import json
import math
import re
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, replace
from typing import Any

import numpy as np

from rtt_fusion.graph import (
    extended_source,
    layered_sample,
    ray_paths,
    surface_height,
    thermoreflectance,
)
from rtt_fusion.graph.execute import Context, Evaluator, ExecutionError
from rtt_fusion.graph.field import (
    FieldBundle,
    FieldError,
    field_image,
    field_tolerance,
    near_focus,
    rays_to_fields,
)
from rtt_fusion.graph.imaging import Image, coherent_image
from rtt_fusion.graph.light import (
    CoherenceKey,
    Plane,
    RayBundle,
    rotation_between,
    split_field,
)
from rtt_fusion.graph.model import Node
from rtt_fusion.graph.optics import hexapolar
from rtt_fusion.graph.planner import link_key
from rtt_fusion.graph.pose import angles_xyz, offset_of, rotation_xyz
from rtt_fusion.graph.spectrum import SpectrumBundle, field_to_spectrum, spectrum_image
from rtt_fusion.graph.validate import SURFACE_INPUTS, node_sockets


def _passed(rec: Any) -> Any:
    """Rays that passed every event of a recorded path. Raytatouille gives a ray lost at event j
    count = j + 2 slots and lost_at = j – for the last event that is count = slots too, so the
    loss index decides."""
    return (np.asarray(rec.count) == rec.slots) & (np.asarray(rec.lost_at) == -1)


# ------------------------------------------------------------- several sources (#176)

#: key in `shared` naming the system an evaluation computes: the `rtt_source` of a further
#: source (`importer.add_raytatouille`); absent for the first system, so a model with one source
#: computes exactly as before
ACTIVE = "rtt_active_source"


def _active(ctx: Context) -> str | None:
    value = ctx.shared.get(ACTIVE)
    return None if value is None else str(value)


def _graph_sources(ctx: Context) -> tuple[dict[str, str | None], dict[str, str | None]]:
    """The system of every branch (by name) and every block (by id without the copy suffix):
    `importer.node_sources`; all None without a marked block (one source)."""
    from rtt_fusion.graph.importer import SOURCE_PARAM, node_sources

    nodes = [n for n in ctx.graph.nodes.values() if "@" not in n.id]
    branches = [
        (str(b["name"]), [tuple(x) for x in b.get("steps", [])])
        for b in ctx.graph.meta.get("branches", [])
    ]
    if not any(SOURCE_PARAM in n.params for n in nodes):
        return {name: None for name, _ in branches}, {n.id: None for n in nodes}
    by_node = node_sources(nodes, branches)
    by_branch = {name: by_node.get(str(steps[0][0])) for name, steps in branches if steps}
    return by_branch, by_node


def _source_of(ctx: Context, node: Node) -> str | None:
    """The system a block belongs to: its `rtt_source`, else that of the branches through it."""
    mark = node.params.get("rtt_source")
    if mark is not None:
        return str(mark)
    return _graph_sources(ctx)[1].get(_base_id(node.id))


def _mine(ctx: Context, node: Node) -> bool:
    """Whether a block belongs to the system the present evaluation computes."""
    return _source_of(ctx, node) == _active(ctx)


def _waist(ctx: Context) -> float:
    """The Gaussian illumination of the present system (#176): exp(−ρ²/w²) with w relative to the
    pupil radius – the `gaussian_waist` of its `rtt.source` block if > 0, else the run's
    shared["gaussian_waist"] (default 0: uniform)."""
    for n in ctx.graph.nodes.values():
        if n.type_id == "rtt.source" and "@" not in n.id and _mine(ctx, n):
            own = float(n.params.get("gaussian_waist", 0.0) or 0.0)
            if own > 0:
                return own
    return float(ctx.shared.get("gaussian_waist", 0.0) or 0.0)


def _fibre(ctx: Context) -> extended_source.Fibre | None:
    """The fibre end of the present system's `rtt.source` (#205), or None (point sources)."""
    for n in ctx.graph.nodes.values():
        if n.type_id == "rtt.source" and "@" not in n.id and _mine(ctx, n):
            try:
                return extended_source.Fibre.of(n.params)
            except extended_source.FibreError as e:
                raise ExecutionError("exec.param", str(e), n.id) from e
    return None


def _paths(ctx: Context) -> dict[str, list[str]]:
    """`graph.meta["paths"]` of the branches of the present system (all with one source)."""
    paths: dict[str, list[str]] = ctx.graph.meta.get("paths", {})
    by_branch, _ = _graph_sources(ctx)
    active = _active(ctx)
    return {name: blocks for name, blocks in paths.items() if by_branch.get(name) == active}


def _skey(ctx: Context, name: str) -> str:
    """The `shared` key of a cache of the present system: surface ids and element locations
    repeat between systems, so each system has its own caches (the first one the old keys)."""
    active = _active(ctx)
    return name if active is None else f"{name}:{active}"


def _coherence_source(ctx: Context) -> str:
    """The source of the coherence groups of the present system: "source" for the first (the
    keys as before), the source's id for a further one – light of two sources never interferes."""
    active = _active(ctx)
    return "source" if active is None else active


@contextmanager
def _in_system(ctx: Context, node: Node) -> Iterator[None]:
    """For the time of an evaluation the system of `node` is the present one (evaluations nest:
    the previous one comes back)."""
    had, previous = ACTIVE in ctx.shared, ctx.shared.get(ACTIVE)
    source = _source_of(ctx, node)
    if source is None:
        ctx.shared.pop(ACTIVE, None)
    else:
        ctx.shared[ACTIVE] = source
    try:
        yield
    finally:
        if had:
            ctx.shared[ACTIVE] = previous
        else:
            ctx.shared.pop(ACTIVE, None)


def _of_its_system(fn: Evaluator) -> Evaluator:
    """An evaluator that computes in the system of its block (`_in_system`)."""

    @functools.wraps(fn)
    def run(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> Any:
        with _in_system(ctx, node):
            return fn(ctx, node, socket, inputs)

    return run


def _foreign_surfaces(ctx: Context, node: Node) -> list[str]:
    """The Raytatouille surfaces a block of another kind replaced (a grating as the sample): the
    events its place takes in the paths of the system (`_events_of_blocks`, before any offset)."""
    found: list[str] = []
    paths = _paths(ctx)
    d = _base_json(ctx)
    for name, blocks in paths.items():
        if node.id not in blocks or not any(p.get("name") == name for p in d.get("paths", [])):
            continue
        groups = _events_of_blocks(ctx, name, d)
        for e in groups[blocks.index(node.id)]:
            if str(e["surface"]) not in found:
                found.append(str(e["surface"]))
    if not found:
        raise ExecutionError(
            "exec.param", "the block replaces no Raytatouille surface it could move", node.id
        )
    return found


def _block_surfaces(ctx: Context, node: Node) -> list[str]:
    """The surfaces a block moves: a Raytatouille block's own, a replacing block's replaced."""
    if node.type_id.startswith("rtt."):
        return [str(s) for s in node.params.get("surfaces", [])]
    return _foreign_surfaces(ctx, node)


def _offsets(ctx: Context) -> dict[str, list[float]]:
    """Shifts of blocks per surface id (mm, frame of the parent assembly): the parameter
    `offset`, plus `drive` (set by a phase shifter linked to the block) along the block's
    surface normal (its local +z). A block that replaced a Raytatouille block (a grating as the
    sample, `fg.grating`, `hpfem.grating`) moves the surfaces it replaced: its solution does not
    depend on where it stands, the light's path to it and back does. A block an actuator carries
    (`keep_pose`) is placed by the stage and moves nothing here."""
    out: dict[str, list[float]] = {}
    on_paths = {b for blocks in _paths(ctx).values() for b in blocks}
    for n in ctx.graph.nodes.values():
        if n.muted or not _mine(ctx, n):
            continue
        own = n.type_id.startswith("rtt.")
        drive = float(n.params.get("drive", 0.0) or 0.0)
        if not own and (drive == 0.0 or n.id not in on_paths or n.params.get("keep_pose")):
            continue  # a carried block (keep_pose) is placed by its stage, not by its surface
        offset = np.asarray(
            ([float(v) for v in (n.params.get("offset") or [])] + [0.0, 0.0, 0.0])[:3]
            if own
            else [0.0, 0.0, 0.0]
        )
        if drive != 0.0:
            offset = offset + drive * _normal_in_parent(ctx, n)
        if np.any(np.abs(offset) > 0):
            for s in _block_surfaces(ctx, n):
                out[str(s)] = [float(v) for v in offset]
    return out


def _apply_offsets(d: dict[str, Any], offsets: dict[str, list[float]]) -> dict[str, Any]:
    """Moves every element holding a listed surface by its offset (frame of its parent)."""

    def visit(node: dict[str, Any]) -> None:
        ids = {str(s.get("id")) for s in node.get("surfaces", []) if isinstance(s, dict)}
        hit = next((offsets[i] for i in ids if i in offsets), None)
        if hit is not None:
            pose = node.setdefault("pose", {})
            position = pose.setdefault("position", [0.0, 0.0, 0.0])
            for k in range(3):
                v = position[k]
                if isinstance(v, dict):
                    v["value"] = float(v.get("value", 0.0)) + hit[k]
                else:
                    position[k] = float(v) + hit[k]
        for child in node.get("children", []):
            if isinstance(child, dict):
                visit(child)

    visit(d["root"])
    return d


def _base_json(ctx: Context) -> dict[str, Any]:
    """The system to compute with: generated from the data of the graph's blocks (S2, ADR
    Nachtrag 1: the workflow is the truth), or – for a graph without them – shared["system"]."""
    generated = _generated(ctx)
    if generated is not None:
        return json.loads(generated)  # type: ignore[no-any-return]
    system = ctx.shared.get("system")
    if _active(ctx) is not None:
        raise ExecutionError(
            "exec.no_system", f"the blocks of source {_active(ctx)} carry no Raytatouille system"
        )
    if system is None:
        raise ExecutionError("exec.no_system", "the executor needs shared['system'] (rt.System)")
    d: dict[str, Any] = json.loads(system.to_json())
    return d


def _generated(ctx: Context) -> str | None:
    """The generated system of the present source as JSON text, made once per graph state (the
    blocks' data and the branches) and kept in shared."""
    from rtt_fusion.graph.importer import system_from_graph

    fingerprint = json.dumps(
        [
            [
                n.id,
                n.params.get("rtt"),
                n.params.get("runs"),
                n.params.get("rtt_system"),
                n.params.get("rtt_tree"),
                n.params.get("rtt_paths"),
            ]
            for n in ctx.graph.nodes.values()
            if n.type_id.startswith("rtt.") or "rtt" in n.params
        ]
        + [ctx.graph.meta.get("branches")],
        sort_keys=True,
    )
    name = _skey(ctx, "generated_system")
    cached = ctx.shared.get(name)
    if cached is not None and cached[0] == fingerprint:
        return cached[1]  # type: ignore[no-any-return]
    try:
        d = system_from_graph(ctx.graph, _active(ctx))
    except ValueError as e:
        raise ExecutionError("exec.system", str(e)) from e
    text = None if d is None else json.dumps(d)
    ctx.shared[name] = (fingerprint, text)
    return text


def _normal_in_parent(ctx: Context, node: Node) -> Any:
    """The surface normal of a block in the frame of its element's parent assembly: the global
    normal from the layout, the parent frame from three probe translations (cached)."""
    import raytatouille as rt

    cache = ctx.shared.setdefault(_skey(ctx, "drive_normals"), {})
    surfaces = _block_surfaces(ctx, node)
    if not surfaces:
        raise ExecutionError("exec.param", "drive: the block has no surface", node.id)
    key = surfaces[0]
    if key not in cache:
        materials = ctx.shared.get("materials", rt.MaterialLibrary())

        def surface_pose(d: dict[str, Any]) -> tuple[Any, Any]:
            compiled = _compile(rt.System.from_json(json.dumps(d)), materials)
            layout = next((x for x in rt.layout.surfaces(compiled) if x.id == key), None)
            if layout is None:
                raise ExecutionError("exec.param", f"drive: no surface {key!r}", node.id)
            return np.asarray(layout.translation, dtype=float), np.asarray(layout.rotation)

        t0, rot = surface_pose(_base_json(ctx))
        normal = rot[:, 2]
        columns = []
        for k in range(3):
            probe = [0.0, 0.0, 0.0]
            probe[k] = 1.0
            tk, _ = surface_pose(_apply_offsets(_base_json(ctx), {s: probe for s in surfaces}))
            columns.append(tk - t0)
        parent = np.column_stack(columns)  # parent unit vectors in global coordinates
        cache[key] = np.linalg.solve(parent, normal)
    return cache[key]


def _system_json(ctx: Context) -> dict[str, Any]:
    """The system as JSON with the block offsets applied: an element that holds a shifted
    surface moves by the offset (in the frame of its parent assembly); a block with a pose
    offset (R26) moves its tree node rigidly."""
    d = _base_json(ctx)
    offsets = _offsets(ctx)
    if offsets:
        d = _apply_offsets(d, offsets)
    for location, offset in _rigid(ctx).items():
        _apply_rigid(d, location, offset, ctx)
    for surface, term, _ in _heights(ctx):
        surface_height.add_term(d, surface, term)
    return d


def _surface_maps(ctx: Context, n: Node) -> list[tuple[str, Any, str]]:
    """(surface id, height map, input) of a block's linked height inputs: `height` (#173) on its
    one surface, `interfaces` (#175 L2) – a list of maps from the top down – on its surfaces in
    their order."""
    out: list[tuple[str, Any, str]] = []
    surfaces = [str(s) for s in n.params.get("surfaces", [])]
    for name in ("height", "interfaces"):
        links = ctx.graph.links_to(n.id, name)
        if not links:
            continue
        if ctx.evaluate is None:
            raise ExecutionError("exec.input", f"{name}: a height map needs the executor", n.id)
        value = ctx.evaluate(*links[0].source)
        if name == "height":
            value = value[0] if isinstance(value, list) and value else value
            maps = [value]
            if len(surfaces) != 1:
                raise ExecutionError(
                    "exec.param",
                    "height: the block needs exactly one surface for a height map",
                    n.id,
                )
        else:
            maps = list(value) if isinstance(value, list | tuple) else [value]
            if len(maps) == 1 and isinstance(maps[0], list | tuple):
                maps = list(maps[0])  # a list handed on in a list
            if len(maps) > len(surfaces):
                raise ExecutionError(
                    "exec.param",
                    f"interfaces: {len(maps)} maps for the {len(surfaces)} surfaces of the block "
                    "(one map per surface, from the top down)",
                    n.id,
                )
        for k, m in enumerate(maps):
            if not hasattr(m, "heights") or not hasattr(m, "extent"):
                what = "a height map" if name == "height" else "a list of height maps"
                raise ExecutionError("exec.input", f"{name}: connect {what}", n.id)
            out.append((surfaces[k], m, name))
    return out


def _heights(ctx: Context) -> list[tuple[str, dict[str, Any], str]]:
    """(surface id, grid_sag term, fingerprint) of every Raytatouille block whose input `height`
    (#173) or `interfaces` (#175 L2) is linked: the maps, evaluated through the executor, laid
    onto the block's surfaces (`surface_height`). The terms are kept per map and placement."""
    out: list[tuple[str, dict[str, Any], str]] = []
    base: dict[str, Any] | None = None
    for n in ctx.graph.nodes.values():
        if not n.type_id.startswith("rtt.") or n.muted or "@" in n.id or not _mine(ctx, n):
            continue  # only the blocks of the system being computed (#176)
        offset = tuple(float(v) for v in (n.params.get("height_offset") or [0.0, 0.0])[:2])
        outside = str(n.params.get("height_outside", "zero") or "zero")
        for surface_id, value, name in _surface_maps(ctx, n):
            heights = np.asarray(value.heights, dtype=float)
            fp = surface_height.fingerprint(heights, value.extent, offset, outside)
            cache = ctx.shared.setdefault(_skey(ctx, "height_terms"), {})
            key = (surface_id, fp)
            if key not in cache:
                base = base if base is not None else _base_json(ctx)
                surface = surface_height.find_surface(base, surface_id)
                if surface is None:
                    raise ExecutionError("exec.param", f"{name}: no surface {surface_id!r}", n.id)
                try:
                    cache[key] = surface_height.grid_term(
                        heights,
                        tuple(value.extent),
                        surface_height.aperture_half_widths(surface),
                        (offset[0], offset[1]),
                        outside,
                    )
                except surface_height.HeightError as e:
                    raise ExecutionError("exec.param", f"{name}: {e}", n.id) from e
            out.append((surface_id, cache[key], fp))
    return out


@dataclass(frozen=True)
class Effects:
    """What the surface inputs of the present system do to the light beyond the geometry: the
    thermoreflectance (#177; by surface id) and the index paths of layered samples (#175 L2; by
    the id of the surface below the layers)."""

    reflectance: dict[str, thermoreflectance.Thermoreflectance]
    index_paths: dict[str, layered_sample.IndexPath]

    def gain(self, rec: Any, rows: Any, layouts: list[Any], upto: int) -> Any:
        """Amplitude factor of the recorded rays `rows` for the events before slot `upto`."""
        return thermoreflectance.amplitude_factor(self.reflectance, rec, rows, layouts, upto)

    def opl(self, rec: Any, rows: Any, layouts: list[Any], upto: int, wavelength_um: float) -> Any:
        """OPL (mm) the index paths and the phase of the thermoreflectance (#177 stage 2, the
        same phase at every vacuum wavelength `wavelength_um`) add to the recorded rays `rows`
        before slot `upto`."""
        return layered_sample.extra_opl(
            self.index_paths, rec, rows, layouts, upto
        ) + thermoreflectance.phase_path(self.reflectance, rec, rows, layouts, upto, wavelength_um)


NO_EFFECTS = Effects({}, {})


def _effects(ctx: Context) -> Effects:
    """The thermoreflectance and the index paths of the present system."""
    return Effects(_reflectances(ctx), _index_paths(ctx))


def _index_paths(ctx: Context) -> dict[str, layered_sample.IndexPath]:
    """The index path of every Raytatouille block of the present system whose input
    `index_path` is linked (#175 L2), by the id of the surface below the layers (`layer_bottom`,
    default the block's second surface): the map, evaluated through the executor, placed like the
    interfaces (`height_offset`, `height_outside`). It changes no geometry, so the compiled
    systems stay; the executor's key holds the map (`validate.node_through`)."""
    out: dict[str, layered_sample.IndexPath] = {}
    for n in ctx.graph.nodes.values():
        if not n.type_id.startswith("rtt.") or n.muted or "@" in n.id or not _mine(ctx, n):
            continue
        links = ctx.graph.links_to(n.id, "index_path")
        if not links:
            continue
        if ctx.evaluate is None:
            raise ExecutionError(
                "exec.input", "index_path: an index path map needs the executor", n.id
            )
        value = ctx.evaluate(*links[0].source)
        value = value[0] if isinstance(value, list) and value else value
        if not hasattr(value, "heights") or not hasattr(value, "extent"):
            raise ExecutionError("exec.input", "index_path: connect a height map (mm)", n.id)
        surfaces = [str(s) for s in n.params.get("surfaces", [])]
        bottom = str(n.params.get("layer_bottom", "") or "") or (
            surfaces[1] if len(surfaces) > 1 else ""
        )
        if len(surfaces) < 2 or bottom not in surfaces[1:]:
            raise ExecutionError(
                "exec.param",
                "index_path: the block needs a surface below the layers (layer_bottom: one of "
                f"{surfaces[1:] or 'its surfaces after the first'})",
                n.id,
            )
        offset = tuple(float(v) for v in (n.params.get("height_offset") or [0.0, 0.0])[:2])
        outside = str(n.params.get("height_outside", "zero") or "zero")
        try:
            out[bottom] = layered_sample.placed(
                value, surfaces[0], bottom, (offset[0], offset[1]), outside
            )
        except surface_height.HeightError as e:
            raise ExecutionError("exec.param", f"index_path: {e}", n.id) from e
    return out


def _reflectances(ctx: Context) -> dict[str, thermoreflectance.Thermoreflectance]:
    """The thermoreflectance of every Raytatouille block of the present system (#176) whose input
    `temperature` is linked and whose `thermoreflectance` C_TR or `thermoreflectance_phase` C_φ
    is not 0 (#177), by surface id:
    the temperature map, evaluated through the executor, placed like a height map
    (`height_offset`). It changes no geometry, so the compiled systems stay; the executor's key
    holds the map (`validate.node_through`)."""
    out: dict[str, thermoreflectance.Thermoreflectance] = {}
    for n in ctx.graph.nodes.values():
        if not n.type_id.startswith("rtt.") or n.muted or "@" in n.id or not _mine(ctx, n):
            continue
        links = ctx.graph.links_to(n.id, "temperature")
        coefficient = float(n.params.get("thermoreflectance", 0.0) or 0.0)
        phase = float(n.params.get("thermoreflectance_phase", 0.0) or 0.0)
        if not links or (coefficient == 0.0 and phase == 0.0):
            continue
        if ctx.evaluate is None:
            raise ExecutionError(
                "exec.input", "temperature: a temperature map needs the executor", n.id
            )
        value = ctx.evaluate(*links[0].source)
        value = value[0] if isinstance(value, list) and value else value
        if not hasattr(value, "values") or not hasattr(value, "extent"):
            raise ExecutionError("exec.input", "temperature: connect a temperature map", n.id)
        surfaces = [str(s) for s in n.params.get("surfaces", [])]
        if len(surfaces) != 1:
            raise ExecutionError(
                "exec.param",
                "temperature: the block needs exactly one surface for a temperature map",
                n.id,
            )
        offset = tuple(float(v) for v in (n.params.get("height_offset") or [0.0, 0.0])[:2])
        try:
            out[surfaces[0]] = thermoreflectance.placed(
                value, coefficient, (offset[0], offset[1]), phase
            )
        except thermoreflectance.ReflectanceError as e:
            raise ExecutionError("exec.param", f"temperature: {e}", n.id) from e
    return out


def _rigid(ctx: Context) -> dict[str, list[float]]:
    """Pose offsets of blocks (six values in the block's local frame) by the location of the
    block's node in the model tree; a block that replaced a Raytatouille block moves the element
    that holds the surfaces it replaced."""
    out: dict[str, list[float]] = {}
    on_paths = {b for blocks in _paths(ctx).values() for b in blocks}
    for n in ctx.graph.nodes.values():
        if n.muted or "@" in n.id or not _mine(ctx, n):
            continue
        own = n.type_id.startswith("rtt.")
        if not own and (n.id not in on_paths or n.params.get("keep_pose")):
            continue  # a carried block (keep_pose): its stage moves it, the move counts once
        o = offset_of(n)
        if np.any(o):
            location = (
                str(n.params.get("location", ""))
                if own
                else _location_of(_base_json(ctx), _foreign_surfaces(ctx, n), n.id)
            )
            out[location] = [float(v) for v in o]
    return out


def _location_of(d: dict[str, Any], surfaces: list[str], node_id: str) -> str:
    """The location ("/root/children/i/...") of the innermost element that holds all `surfaces`."""
    wanted = set(surfaces)
    best = ""

    def held(t: dict[str, Any]) -> set[str]:
        out = {str(s.get("id")) for s in t.get("surfaces", []) if isinstance(s, dict)}
        for c in t.get("children", []):
            if isinstance(c, dict):
                out |= held(c)
        return out

    def visit(t: dict[str, Any], location: str) -> None:
        nonlocal best
        if wanted <= held(t):
            best = location
            for i, c in enumerate(t.get("children", [])):
                if isinstance(c, dict):
                    visit(c, f"{location}/children/{i}")

    visit(d["root"], "/root")
    if not best or best == "/root":
        raise ExecutionError(
            "exec.pose", "the surfaces the block replaced are no element of their own", node_id
        )
    return best


def _variation(ctx: Context) -> str:
    """Key of the present geometry changes (offsets, drives, pose offsets) for the caches."""
    return json.dumps(
        {
            "offsets": _offsets(ctx),
            "rigid": _rigid(ctx),
            "heights": [[s, fp] for s, _, fp in _heights(ctx)],
        },
        sort_keys=True,
    )


def _apply_rigid(d: dict[str, Any], location: str, offset: list[float], ctx: Context) -> None:
    """Moves the tree node at `location` by the offset in its own frame, rotation about its
    pivot (ADR section 4): with p -> position + pivot + R·(p − pivot), the composed pose keeps
    the pivot and has position + R·d and R·R_offset."""
    node: Any = d
    for part in [p for p in location.split("/") if p]:
        node = node[int(part)] if isinstance(node, list) else node.get(part)
        if node is None:
            raise ExecutionError("exec.pose", f"no node {location!r} in the system")
    owner = next(
        (
            n
            for n in ctx.graph.nodes.values()
            if n.params.get("location") == location and _mine(ctx, n)
        ),
        None,
    )
    held: set[str] = set()

    def collect(t: dict[str, Any]) -> None:
        held.update(str(s.get("id")) for s in t.get("surfaces", []) if isinstance(s, dict))
        for c in t.get("children", []):
            if isinstance(c, dict):
                collect(c)

    collect(node)
    if owner is not None and held != {str(s) for s in owner.params.get("surfaces", [])}:
        raise ExecutionError(
            "exec.pose",
            "the block is part of a tree node; a pose offset moves whole tree nodes",
            owner.id,
        )
    pose = node.setdefault("pose", {})
    if (
        pose.get("order", "translate_first") != "translate_first"
        or pose.get("reference", "absolute") != "absolute"
    ):
        raise ExecutionError(
            "exec.pose", f"{location}: pose offsets need absolute, " "translate-first poses"
        )

    def values(key: str) -> list[float]:
        raw = pose.get(key, [0.0, 0.0, 0.0])
        return [float(v["value"]) if isinstance(v, dict) else float(v) for v in raw]

    def store(key: str, new: Any) -> None:
        raw = pose.setdefault(key, [0.0, 0.0, 0.0])
        for k in range(3):
            if isinstance(raw[k], dict):
                raw[k]["value"] = float(new[k])
            else:
                raw[k] = float(new[k])

    r = rotation_xyz(np.radians(values("rotation_deg")))
    position = np.asarray(values("position")) + r @ np.asarray(offset[:3])
    store("position", position)
    store("rotation_deg", np.degrees(angles_xyz(r @ rotation_xyz(offset[3:]))))


def _compile(system: Any, materials: Any) -> Any:
    """`raytatouille.compile`; its errors become `exec.compile` with what the system lacks: an
    unknown glass names the catalogue to add (Workflow panel: Glass catalogues)."""
    import raytatouille as rt

    try:
        return rt.compile(system, materials)
    except rt.errors.CompileError as e:
        diagnostics = list(getattr(e, "diagnostics", []) or [])
        catalogues = sorted(
            {
                m.group(1)
                for d in diagnostics
                if (m := re.search(r"catalog (\S+) not loaded", str(d.message)))
            }
        )
        if catalogues:
            glasses = sorted(
                {
                    m.group(1)
                    for d in diagnostics
                    if (m := re.search(r"reference '([^']+)'", str(d.message)))
                }
            )
            named = ", ".join(glasses[:6]) + (" …" if len(glasses) > 6 else "")
            raise ExecutionError(
                "exec.compile",
                f"the system's glasses come from the glass catalogue(s) {', '.join(catalogues)}, "
                f"which are not loaded ({named}); "
                "add the .agf file under Glass catalogues in the Raytracer panel and run again – "
                "it is then stored in the workflow",
            ) from e
        lines = [f"{d.code}: {d.message} ({d.location})" for d in diagnostics[:5]]
        more = f" (and {len(diagnostics) - 5} more)" if len(diagnostics) > 5 else ""
        raise ExecutionError(
            "exec.compile", f"the system does not compile: {'; '.join(lines) or e}{more}"
        ) from e


def _compiled(ctx: Context) -> Any:
    """The compiled system for the present block offsets (cached per offsets)."""
    import raytatouille as rt

    offsets = _offsets(ctx)
    generated = _generated(ctx)
    if generated is not None:  # S2: compiled from the system the workflow makes, per state
        key = f"{hash(generated)}|{_variation(ctx)}"
        cache = ctx.shared.setdefault(_skey(ctx, "compiled_generated"), {})
        if key not in cache:
            system = rt.System.from_json(json.dumps(_system_json(ctx)))
            cache[key] = _compile(system, ctx.shared.get("materials", rt.MaterialLibrary()))
        return cache[key]
    if not offsets and not _rigid(ctx) and not _heights(ctx):
        if "compiled" not in ctx.shared:
            if ctx.shared.get("system") is None:
                raise ExecutionError(
                    "exec.no_system", "the executor needs shared['system'] (rt.System)"
                )
            ctx.shared["compiled"] = _compile(
                ctx.shared["system"], ctx.shared.get("materials", rt.MaterialLibrary())
            )
        return ctx.shared["compiled"]
    key = _variation(ctx)
    cache = ctx.shared.setdefault(_skey(ctx, "compiled_by_offsets"), {})
    if key not in cache:
        system = rt.System.from_json(json.dumps(_system_json(ctx)))
        cache[key] = _compile(system, ctx.shared.get("materials", rt.MaterialLibrary()))
    return cache[key]


def _group_weights(ctx: Context, compiled: Any) -> Any:
    """Power factor of every coherence group, [field, wavelength]: the weight of the wavelength
    (`wavelengths[].weight`, from the compiled system) times that of the field point
    (`fields.points[].weight`); both ≥ 0, default 1 (#155)."""
    wl_weights = [float(w) for w in getattr(compiled, "wavelength_weights", ())]
    n_wl = len(compiled.wavelengths_um)
    wl_weights = (wl_weights + [1.0] * n_wl)[:n_wl]
    points = _system_json(ctx).get("fields", {}).get("points") or []
    field_weights = [
        float((points[f] if f < len(points) else {}).get("weight", 1.0))
        for f in range(compiled.field_count)
    ]
    return np.clip(np.outer(field_weights, wl_weights), 0.0, None)


def _weighted(apod: Any, weight: float) -> Any:
    """The apodisation times the group's amplitude factor √weight (unchanged for weight 1, so a
    system without weights computes bit for bit as before)."""
    return apod if weight == 1.0 else apod * np.sqrt(weight)


def _start_rays(
    ctx: Context,
    compiled: Any,
    path: str,
    rings: int,
    field: int,
    wavelength: int,
    points: tuple[Any, Any] | None = None,
) -> Any:
    """Rays of one field point and wavelength: make_rays, or start rays over the stop / EPD; on the
    hexapolar grid of `rings`, or at the normalised pupil `points` (px, py) if given."""
    import raytatouille as rt

    sampling = (
        rt.trace.HexapolarPupil(rings=rings)
        if points is None
        else rt.trace.PointListPupil([float(v) for v in points[0]], [float(v) for v in points[1]])
    )
    try:
        return rt.trace.make_rays(
            compiled,
            sampling,
            path=path,
            fields=[field],
            wavelength=wavelength,
        )
    except rt.RaytatouilleError:
        pass  # not aimable (no stop, tilted or folded path): build start rays below
    d = _system_json(ctx)
    layouts = rt.layout.surfaces(compiled)
    by_id = {L.id: L for L in layouts}
    events = next((p.get("events") for p in d.get("paths", []) if p.get("name") == path), "auto")
    first = by_id[events[0]["surface"]] if isinstance(events, list) and events else layouts[0]
    if first.kind == "stop" and first.aperture is not None and first.aperture[0] == "circular":
        radius, centre, rot = (
            first.aperture[1]["radius"],
            np.asarray(first.translation),
            np.asarray(first.rotation),
        )
    elif d.get("aperture", {}).get("type") == "epd":
        value = d["aperture"]["value"]
        radius = 0.5 * float(value["value"] if isinstance(value, dict) else value)
        centre, rot = np.array([0.0, 0.0, float(first.translation[2]) - 1.0]), np.eye(3)
    else:
        raise ExecutionError(
            "exec.aiming", f"path {path!r} cannot be aimed and has no stop first / EPD"
        )
    if (
        not d.get("object", {}).get("at_infinity", True)
        or d.get("fields", {}).get("type", "angle_deg") != "angle_deg"
    ):
        raise ExecutionError("exec.aiming", "start rays for field angles at infinity only (R15)")
    f = d.get("fields", {}).get("points", [{}])[field]
    direction = np.array(
        [
            np.tan(np.radians(float(f.get("x", 0.0)))),
            np.tan(np.radians(float(f.get("y", 0.0)))),
            1.0,
        ]
    )
    # the field angle in the frame of the first surface: a stop turned out of the axis (a laser
    # exit along +x before a fold) sends its rays along its own normal (#125)
    direction = rot @ (direction / np.linalg.norm(direction))
    px, py = hexapolar(rings) if points is None else (np.asarray(points[0]), np.asarray(points[1]))
    on_plane = np.stack([px * radius, py * radius, np.zeros_like(px)], -1) @ rot.T + centre
    start = on_plane - direction * (1.0 if first.kind != "stop" else 1.0 + radius)
    rays = rt.trace.RayBatch(len(px))
    for name, values in (
        ("pos_x", start[:, 0]),
        ("pos_y", start[:, 1]),
        ("pos_z", start[:, 2]),
        ("dir_x", np.full(len(px), direction[0])),
        ("dir_y", np.full(len(px), direction[1])),
        ("dir_z", np.full(len(px), direction[2])),
        ("pupil_x", px),
        ("pupil_y", py),
    ):
        np.asarray(getattr(rays, name))[:] = values
    np.asarray(rays.field)[:] = field
    np.asarray(rays.wl)[:] = wavelength
    return rays


#: bisection steps that put the start rays at a clipping edge (the edge then lies within 1/64 of a
#: ring spacing)
EDGE_STEPS = 6


def _edge_refined(
    ctx: Context, compiled: Any, path: str, rings: int, field: int, wavelength: int
) -> Any:
    """Start rays on the hexapolar grid plus rays at the edges where an aperture clips the sampled
    pupil (#69): a field (H) reaches only as far as its outermost samples, so with the grid alone
    its lit area – and its power – ends up to a ring spacing inside the true edge, depending on how
    the grid falls on it. For every pair of neighbouring start rays (Delaunay in the pupil) of which
    one passes and one is lost, `EDGE_STEPS` bisections find the edge; the innermost passing point
    of each pair joins the start rays."""
    import raytatouille as rt
    from scipy.spatial import Delaunay, QhullError

    rays = _start_rays(ctx, compiled, path, rings, field, wavelength)
    pts = np.stack([np.asarray(rays.pupil_x), np.asarray(rays.pupil_y)], -1).copy()

    def passing(q: Any) -> Any:
        probe = _start_rays(ctx, compiled, path, rings, field, wavelength, (q[:, 0], q[:, 1]))
        _, rec = rt.trace.trace(
            compiled, probe, path=path, record_path=True, max_recorded_rays=max(probe.size, 1)
        )
        ok = np.zeros(len(q), dtype=bool)
        ok[np.asarray(rec.ray_indices)] = _passed(rec)
        return ok

    alive = passing(pts)
    if alive.all() or not alive.any():
        return rays
    try:
        tri = Delaunay(pts).simplices
    except QhullError:
        return rays
    edges = np.unique(
        np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [0, 2]]]), axis=1), axis=0
    )
    edges = edges[alive[edges[:, 0]] != alive[edges[:, 1]]]
    inside = np.where(alive[edges[:, 0]], edges[:, 0], edges[:, 1])
    outside = np.where(alive[edges[:, 0]], edges[:, 1], edges[:, 0])
    a, b = pts[inside], pts[outside]
    for _ in range(EDGE_STEPS):
        m = 0.5 * (a + b)
        ok = passing(m)
        a = np.where(ok[:, None], m, a)
        b = np.where(ok[:, None], b, m)
    moved = np.any(np.abs(a - pts[inside]) > 0, axis=1)
    extra = np.unique(np.round(a[moved], 12), axis=0)
    if len(extra) == 0:
        return rays
    both = np.concatenate([pts, extra])
    return _start_rays(ctx, compiled, path, rings, field, wavelength, (both[:, 0], both[:, 1]))


@_of_its_system
def detector(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> Any:
    """The image of a Raytatouille detector: the light of its own source (#176); of a fibre
    source the irradiance from ray hits (#205)."""
    import raytatouille as rt

    fibre = _fibre(ctx)
    if fibre is not None:
        if _nodewise(ctx):
            raise ExecutionError(
                "exec.param",
                "a fibre source computes along whole paths only (not node-wise)",
                node.id,
            )
        if _input_representation(ctx, node) in ("H", "S"):
            raise ExecutionError(
                "exec.param",
                "a fibre source gives an irradiance from ray hits, no field (H) or spectrum (S)",
                node.id,
            )
    if _nodewise(ctx):
        return _detector_nodes(ctx, node, inputs)
    compiled = _compiled(ctx)
    paths = [name for name, blocks in _paths(ctx).items() if blocks and blocks[-1] == node.id]
    muted = {n.id for n in ctx.graph.nodes.values() if n.muted}
    rings = int(ctx.shared.get("rings", 30))
    layouts = list(rt.layout.surfaces(compiled))  # in the order of the surface indices
    waist = _waist(ctx)
    live = [p for p in paths if not muted & set(ctx.graph.meta["paths"][p])]
    for path in paths:
        if path not in live:
            ctx.log.append(f"{node.id}: path {path} left out (muted block on it)")

    weights = _group_weights(ctx, compiled)
    if fibre is not None:
        return _fibre_image(ctx, node, compiled, live, weights, fibre)

    def one(path: str, field: int, wl: int, fields_wanted: bool) -> Any:
        return _path_light(
            ctx,
            node,
            compiled,
            layouts,
            path,
            field,
            wl,
            rings,
            waist,
            fields_wanted,
            float(weights[field, wl]),
        )

    planned = _input_representation(ctx, node)
    fields_wanted = planned in ("H", "S")
    if not fields_wanted and _auto_fields(ctx, node) and weights.any():
        # probe with a group that carries light: the middle wavelength of the first such field
        field0 = int(np.flatnonzero(weights.any(axis=1))[0])
        lit = np.flatnonzero(weights[field0] > 0)
        middle = int(lit[np.argmin(np.abs(lit - len(compiled.wavelengths_um) // 2))])
        probe = [f for p in live for f in one(p, field0, middle, True)[1]]
        fields_wanted = _near_focus(ctx, node, compiled, probe)
    bundles: list[RayBundle] = []
    fields: list[FieldBundle] = []
    steps = max(len(live) * compiled.field_count * len(compiled.wavelengths_um), 1)
    trace_part = 0.3 if fields_wanted else 1.0  # with fields the propagation takes the rest
    # several pure paths of a group interfere: their Fresnel phases count (`_coherent_paths_light`)
    coherent = not fields_wanted and len(live) >= 2 and not _polarised(ctx)
    step = 0
    for field in range(compiled.field_count):
        for wl in range(len(compiled.wavelengths_um)):
            ctx.report(
                trace_part * step / steps,
                f"{node.name or node.id}: field {field + 1}/{compiled.field_count}, "
                f"λ {wl + 1}/{len(compiled.wavelengths_um)}",
            )
            step += len(live)
            if weights[field, wl] <= 0:
                continue  # weight 0: the group is not traced
            if coherent:
                bundles += _coherent_paths_light(
                    ctx,
                    node,
                    compiled,
                    layouts,
                    live,
                    field,
                    wl,
                    rings,
                    waist,
                    float(weights[field, wl]),
                )
                continue
            for path in live:
                rays, waves = one(path, field, wl, fields_wanted)
                bundles += rays
                fields += waves
    return _image(
        ctx, node, compiled, bundles, fields, fields_wanted, trace_part, as_spectra=planned == "S"
    )


def _fibre_image(
    ctx: Context,
    node: Node,
    compiled: Any,
    live: list[str],
    weights: Any,
    fibre: extended_source.Fibre,
) -> Image:
    """The irradiance of a fibre source on the detector from ray hits (#205): per path, field
    point and wavelength `fibre.rays` rays from the fibre end (`extended_source.fill`) traced
    along the path and binned on the pixel grid (`raytatouille.analysis.irradiance_map`), each
    group with the power π w_field w_λ – incoherent, no interference between groups or paths."""
    import raytatouille as rt

    if bool(_system_json(ctx).get("object", {}).get("at_infinity", True)):
        raise ExecutionError(
            "exec.param",
            "a fibre source needs a finite object: the fibre end lies in the object plane",
            node.id,
        )
    _, hu, hv = _detector_plane(node, compiled)
    nx, ny = (int(v) for v in ctx.shared.get("pixels", [256, 256]))
    values = np.zeros((ny, nx))
    arrived, hits = 0.0, 0
    for path in live:
        for field in range(compiled.field_count):
            for wl in range(len(compiled.wavelengths_um)):
                weight = float(weights[field, wl])
                if weight <= 0:
                    continue
                try:
                    rays = rt.trace.make_rays(
                        compiled,
                        rt.trace.RandomPupil(fibre.rays, fibre.seed),
                        path=path,
                        fields=[field],
                        wavelength=wl,
                    )
                    extended_source.fill(rays, fibre, _object_index(compiled, wl))
                    rt.trace.trace(compiled, rays, path=path)
                    binned = rt.analysis.irradiance_map(
                        compiled, rays, nx=nx, ny=ny, extent=(-hu, hu, -hv, hv)
                    )
                except (rt.RaytatouilleError, ValueError) as e:
                    raise ExecutionError(
                        "exec.trace", f"fibre source on path {path!r}: {e}", node.id
                    ) from e
                scale = math.pi * weight / fibre.rays
                values += np.asarray(binned.values, dtype=float) * scale
                arrived += float(binned.weight_counted) * scale
                hits += int(binned.rays_counted)
    lit = int(np.count_nonzero(values))
    per_pixel = hits / lit if lit else 0.0
    note = (
        f"fibre source: {per_pixel:.0f} rays per lit pixel – the image is noisy (about "
        f"{1 / math.sqrt(per_pixel):.0%} per pixel); raise fibre_rays"
        if lit and per_pixel < extended_source.FEW_RAYS_PER_PIXEL
        else ("" if lit else "fibre source: no ray reached the detector")
    )
    return Image(values, (-hu, hu, -hv, hv), ray_power=arrived, note=note)


def _input_polarisations(k0: Any) -> tuple[Any, Any]:
    """The two input polarisations of an unpolarised source, transverse to the mean start
    direction k0: x̂ made transverse (ŷ when the beam runs nearly along x) and k0 × that. One rule
    for every path and field point of a source, so that the groups of different paths – a
    reference arm and a measuring arm with a replaced sample – carry the same polarisation under
    the same key and interfere (#170; the axis least parallel to the beam switched between field
    points)."""
    k0 = np.asarray(k0, dtype=float)
    k0 = k0 / np.linalg.norm(k0)
    seed = np.array([1.0, 0.0, 0.0]) if abs(k0[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    x = seed - k0 * float(k0 @ seed)
    x = x / np.linalg.norm(x)
    return x, np.cross(k0, x)


def _polarised(ctx: Context) -> bool:
    """True if a path of the system runs through a block of another kind (a replaced sample):
    its light goes as two input polarisations (keys 0 and 1, with the polarisation ray tracing),
    and so must that of the pure paths, or the arms would not interfere (#170)."""
    name = _skey(ctx, "polarised_paths")
    cached = ctx.shared.get(name)
    paths = _paths(ctx)
    key = json.dumps(paths, sort_keys=True)
    if cached is not None and cached[0] == key:
        return bool(cached[1])
    value = any(
        b in ctx.graph.nodes and not ctx.graph.nodes[b].type_id.startswith("rtt.")
        for blocks in paths.values()
        for b in blocks
    )
    ctx.shared[name] = (key, value)
    return value


def _path_light(
    ctx: Context,
    node: Node,
    compiled: Any,
    layouts: list[Any],
    path: str,
    field: int,
    wl: int,
    rings: int,
    waist: float,
    fields_wanted: bool,
    group_weight: float = 1.0,
) -> tuple[list[RayBundle], list[FieldBundle]]:
    """The light of one path, field point and wavelength at the detector: ray bundles on its
    surface (R) or fields after the last surface before it (H); `group_weight`: the group's
    power factor (#155)."""
    foreign = [
        b
        for b in ctx.graph.meta["paths"][path]
        if b in ctx.graph.nodes and not ctx.graph.nodes[b].type_id.startswith("rtt.")
    ]
    if foreign:
        out = _split_path(ctx, node, path, foreign, field, wl, fields_wanted, group_weight)
        return ([], out) if fields_wanted else (out, [])
    polarised = not fields_wanted and _polarised(ctx)
    effects = _effects(ctx)
    rec, pupil, apod = _trace_path(
        ctx, compiled, path, rings, field, wl, waist, group_weight, fields_wanted, polarised
    )
    if polarised:
        return (
            _polarised_rays(
                ctx, node, compiled, layouts, rec, pupil, apod, path, field, wl, effects
            ),
            [],
        )
    if fields_wanted:
        try:
            return [], _fields(
                rec,
                pupil,
                compiled,
                layouts,
                path,
                field,
                wl,
                apod,
                _coherence_source(ctx),
                effects,
            )
        except FieldError as e:
            raise ExecutionError("exec.field", f"path {path}: {e}", node.id) from e
    return _scalar_rays(
        ctx, node, compiled, layouts, rec, pupil, apod, path, field, wl, effects
    ), []


def _trace_path(
    ctx: Context,
    compiled: Any,
    path: str,
    rings: int,
    field: int,
    wl: int,
    waist: float,
    group_weight: float,
    fields_wanted: bool,
    polarization: bool,
) -> tuple[Any, Any, Any]:
    """Start rays of a pure path traced along it with the recorded path: (record, start
    coordinates (N, 2), amplitude apodisation (N,) with the group's power factor)."""
    import raytatouille as rt

    rays = (
        _edge_refined(ctx, compiled, path, rings, field, wl)
        if fields_wanted
        else _start_rays(ctx, compiled, path, rings, field, wl)
    )
    pupil = np.stack([np.asarray(rays.pupil_x), np.asarray(rays.pupil_y)], -1).copy()
    apod = np.exp(-np.sum(pupil * pupil, axis=1) / waist**2) if waist > 0 else np.ones(len(pupil))
    apod = _weighted(apod, group_weight)
    _, rec = rt.trace.trace(
        compiled,
        rays,
        path=path,
        record_path=True,
        max_recorded_rays=max(rays.size, 1),
        polarization=fields_wanted or polarization,
    )
    return rec, pupil, apod


def _scalar_rays(
    ctx: Context,
    node: Node,
    compiled: Any,
    layouts: list[Any],
    rec: Any,
    pupil: Any,
    apod: Any,
    path: str,
    field: int,
    wl: int,
    effects: Effects,
) -> list[RayBundle]:
    """The rays of a pure path at the detector as one scalar bundle (key polarisation 0):
    amplitude √weight (Raytatouille's power-normalised weight of the unpolarised source), no
    phase of the interactions. Exact for the image of a single path, and for several paths of a
    coherence group only when their polarisation maps agree (`_jones_maps_agree`)."""
    count = np.asarray(rec.count)
    idx = np.asarray(rec.ray_indices)
    last = count - 1
    reached = _passed(rec)
    if not np.any(reached):
        _dark(ctx, node, path, field, wl)
    rows = np.arange(len(idx))
    weight = np.asarray(rec.weight)[rows, last]
    # thermoreflectance (#177): √(1 + C_TR ΔT) per reflection at a heated surface; the index path
    # of a layered sample (#175 L2) per pass through its layers
    gain = effects.gain(rec, rows, layouts, rec.slots - 1)
    extra = effects.opl(rec, rows, layouts, rec.slots - 1, float(compiled.wavelengths_um[wl]))
    bundle = RayBundle(
        key=CoherenceKey(_coherence_source(ctx), field, wl, 0),
        wavelength_um=float(compiled.wavelengths_um[wl]),
        position=np.asarray(rec.position)[rows, last],
        direction=np.asarray(rec.direction)[rows, last],
        opl=np.asarray(rec.opl)[rows, last]
        + _start_opl(rec, rows, _object_index(compiled, wl))
        + extra,
        amplitude=(np.sqrt(np.clip(weight, 0.0, None)) * apod[idx] * gain).astype(complex),
        source_xy=pupil[idx],
        alive=reached,
        path=(path,),
    )
    return [bundle]


#: largest |1 − γ| of a ray of a coherence group against its first ray, or against the nearest ray
#: of another path at the detector (`_jones_maps_agree`), for which its paths still interfere as
#: scalars: any two rays then err in their interference term by
#: at most 1e-5 (a phase of 1e-5 rad, λ/600000; or that much contrast – the beams of a mirror
#: tilted by 1 mrad, 2 mrad apart, give 1e-6), below the accuracy of the ray image itself (its
#: linear interpolation of the field vector, 1.7e-5 of the peak at W52)
SCALAR_MAP_TOLERANCE = 2.5e-6


def _jones_maps(rec: Any) -> Any:
    """(N, 3, 2) polarisation maps M = [prt·x, prt·y] of the rays that passed a recorded
    (polarised) path, x and y the input polarisations of `_input_polarisations`."""
    rows = np.flatnonzero(_passed(rec))
    if len(rows) == 0:
        return np.zeros((0, 3, 2), dtype=complex)
    direction = np.asarray(rec.direction)
    prt = np.asarray(rec.prt)[rows, rec.slots - 1]
    x, y = _input_polarisations(direction[rows, 0].mean(axis=0))
    return np.asarray(np.einsum("nij,jp->nip", prt, np.stack([x, y], axis=1)))


def _landing(rec: Any) -> Any:
    """(N, 3) positions at the detector of the rays of `_jones_maps` (the same rows)."""
    rows = np.flatnonzero(_passed(rec))
    return np.asarray(rec.position)[rows, rec.slots - 1].reshape(len(rows), 3)


def _unit_maps(m: Any) -> tuple[Any, Any]:
    """The lit rays (‖M‖_F > 0) of the maps `m` and their maps normalised to ‖M‖_F = 1."""
    norms = np.linalg.norm(m, axis=(1, 2))
    lit = norms > 0
    return lit, m[lit] / norms[lit, None, None]


def _jones_maps_agree(maps: list[Any], positions: list[Any] | None = None) -> bool:
    """True if the paths of one coherence group interfere as scalars: the polarisation maps of
    the rays that meet are real positive multiples of each other (M₂ = c·M₁, c > 0), to
    `SCALAR_MAP_TOLERANCE`. The unpolarised image is the incoherent sum of the two input
    polarisations, ½ Σ_p |Σ_paths a M e_p e^{ik₀OPL}|²; the interference term of two rays in it
    is that of the scalar image (amplitudes √weight) times γ = ⟨M₁, M₂⟩_F/(‖M₁‖_F ‖M₂‖_F), and
    γ = 1 only for M₂ = c·M₁, c > 0 (Cauchy–Schwarz). A phase of a Fresnel coefficient (metal,
    total internal reflection, the sign of an internal reflection), different s/p magnitudes or a
    turned polarisation break it.

    Tested first: |1 − γ| of every ray against the first one (one map for the whole group; pairs:
    at most four times that). Where the maps vary over the pupil (refracting lenses: s and p are
    transmitted differently at oblique incidence) and `positions` (the rays' landing points at
    the detector, `_landing`) are given, per pixel instead: every ray of a path against the
    nearest ray of every other path at the detector – the rays that interfere there. Two equal
    arms (a Linnik with real objectives) then stay scalar. The nearest ray stands for the
    interpolated field of its path at that point: a map varying over the ray spacing makes the
    test stricter, never looser, where the two paths land apart."""
    m = np.concatenate(maps) if maps else np.zeros((0, 3, 2), dtype=complex)
    lit, unit = _unit_maps(m)
    if not np.any(lit):
        return True
    gamma = np.einsum("nij,ij->n", unit, unit[0].conj())
    if np.max(np.abs(1.0 - gamma)) <= SCALAR_MAP_TOLERANCE:
        return True
    if positions is None or len(maps) < 2:
        return False
    from scipy.spatial import cKDTree

    units = []
    for mk, pk in zip(maps, positions, strict=True):
        lit_k, unit_k = _unit_maps(mk)
        units.append((unit_k, np.asarray(pk)[lit_k]))
    for i, (unit_i, at_i) in enumerate(units):
        for unit_j, at_j in units[i + 1 :]:
            if len(unit_i) == 0 or len(unit_j) == 0:
                continue
            nearest = cKDTree(at_i).query(at_j)[1]
            gamma = np.einsum("nij,nij->n", unit_j, unit_i[nearest].conj())
            if np.max(np.abs(1.0 - gamma)) > SCALAR_MAP_TOLERANCE:
                return False
    return True


def _coherent_paths_light(
    ctx: Context,
    node: Node,
    compiled: Any,
    layouts: list[Any],
    paths: list[str],
    field: int,
    wl: int,
    rings: int,
    waist: float,
    group_weight: float,
) -> list[RayBundle]:
    """The ray bundles (R) of several pure paths of one coherence group (field point and
    wavelength) at a detector: they interfere. Traced with the polarisation ray tracing; the
    image of an unpolarised source is the incoherent sum of two orthogonal input polarisations,
    so the paths go as two polarised bundles each (keys 0 and 1, `_polarised_rays`) – the phases
    of the Fresnel coefficients (a metal, a layer's substrate, total internal reflection) and
    their s/p difference enter. Where the rays that meet have the same polarisation map up to a
    positive factor (`_jones_maps_agree`: ideal mirrors and beam splitters; equal arms, also with
    refracting lenses, compared per pixel) the scalar bundles with amplitude √weight give the
    same image at half the cost and are used."""
    effects = _effects(ctx)
    traced = [
        (
            path,
            *_trace_path(ctx, compiled, path, rings, field, wl, waist, group_weight, False, True),
        )
        for path in paths
    ]
    build = (
        _scalar_rays
        if _jones_maps_agree(
            [_jones_maps(rec) for _, rec, _, _ in traced],
            [_landing(rec) for _, rec, _, _ in traced],
        )
        else _polarised_rays
    )
    return [
        b
        for path, rec, pupil, apod in traced
        for b in build(ctx, node, compiled, layouts, rec, pupil, apod, path, field, wl, effects)
    ]


def _polarised_rays(
    ctx: Context,
    node: Node,
    compiled: Any,
    layouts: list[Any],
    rec: Any,
    pupil: Any,
    apod: Any,
    path: str,
    field: int,
    wl: int,
    effects: Effects | None = None,
) -> list[RayBundle]:
    """The rays of a pure path at the detector as two input polarisations (keys 0 and 1, the
    frame of `_input_polarisations`), each with half the power and its polarisation ray-tracing
    matrix – as the light of a path through a replaced block, so both interfere (#170). The
    weight carries the unpolarised transmission; the matrix the polarisation-dependent part, so
    the weight is divided by the mean of the two (as in `_split_path`)."""
    reached = _passed(rec)
    if not np.any(reached):
        _dark(ctx, node, path, field, wl)
        return []
    idx = np.asarray(rec.ray_indices)
    rows = np.flatnonzero(reached)
    last = rec.slots - 1
    direction = np.asarray(rec.direction)
    prt = np.asarray(rec.prt)[rows, last]
    k_last = direction[rows, last]
    p_t = prt - np.einsum("ni,nj,njk->nik", k_last, k_last, prt)
    norm = 0.5 * np.sum(np.abs(p_t) ** 2, axis=(1, 2))
    weight = np.asarray(rec.weight)[rows, last]
    s = np.where(norm > 0, weight / np.where(norm > 0, norm, 1.0), 0.0)
    effects = effects or NO_EFFECTS
    gain = effects.gain(rec, rows, layouts, last)
    x, y = _input_polarisations(direction[rows, 0].mean(axis=0))
    base = RayBundle(
        key=CoherenceKey(_coherence_source(ctx), field, wl, 0),
        wavelength_um=float(compiled.wavelengths_um[wl]),
        position=np.asarray(rec.position)[rows, last],
        direction=k_last,
        opl=np.asarray(rec.opl)[rows, last]
        + _start_opl(rec, rows, _object_index(compiled, wl))
        + effects.opl(rec, rows, layouts, last, float(compiled.wavelengths_um[wl])),
        amplitude=(
            np.sqrt(np.clip(s / 2.0, 0.0, None)) * np.asarray(apod)[idx[rows]] * gain
        ).astype(complex),
        source_xy=np.asarray(pupil)[idx[rows]],
        alive=np.ones(len(rows), dtype=bool),
        path=(path,),
        prt=prt.astype(complex),
        source_frame=_carried_frame(
            np.stack([x, y]), direction, rows, pupil, idx, last, rec, layouts
        ),
    )
    return [
        base.evolve(
            key=CoherenceKey(_coherence_source(ctx), field, wl, p), jones=jones.astype(complex)
        )
        for p, jones in enumerate((x, y))
    ]


def _dark(ctx: Context, node: Node, path: str, field: int, wl: int) -> None:
    """A log line (once per path, field and wavelength) when no start ray passes a path: the
    image stays dark, and the reason is usually the start rays (a stop the rays miss)."""
    seen = ctx.shared.setdefault("dark_paths", set())
    if (path, field, wl) in seen:
        return
    seen.add((path, field, wl))
    ctx.log.append(
        f"{node.id}: no start ray passes path {path!r} (field {field}, wavelength {wl}) – "
        "check the first surface (stop or entrance pupil) and the field angles"
    )


def _image(
    ctx: Context,
    node: Node,
    compiled: Any,
    bundles: list[RayBundle],
    fields: list[FieldBundle],
    fields_wanted: bool,
    trace_part: float,
    spectra: list[SpectrumBundle] | None = None,
    as_spectra: bool = False,
) -> Any:
    """The image on the detector surface: rays coherently (R), fields propagated (H) or plane-wave
    spectra summed on the pixels (S, R30b; `as_spectra`: the fields become spectra first, H -> S
    on their plane after the last surface)."""
    plane, hu, hv = _detector_plane(node, compiled)
    nx, ny = (int(v) for v in ctx.shared.get("pixels", [256, 256]))
    if not fields_wanted and not spectra:
        return coherent_image(bundles, plane, float(hu), float(hv), nx, ny)

    def progress(part: float, text: str) -> None:
        ctx.report(trace_part + (1 - trace_part) * part, f"{node.name or node.id}: {text}")

    tolerance = field_tolerance(ctx.shared)
    try:
        if not as_spectra and not spectra:
            return field_image(
                fields, plane, float(hu), float(hv), nx, ny, ctx.log, progress, tolerance
            )
        waves = list(spectra or [])
        if as_spectra:
            notes: list[str] = []
            try:
                waves += [field_to_spectrum(fb, tolerance=tolerance, notes=notes) for fb in fields]
            finally:
                ctx.log.extend(f"{node.name or node.id}: {line}" for line in notes)
            fields = []
        return spectrum_image(
            waves, fields, plane, float(hu), float(hv), nx, ny, ctx.log, progress, tolerance
        )
    except FieldError as e:
        raise ExecutionError("exec.field", str(e), node.id) from e


def _detector_plane(node: Node, compiled: Any) -> tuple[Plane, float, float]:
    """The plane of the detector's surface and its half widths (its aperture or `half_size`)."""
    import raytatouille as rt

    surface = next((s for s in node.params.get("surfaces", [])), None)
    L = next((x for x in rt.layout.surfaces(compiled) if x.id == surface), None)
    if L is None:
        raise ExecutionError(
            "exec.no_surface", f"detector surface {surface!r} not in the system", node.id
        )
    rot = np.asarray(L.rotation)
    plane = Plane(np.asarray(L.translation, dtype=float), rot[:, 2], rot[:, 0], rot[:, 1])
    if L.aperture is not None and L.aperture[0] == "rectangular":
        hu, hv = L.aperture[1]["half_width_x"], L.aperture[1]["half_width_y"]
    elif L.aperture is not None:
        hu = hv = float(L.aperture[1].get("radius", L.aperture[1].get("semi_axis_x", 1.0)))
    else:
        hu = hv = 1.0
    if node.params.get("half_size"):
        hu, hv = (float(v) for v in node.params["half_size"])
    return plane, float(hu), float(hv)


def _auto_fields(ctx: Context, node: Node) -> bool:
    """Whether the detector decides itself between rays and fields: asked for
    (`shared["auto_fields"]`, the Workflow panel), every link into it on "auto" (a link set to R
    or H keeps that) and Fieldtracing installed."""
    if not ctx.shared.get("auto_fields"):
        return False
    links = ctx.graph.links_to(node.id)
    if not links or any(lk.transport != "auto" for lk in links):
        return False
    try:
        import fieldtracing  # noqa: F401
    except ImportError:
        return False
    return True


def _near_focus(ctx: Context, node: Node, compiled: Any, probe: list[FieldBundle]) -> bool:
    """Whether the detector lies near a caustic of the light (rays cross or focus there): then
    rays give no image and the detector computes fields from the last surface on (H). `probe`:
    fields of one field point and wavelength per path. The decision goes to the log."""
    plane, hu, hv = _detector_plane(node, compiled)
    window = 2.0 * max(hu, hv)
    failed: list[str] = []
    for fb in probe:
        try:
            why = near_focus(fb, plane, window, field_tolerance(ctx.shared))
        except Exception as e:  # a field the planner cannot judge: the others decide
            failed.append(str(e))
            continue
        if why is not None:
            ctx.log.append(
                f"{node.name or node.id}: the light focuses near the detector ({why}) – "
                "computed as fields from the last surface on (link auto → H)"
            )
            _record_used(ctx, node, "H", f"the light focuses near the detector ({why})")
            return True
    if failed and len(failed) == len(probe):  # none could be judged: rays as before
        ctx.log.append(f"{node.name or node.id}: no automatic wave optics ({failed[0]})")
        _record_used(ctx, node, "R", f"no automatic wave optics ({failed[0]})")
        return False
    _record_used(ctx, node, "R", "no focus near the detector")
    return False


def _record_used(ctx: Context, node: Node, representation: str, reason: str) -> None:
    """The representation the detector used on its links (on "auto") in this run: the GUI shows
    it at the link next to the planned one (R→H)."""
    for lk in ctx.graph.links_to(node.id):
        ctx.used[link_key(lk)] = {"representation": representation, "reason": reason}


# ---------------------------------------------------------------------- split paths (R19b)


def _events_of_blocks(ctx: Context, path: str, system_json: dict[str, Any]) -> list[list[Any]]:
    """The events of `path` grouped by the blocks of `graph.meta["paths"][path]`: a Raytatouille
    block takes the consecutive events on its surfaces, any other block (a replaced sample) the
    events up to the next block's surfaces."""
    events = next(
        (p.get("events") for p in system_json.get("paths", []) if p.get("name") == path), None
    )
    if not isinstance(events, list):
        raise ExecutionError(
            "exec.split", f"path {path!r} needs explicit events to be split at a block"
        )
    blocks = ctx.graph.meta["paths"][path]

    def surfaces(block_id: str) -> set[str]:
        n = ctx.graph.nodes.get(block_id)
        if n is None or not n.type_id.startswith("rtt."):
            return set()
        return {str(s) for s in n.params.get("surfaces", [])}

    groups: list[list[Any]] = []
    k = 0
    for i, b in enumerate(blocks):
        own = surfaces(b)
        group: list[Any] = []
        if own:
            while k < len(events) and str(events[k]["surface"]) in own:
                group.append(events[k])
                k += 1
        else:
            nxt = surfaces(blocks[i + 1]) if i + 1 < len(blocks) else set()
            while k < len(events) and (not nxt or str(events[k]["surface"]) not in nxt):
                group.append(events[k])
                k += 1
        groups.append(group)
    if k != len(events):
        raise ExecutionError("exec.split", f"the events of path {path!r} do not follow its blocks")
    return groups


def _split_path(
    ctx: Context,
    detector_node: Node,
    path: str,
    foreign: list[str],
    field: int,
    wl: int,
    fields_wanted: bool,
    group_weight: float = 1.0,
) -> list[Any]:
    """A path with a non-Raytatouille block (e.g. a grating as the sample): Raytatouille traces up
    to it, the block's evaluator acts on the rays, Raytatouille traces each of its outputs on.
    Two orthogonal input polarisations (unpolarised source). Returns ray bundles at the detector
    (R) or fields after the last surface before it (H). `group_weight`: the group's power factor
    (#155)."""
    import raytatouille as rt

    if len(set(foreign)) != 1:
        raise ExecutionError("exec.split", f"path {path!r}: one replaced block per path (R19b)")
    block = ctx.graph.nodes[foreign[0]]
    d = _system_json(ctx)
    groups = _events_of_blocks(ctx, path, d)
    blocks = ctx.graph.meta["paths"][path]
    i = blocks.index(block.id)
    before = [e for g in groups[:i] for e in g]
    own = groups[i]
    after = [e for g in groups[i + 1 :] for e in g]
    if not before or not after or not own:
        raise ExecutionError(
            "exec.split", f"path {path!r}: the block {block.id} needs light before and after it"
        )
    cache = ctx.shared.setdefault(_skey(ctx, "split_systems"), {})
    split_key = f"{path}|{_variation(ctx)}"
    if split_key not in cache:
        d["paths"] = [
            *d.get("paths", []),
            {"name": f"{path}#A", "events": before},
            {"name": f"{path}#B", "events": after},
        ]
        system = rt.System.from_json(json.dumps(d))
        cache[split_key] = _compile(system, ctx.shared.get("materials", rt.MaterialLibrary()))
    compiled = cache[split_key]
    layouts = list(rt.layout.surfaces(compiled))
    by_id = {L.id: L for L in layouts}
    # the block sits where the replaced surface was (pose of its first event's surface)
    L = by_id.get(str(own[0]["surface"]))
    params = dict(block.params)
    if L is not None and not params.get("keep_pose"):
        rot = np.asarray(L.rotation)
        params["point"] = [float(v) for v in np.asarray(L.translation)]
        params["normal"] = [float(v) for v in rot[:, 2]]
    placed = Node(block.id, block.type_id, block.name, params)
    evaluator = ctx.evaluators.get(block.type_id)
    if evaluator is None:
        raise ExecutionError(
            "exec.no_evaluator",
            f"no evaluator for {block.type_id} – this installation cannot compute the block "
            "(a planned type, or its plugin is not loaded)",
            block.id,
        )
    rings = int(ctx.shared.get("rings", 30))
    waist = _waist(ctx)
    # --- part A: up to the block
    rays = _start_rays(ctx, compiled, path, rings, field, wl)
    pupil = np.stack([np.asarray(rays.pupil_x), np.asarray(rays.pupil_y)], -1).copy()
    apod = np.exp(-np.sum(pupil * pupil, axis=1) / waist**2) if waist > 0 else np.ones(len(pupil))
    apod = _weighted(apod, group_weight)
    _, rec_a = rt.trace.trace(
        compiled,
        rays,
        path=f"{path}#A",
        record_path=True,
        max_recorded_rays=max(rays.size, 1),
        polarization=True,
    )
    rows = np.flatnonzero(_passed(rec_a))
    if rows.size < 3:
        _dark(ctx, block, path, field, wl)
        return []
    idx = np.asarray(rec_a.ray_indices)
    last = rec_a.slots - 1
    direction_a = np.asarray(rec_a.direction)
    prt_a = np.asarray(rec_a.prt)[rows, last]
    k_a = direction_a[rows, last]
    p_t = prt_a - np.einsum("ni,nj,njk->nik", k_a, k_a, prt_a)
    norm = 0.5 * np.sum(np.abs(p_t) ** 2, axis=(1, 2))
    weight = np.asarray(rec_a.weight)[rows, last]
    s_a = np.where(norm > 0, weight / np.where(norm > 0, norm, 1.0), 0.0)
    effects = _effects(ctx)
    s_a = s_a * effects.gain(rec_a, rows, layouts, last) ** 2
    x, y = _input_polarisations(direction_a[rows, 0].mean(axis=0))
    frame = _carried_frame(np.stack([x, y]), direction_a, rows, pupil, idx, last, rec_a, layouts)
    base = RayBundle(
        key=CoherenceKey(_coherence_source(ctx), field, wl, 0),
        wavelength_um=float(compiled.wavelengths_um[wl]),
        position=np.asarray(rec_a.position)[rows, last],
        direction=k_a,
        opl=np.asarray(rec_a.opl)[rows, last]
        + _start_opl(rec_a, rows, _object_index(compiled, wl))
        + effects.opl(rec_a, rows, layouts, last, float(compiled.wavelengths_um[wl])),
        # the field is amplitude·prt·jones; the splitter's factors are in prt (power-normalised
        # P), the polarisation-independent ones (s) in the amplitude; the block that follows
        # splits the field again into scalar and prt
        amplitude=(np.sqrt(np.clip(s_a / 2.0, 0.0, None)) * apod[idx[rows]]).astype(complex),
        source_xy=pupil[idx[rows]],
        alive=np.ones(len(rows), dtype=bool),
        path=(path,),
        prt=prt_a.astype(complex),
        source_frame=frame,
        # the rays stand on the last surface before the block and go on in the medium behind it
        # (not in the one they arrived through: the glass of an objective's last lens, #88)
        index=_index_behind(
            compiled,
            by_id.get(str(before[-1]["surface"])),
            _segment_index(rec_a, rows, last - 1, last) if last >= 1 else 1.0,
            wl,
            str(before[-1].get("kind", "")),
        ),
        source_index=_segment_index(rec_a, rows, 0, 1),
    )
    sockets = node_sockets(placed, ctx.registry) if ctx.registry is not None else ()
    in_name = next((s.name for s in sockets if s.direction.value == "in"), "in")
    out_name = next((s.name for s in sockets if s.direction.value == "out"), "out")
    out: list[Any] = []
    for p, jones in enumerate((x, y)):
        incident = base.evolve(
            key=CoherenceKey(_coherence_source(ctx), field, wl, p), jones=jones.astype(complex)
        )
        for b in evaluator(ctx, placed, out_name, {in_name: [incident]}):
            out += _trace_on(ctx, compiled, layouts, path, b, wl, field, fields_wanted, effects)
    return out


def _trace_on(
    ctx: Context,
    compiled: Any,
    layouts: list[Any],
    path: str,
    b: RayBundle,
    wl: int,
    field: int,
    fields_wanted: bool,
    effects: Effects | None = None,
) -> list[Any]:
    """Part B: trace a bundle that a block sent on, and combine OPL, field and polarisation."""
    return _trace_run(compiled, layouts, f"{path}#B", b, wl, field, fields_wanted, effects=effects)


def _trace_run(
    compiled: Any,
    layouts: list[Any],
    run: str,
    b: RayBundle,
    wl: int,
    field: int,
    fields_wanted: bool,
    first: bool = False,
    keep_all: bool = False,
    owner: str | None = None,
    effects: Effects | None = None,
) -> list[Any]:
    """Traces a bundle along the events of the path `run` of `compiled`, starting where the rays
    are, and combines OPL, field and polarisation (the field a·prt·jones goes on as a scalar
    along the complex unit polarisation plus the rest in prt, R31). `fields_wanted`: stop before
    the last event (the detector) and return fields. `first`: the bundle comes from the source –
    the medium there is taken from the first segment. `keep_all` (rays): the bundle keeps every
    ray of `b`, the ones lost on the way marked dead – the image triangulates over the source grid
    and must not bridge the gaps (as along a whole path). `owner`: the block the trace is for –
    while ray paths are recorded for drawing (`ray_paths`), the trace is noted with it.
    `effects`: the thermoreflecting surfaces (#177), √(1 + C_TR ΔT) per reflection at them, and
    the index paths of layered samples (#175 L2), added to the OPL per pass through the layers."""
    import raytatouille as rt

    alive = np.flatnonzero(np.asarray(b.alive) & (np.abs(np.asarray(b.amplitude)) > 0))
    if alive.size < 3:
        return []
    rays = rt.trace.RayBatch(int(alive.size))
    pos = np.asarray(b.position)[alive]
    dirs = np.asarray(b.direction)[alive]
    for name, values in (
        ("pos_x", pos[:, 0]),
        ("pos_y", pos[:, 1]),
        ("pos_z", pos[:, 2]),
        ("dir_x", dirs[:, 0]),
        ("dir_y", dirs[:, 1]),
        ("dir_z", dirs[:, 2]),
    ):
        np.asarray(getattr(rays, name))[:] = values
    np.asarray(rays.field)[:] = field
    np.asarray(rays.wl)[:] = wl
    _, rec = rt.trace.trace(
        compiled,
        rays,
        path=run,
        record_path=True,
        max_recorded_rays=max(rays.size, 1),
        polarization=True,
    )
    if owner is not None and ray_paths.active():
        ray_paths.note(b, np.asarray(rec.position), alive[np.asarray(rec.ray_indices)], owner)
    reached = _passed(rec)  # also a ray that starts on or behind the run's first surface: missed
    rows = np.flatnonzero(reached)
    if rows.size < 3:
        return []
    idx = np.asarray(rec.ray_indices)
    src = alive[idx[rows]]  # index into the incoming bundle
    slot = rec.slots - 2 if fields_wanted else rec.slots - 1
    slot = max(slot, 0)
    direction = np.asarray(rec.direction)
    p_b = np.asarray(rec.prt)[rows, slot]
    k_b = direction[rows, slot]
    p_t = p_b - np.einsum("ni,nj,njk->nik", k_b, k_b, p_b)
    norm = 0.5 * np.sum(np.abs(p_t) ** 2, axis=(1, 2))
    weight = np.asarray(rec.weight)[rows, slot]
    s_b = (
        np.where(norm > 0, weight / np.where(norm > 0, norm, 1.0), 0.0)
        if slot > 0
        else np.ones(len(rows))
    )
    prt_in = (
        np.asarray(b.prt)[src]
        if b.prt is not None
        else np.tile(np.eye(3, dtype=complex), (len(rows), 1, 1))
    )
    frame = (
        _carried_frame(
            np.asarray(b.source_frame),
            direction,
            rows,
            np.asarray(b.source_xy)[alive],
            idx,
            slot,
            rec,
            layouts,
        )
        if b.source_frame is not None
        else None
    )
    # the full field a·P_B·prt·jones·sqrt(s_B), split into a scalar along the complex unit
    # polarisation (the ray image R uses only that, R31) and the rest in prt (fields H use both)
    prt_total = np.einsum("nij,njk->nik", p_b, prt_in)
    jones = (
        np.asarray(b.jones, dtype=complex)
        if b.jones is not None
        else np.array([1.0, 0.0, 0.0], dtype=complex)
    )
    effects = effects or NO_EFFECTS
    scale = (
        np.asarray(b.amplitude)[src]
        * np.sqrt(np.clip(s_b, 0.0, None))
        * effects.gain(rec, rows, layouts, slot)
    )
    f = scale[:, None] * np.einsum("nij,j->ni", prt_total, jones)
    c = _scalar_along(f)
    safe = np.where(np.abs(c) > 1e-300, c, 1.0)
    bundle = b.evolve(
        position=np.asarray(rec.position)[rows, slot],
        direction=k_b,
        opl=np.asarray(b.opl)[src]
        + np.asarray(rec.opl)[rows, slot]
        + effects.opl(rec, rows, layouts, slot, float(b.wavelength_um)),
        amplitude=c,
        source_xy=np.asarray(b.source_xy)[src],
        alive=np.abs(c) > 0,
        prt=(prt_total * (scale / safe)[:, None, None]).astype(complex),
        source_frame=frame,
        index=_segment_index(rec, rows, slot, slot + 1) if fields_wanted else b.index,
        source_index=_segment_index(rec, rows, 0, 1) if first else b.source_index,
        source_cos=(np.asarray(b.source_cos)[src] if np.ndim(b.source_cos) > 0 else b.source_cos),
    )
    if not fields_wanted:
        if keep_all:
            bundle = _full(b, bundle, src)
        return [bundle]
    try:
        return rays_to_fields(bundle)  # one field per sheet of a folded ray map (#135)
    except FieldError as e:
        raise ExecutionError("exec.field", f"{run}: {e}") from e


def _full(b: RayBundle, part: RayBundle, src: Any) -> RayBundle:
    """`part` (the rays `src` of `b` that came through) on all rays of `b`, the others dead."""
    n = b.size

    def spread(values: Any, fill: Any) -> Any:
        full = np.array(fill, copy=True)
        full[src] = values
        return full

    prt_fill = (
        np.asarray(b.prt) if b.prt is not None else np.tile(np.eye(3, dtype=complex), (n, 1, 1))
    )
    return part.evolve(
        position=spread(part.position, b.position),
        direction=spread(part.direction, b.direction),
        opl=spread(part.opl, b.opl),
        amplitude=spread(part.amplitude, np.zeros(n, dtype=complex)),
        source_xy=np.asarray(b.source_xy),
        alive=spread(part.alive, np.zeros(n, dtype=bool)),
        prt=spread(part.prt, prt_fill.astype(complex)),
        source_cos=(
            spread(part.source_cos, b.source_cos)
            if np.ndim(part.source_cos) > 0
            else part.source_cos
        ),
    )


def _scalar_along(f: Any) -> Any:
    """Complex amplitude of field vectors f (N, 3) along their complex unit polarisation
    (`light.split_field`, R31): |a| = |f|, for linear polarisation the amplitude along the real
    direction as before R31."""
    a, _ = split_field(f)
    return a


def _input_representation(ctx: Context, node: Node) -> str:
    """The planned representation of the link into the detector (R without a plan)."""
    links = ctx.graph.links_to(node.id)
    if ctx.plan is None or not links:
        return "R"
    return ctx.plan.representations.get(link_key(links[0]), "R")


def _object_index(compiled: Any, wl: int) -> float:
    """Refractive index of object space (the system's ambient medium, the first of
    `compiled.media`) at wavelength `wl`; 1 without media."""
    media = list(getattr(compiled, "media", []) or [])
    if not media:
        return 1.0
    index = media[0].index
    return float(np.real(index[min(int(wl), len(index) - 1)]))


def _index_behind(compiled: Any, layout: Any, arriving: float, wl: int, kind: str) -> float:
    """Refractive index of the medium a ray goes on in behind a surface it arrived at through a
    medium of index `arriving`: the other side's medium (`medium_front`/`medium_back` of the
    surface), the same one after a reflection or without media."""
    media = list(getattr(compiled, "media", []) or [])
    if not media or layout is None or kind == "reflect":
        return arriving

    def index(i: int) -> float:
        values = media[int(i)].index
        return float(np.real(values[min(int(wl), len(values) - 1)]))

    front, back = index(layout.medium_front), index(layout.medium_back)
    return back if abs(arriving - front) <= abs(arriving - back) else front


def _start_opl(rec: Any, rows: Any, n: float) -> Any:
    """The optical path the start rays carry already (issue #69): Raytatouille starts every ray with
    OPL 0 on its start plane; for a field point at infinity the start rays are parallel and that
    plane is not their wavefront unless the field point is on the axis. The plane wave's own phase
    is n·d̂·(p − p_ref) with the start positions p, the common direction d̂ and the index n of object
    space (not estimated from the first segment: an ideal lens as first surface adds its phase
    there); without it ψ = k₀·OPL contradicts the rays' directions (∇ψ = k n d̂⊥) and a field (H)
    focuses wrongly. The reference p_ref = (0, 0, z̄₀) – the axis at the mean start height of all
    recorded rays – depends on the start rays only, not on which of them survive, so that every
    path (e.g. both arms of an interferometer) has the same phase reference; on the axis (d̂ = ẑ,
    start rays on one plane) the term vanishes. Rays that do not start parallel (a point source)
    keep 0."""
    start = np.asarray(rec.position)[:, 0]
    pos = start[rows]
    d = np.asarray(rec.direction)[rows, 0]
    if len(rows) == 0 or float(np.max(np.linalg.norm(d - d[0], axis=1))) > 1e-12:
        return np.zeros(len(rows))
    ref = np.array([0.0, 0.0, float(np.mean(start[:, 2]))])
    return np.asarray(n * ((pos - ref) @ d[0]))


def _segment_index(rec: Any, rows: Any, a: Any, b: Any) -> float:
    """Refractive index of the segment between slots a and b: ΔOPL / length (median)."""
    pos = np.asarray(rec.position)
    opl = np.asarray(rec.opl)
    length = np.linalg.norm(pos[rows, b] - pos[rows, a], axis=1)
    d_opl = opl[rows, b] - opl[rows, a]
    ok = np.isfinite(length) & np.isfinite(d_opl) & (length > 1e-9)
    return float(np.median(d_opl[ok] / length[ok])) if np.any(ok) else 1.0


def _carried_frame(
    frame: Any,
    direction: Any,
    rows: Any,
    pupil: Any,
    idx: Any,
    port: int,
    rec: Any,
    layouts: list[Any],
) -> Any:
    """The source axes carried along the central ray up to the port slot: reflected at an event
    whose direction changes side of the surface axis, else turned by the smallest rotation."""
    centre = rows[int(np.argmin(np.linalg.norm(np.asarray(pupil)[idx[rows]], axis=1)))]
    f = np.asarray(frame, dtype=float)
    surfaces = list(rec.event_surfaces)
    for j in range(port):
        a, b = direction[centre, j], direction[centre, j + 1]
        if not (np.all(np.isfinite(a)) and np.all(np.isfinite(b))):
            continue
        sid = int(surfaces[j]) if j < len(surfaces) else -1
        axis = np.asarray(layouts[sid].rotation)[:, 2] if 0 <= sid < len(layouts) else None
        if axis is not None and float(a @ axis) * float(b @ axis) < 0:
            n = b - a
            n = n / np.linalg.norm(n)
            f = f - 2.0 * np.outer(f @ n, n)  # reflection
        else:
            f = f @ rotation_between(a, b).T
    return f


def _fields(
    rec: Any,
    pupil: Any,
    compiled: Any,
    layouts: list[Any],
    path: str,
    field: int,
    wl: int,
    apod: Any,
    source: str = "source",
    effects: Effects | None = None,
) -> list[FieldBundle]:
    """Fields right after the last surface before the detector, one per input polarisation;
    `source`: the source of their coherence groups (`_coherence_source`); `effects`: the
    thermoreflecting surfaces (#177) and the index paths of layered samples (#175 L2)."""
    idx = np.asarray(rec.ray_indices)
    reached = _passed(rec)
    if reached.sum() < 6 or rec.slots < 3:
        return []
    rows = np.flatnonzero(reached)
    port = rec.slots - 2  # state after the event before the detector
    direction = np.asarray(rec.direction)
    prt = np.asarray(rec.prt)[rows, port]
    k_out = direction[rows, port]
    k_in = direction[rows, 0]
    p_t = prt - np.einsum("ni,nj,njk->nik", k_out, k_out, prt)
    norm = 0.5 * np.sum(np.abs(p_t) ** 2, axis=(1, 2))
    weight = np.asarray(rec.weight)[rows, port]
    s = np.where(norm > 0, weight / np.where(norm > 0, norm, 1.0), 0.0)
    effects = effects or NO_EFFECTS
    gain = effects.gain(rec, rows, layouts, port)
    # two orthogonal input polarisations transverse to the start direction (unpolarised source)
    x, y = _input_polarisations(k_in.mean(axis=0))
    base = RayBundle(
        key=CoherenceKey(source, field, wl, 0),
        wavelength_um=float(compiled.wavelengths_um[wl]),
        position=np.asarray(rec.position)[rows, port],
        direction=k_out,
        opl=np.asarray(rec.opl)[rows, port]
        + _start_opl(rec, rows, _object_index(compiled, wl))
        + effects.opl(rec, rows, layouts, port, float(compiled.wavelengths_um[wl])),
        amplitude=(
            np.sqrt(np.clip(s / 2.0, 0.0, None)) * np.asarray(apod)[idx[rows]] * gain
        ).astype(complex),
        source_xy=np.asarray(pupil)[idx[rows]],
        alive=np.ones(len(rows), dtype=bool),
        path=(path,),
        prt=prt.astype(complex),
        source_frame=_carried_frame(
            np.stack([x, y]), direction, rows, pupil, idx, port, rec, layouts
        ),
        index=_segment_index(rec, rows, port, port + 1),
        source_index=_segment_index(rec, rows, 0, 1),
    )
    out = []
    for p, jones in enumerate((x, y)):
        bundle = base.evolve(key=CoherenceKey(source, field, wl, p), jones=jones.astype(complex))
        out += rays_to_fields(bundle)
    return out


# ---------------------------------------------------------------------- node-wise (R25)


def _nodewise(ctx: Context) -> bool:
    """Node-wise execution: asked for (shared["rtt_execution"] = "nodes"), or needed because a
    branch of the model is no path of the system; "paths" keeps whole paths (R15)."""
    mode = str(ctx.shared.get("rtt_execution", "auto"))
    if mode in ("nodes", "paths"):
        return mode == "nodes"
    system = ctx.shared.get("system")
    key = _skey(ctx, "system_path_names")
    names = ctx.shared.get(key)
    stamp = (id(system), _generated(ctx))
    if names is None or names[0] != stamp:
        names = (stamp, {str(p.get("name")) for p in _base_json(ctx).get("paths", [])})
        ctx.shared[key] = names
    return any(b not in names[1] for b in _paths(ctx))


def _base_id(node_id: str) -> str:
    return node_id.split("@")[0]


def _channel(events: list[Any]) -> str:
    """The channel of a run: the channels of its events (`importer.event_channel`)."""
    from rtt_fusion.graph.importer import event_channel

    return " ".join(c for c in (event_channel(e) for e in events) if c)


def _runs(
    ctx: Context,
) -> tuple[Any, list[Any], dict[Any, str], dict[tuple[str, int], str], dict[tuple[str, str], str]]:
    """The system compiled with one extra path per run (the events of one block in one system
    path, and every traversal a block holds), cached per offsets. Returns compiled, layouts, the
    runs by (block, in socket, out socket, channel), by (system path, position in it) and by
    (block, "<port in>><port out>|<channel>")."""
    import raytatouille as rt

    cache = ctx.shared.setdefault(_skey(ctx, "run_systems"), {})
    key = _variation(ctx)
    if key in cache:
        return cache[key]  # type: ignore[no-any-return]
    d = _system_json(ctx)
    by_key: dict[Any, str] = {}
    by_place: dict[tuple[str, int], str] = {}
    by_port: dict[tuple[str, str], str] = {}
    extra = []
    meta_paths = _paths(ctx)
    # the blocks of this system owning each surface (paths the model has no branch for are
    # grouped by them)
    mine = [
        n
        for n in ctx.graph.nodes.values()
        if n.type_id.startswith("rtt.") and "@" not in n.id and _mine(ctx, n)
    ]
    owner = {str(sid): n.id for n in mine for sid in n.params.get("surfaces", [])}
    for p in d.get("paths", []):
        name = str(p.get("name"))
        if name not in meta_paths:
            if not isinstance(p.get("events"), list):
                p["events"] = _auto_events(d)
            runs_of_path: list[tuple[str, list[Any]]] = []
            for e in p["events"]:
                block = owner.get(str(e["surface"]), "")
                if runs_of_path and runs_of_path[-1][0] == block:
                    runs_of_path[-1][1].append(e)
                else:
                    runs_of_path.append((block, [e]))
            for i, (block, events) in enumerate(runs_of_path):
                if not block:
                    continue
                run = f"{name}#{i}"
                extra.append({"name": run, "events": events})
                came = "source" if i == 0 else _base_id(runs_of_path[i - 1][0])
                goes = (
                    f"to_{_base_id(runs_of_path[i + 1][0])}" if i + 1 < len(runs_of_path) else None
                )
                by_key.setdefault((block, f"from_{came}", goes, _channel(events)), run)
            continue
        blocks = meta_paths[name]
        if not isinstance(p.get("events"), list):  # "auto": every surface in tree order,
            p["events"] = [  # mirrors reflect (a sequential path has no splitter)
                {"surface": str(sid)}
                | (
                    {"kind": "reflect"}
                    if ctx.graph.nodes[b].params.get("element_type") == "mirror"
                    else {}
                )
                for b in blocks
                for sid in ctx.graph.nodes[b].params.get("surfaces", [])
            ]
        groups = _events_of_blocks(ctx, name, d)
        for i, (block, events) in enumerate(zip(blocks, groups, strict=True)):
            if not events or not ctx.graph.nodes[block].type_id.startswith("rtt."):
                continue
            run = f"{name}#{i}"
            extra.append({"name": run, "events": events})
            came = "source" if i == 0 else _base_id(blocks[i - 1])
            goes = f"to_{_base_id(blocks[i + 1])}" if i + 1 < len(blocks) else None
            by_key.setdefault((_base_id(block), f"from_{came}", goes, _channel(events)), run)
            by_place[(name, i)] = run
    # the traversals the blocks hold themselves (S2: the workflow is the truth): a branch
    # through a block passes by its data, whatever path of the system there is
    for n in mine:
        for key, events in (n.params.get("runs") or {}).items():
            if not events:
                continue
            came, _, rest = str(key).partition(">")
            goes, _, channel = rest.partition("|")
            run = f"{n.id} {key}"
            extra.append({"name": run, "events": events})
            by_port[(n.id, str(key))] = run  # by the ports of the branch's step
            by_key.setdefault((n.id, f"from_{came}", f"to_{goes}" if goes else None, channel), run)
    # ghosts (R27): a step "ghost:s1,s2,…" reflects at the named surfaces of a section
    events_of: dict[str, Any] = {str(e["name"]): e["events"] for e in extra}
    for b in ctx.graph.meta.get("branches", []):
        if b["name"] not in meta_paths:
            continue  # a branch of another system
        steps = [s for s in b["steps"] if s[1] is not None]
        blocks = meta_paths.get(b["name"], [])
        for i, step in enumerate(steps):
            channel = str(step[3]) if len(step) > 3 else ""
            if not channel.startswith("ghost:") or i >= len(blocks):
                continue
            run = f"{b['name']}#{i}"
            extra.append(
                {"name": run, "events": _ghost_events(by_key, events_of, step, channel, blocks[i])}
            )
            by_place[(b["name"], i)] = run
    d["paths"] = [*d.get("paths", []), *extra]
    compiled = _compile(
        rt.System.from_json(json.dumps(d)), ctx.shared.get("materials", rt.MaterialLibrary())
    )
    cache[key] = (compiled, list(rt.layout.surfaces(compiled)), by_key, by_place, by_port)
    return cache[key]  # type: ignore[no-any-return]


def _auto_events(d: dict[str, Any]) -> list[Any]:
    """The events of an "auto" path: every surface in tree order, mirrors reflecting."""
    out: list[Any] = []

    def visit(node: dict[str, Any]) -> None:
        for s in node.get("surfaces", []):
            if isinstance(s, dict):
                event = {"surface": str(s.get("id"))}
                if node.get("type") == "mirror":
                    event["kind"] = "reflect"
                out.append(event)
        for c in node.get("children", []):
            if isinstance(c, dict):
                visit(c)

    visit(d["root"])
    return out


def _ghost_events(
    by_key: dict[Any, str], events_of: dict[str, Any], step: list[Any], channel: str, block: str
) -> list[Any]:
    """Events of a ghost through a section: along the order of its surfaces as a path of the
    system passes it from the port the light comes in, reflected at each named surface in turn,
    the rest transmitted; it leaves through the port it came in after an odd number of
    reflections, through the other after an even one."""
    node, came = _base_id(block), str(step[1])
    forward = next(
        (events_of[r] for k, r in by_key.items() if k[0] == node and k[1] == f"from_{came}"),
        None,
    )
    if forward is None:  # only passed the other way: reverse that run
        back = next(
            (events_of[r] for k, r in by_key.items() if k[0] == node and k[2] == f"to_{came}"),
            None,
        )
        if back is None:
            raise ExecutionError("exec.branch", f"no path of the system passes {node}", node)
        forward = list(reversed(back))
    order = [str(e["surface"]) for e in forward]
    # a surface passed on the way keeps the kind of the forward traversal (refraction at a lens
    # surface, a straight pass through a thin element); "transmit" would not refract
    passing = {str(e["surface"]): {k: v for k, v in e.items() if k != "order"} for e in forward}
    events: list[Any] = []
    pos, direction = -1, 1
    for target in [s for s in channel[6:].split(",") if s]:
        k = pos + direction
        while 0 <= k < len(order) and order[k] != target:
            events.append(dict(passing[order[k]]))
            k += direction
        if not 0 <= k < len(order):
            raise ExecutionError(
                "exec.branch", f"ghost {channel!r}: {target} not ahead of the light in {node}", node
            )
        events.append({"surface": target, "kind": "reflect"})
        pos, direction = k, -direction
    k = pos + direction
    while 0 <= k < len(order):
        events.append(dict(passing[order[k]]))
        k += direction
    return events


def _branch_steps(ctx: Context, name: str) -> list[Any]:
    """The steps of a branch after its source ([node, port in, port out, channel?])."""
    for b in ctx.graph.meta.get("branches", []):
        if b.get("name") == name:
            return [s for s in b["steps"] if s[1] is not None]
    return []


def _run_of(ctx: Context, node: Node, b: RayBundle, out_socket: str | None) -> tuple[str, int]:
    """The run a bundle takes at this block: the next visit of the block in its branch."""
    assert b.branch is not None
    name, last = b.branch
    blocks = ctx.graph.meta["paths"][name]
    i = next((k for k in range(last + 1, len(blocks)) if blocks[k] == node.id), -1)
    if i < 0:
        raise ExecutionError("exec.branch", f"branch {name!r} does not pass {node.id}", node.id)
    goes = f"to_{_base_id(blocks[i + 1])}" if i + 1 < len(blocks) else None
    if goes != out_socket:
        return "", i  # light of this branch leaves through another socket
    return _run_at(ctx, name, i), i


def _run_at(ctx: Context, name: str, i: int) -> str:
    """The run of the i-th block of a branch (`graph.meta["paths"][name][i]`)."""
    blocks = ctx.graph.meta["paths"][name]
    _, _, by_key, by_place, by_port = _runs(ctx)
    if (name, i) in by_place:
        return by_place[(name, i)]
    steps_here = _branch_steps(ctx, name)
    if i < len(steps_here):  # the traversal the block holds for the step's ports (S2, S4)
        s = steps_here[i]
        key = f"{s[1]}>{s[2] or ''}|{s[3] if len(s) > 3 else ''}"
        if (_base_id(blocks[i]), key) in by_port:
            return by_port[(_base_id(blocks[i]), key)]
    came = "source" if i == 0 else _base_id(blocks[i - 1])
    goes = f"to_{_base_id(blocks[i + 1])}" if i + 1 < len(blocks) else None
    steps = _branch_steps(ctx, name)
    channel = str(steps[i][3]) if i < len(steps) and len(steps[i]) > 3 else ""
    run = by_key.get((_base_id(blocks[i]), f"from_{came}", goes, channel))
    if run is None:
        raise ExecutionError(
            "exec.branch",
            f"branch {name!r}: no path of the system passes {blocks[i]} from {came} to "
            f"{goes or 'the detector'}",
            blocks[i],
        )
    return run


def _medium_after(ctx: Context, b: RayBundle, name: str, i: int) -> float:
    """Refractive index behind the last surface of the i-th block of a branch: of the first
    segment of the next block's run (fields H on the link need it, as along a whole path)."""
    import raytatouille as rt

    blocks = ctx.graph.meta["paths"][name]
    if i + 1 >= len(blocks) or not ctx.graph.nodes[blocks[i + 1]].type_id.startswith("rtt."):
        return b.index
    compiled, _, _, _, _ = _runs(ctx)
    alive = np.flatnonzero(np.asarray(b.alive))
    if alive.size < 3:
        return b.index
    rays = rt.trace.RayBatch(int(alive.size))
    for k, axis in enumerate("xyz"):
        np.asarray(getattr(rays, f"pos_{axis}"))[:] = np.asarray(b.position)[alive, k]
        np.asarray(getattr(rays, f"dir_{axis}"))[:] = np.asarray(b.direction)[alive, k]
    np.asarray(rays.field)[:] = b.key.field_index
    np.asarray(rays.wl)[:] = b.key.wavelength_index
    _, rec = rt.trace.trace(
        compiled,
        rays,
        path=_run_at(ctx, name, i + 1),
        record_path=True,
        max_recorded_rays=max(rays.size, 1),
    )
    rows = np.flatnonzero(np.asarray(rec.count) >= 2)
    return _segment_index(rec, rows, 0, 1) if rows.size else b.index


def _place_foreign(ctx: Context) -> None:
    """A block that replaced a Raytatouille block (a grating as the sample) sits where the
    replaced surface was – as in R19b – unless its parameter `keep_pose` is set."""
    import raytatouille as rt

    d = _system_json(ctx)
    compiled = _compiled(ctx)
    by_id = {L.id: L for L in rt.layout.surfaces(compiled)}
    for name, blocks in _paths(ctx).items():
        foreign = [
            k
            for k, b in enumerate(blocks)
            if b in ctx.graph.nodes and not ctx.graph.nodes[b].type_id.startswith("rtt.")
        ]
        if not foreign or not any(p.get("name") == name for p in d.get("paths", [])):
            continue
        groups = _events_of_blocks(ctx, name, d)
        for k in foreign:
            n = ctx.graph.nodes[blocks[k]]
            L = by_id.get(str(groups[k][0]["surface"])) if groups[k] else None
            if L is None or n.params.get("keep_pose"):
                continue
            rot = np.asarray(L.rotation)
            n.params["point"] = [float(v) for v in np.asarray(L.translation)]
            n.params["normal"] = [float(v) for v in rot[:, 2]]


def _aim_path(ctx: Context, first_block: str) -> str | None:
    """A path of the system that starts in `first_block` (rays are aimed along it)."""
    surfaces = {str(s) for s in ctx.graph.nodes[first_block].params.get("surfaces", [])}
    paths = _system_json(ctx).get("paths", [])
    for p in paths:
        events = p.get("events")
        if isinstance(events, list) and events and str(events[0]["surface"]) in surfaces:
            return str(p.get("name"))
    return str(paths[0].get("name")) if len(paths) == 1 else None


@_of_its_system
def _source_nodes(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> Any:
    """Start bundles of every branch leaving through `socket`: two input polarisations
    (unpolarised source) per field point and wavelength, aimed along a system path. Places the
    replaced blocks first (they are evaluated after the source)."""
    import raytatouille as rt

    if not _nodewise(ctx):
        return []
    if _fibre(ctx) is not None:
        raise ExecutionError(
            "exec.param", "a fibre source computes along whole paths only (not node-wise)", node.id
        )
    _place_foreign(ctx)
    compiled = _compiled(ctx)
    system_paths = [str(p.get("name")) for p in _system_json(ctx).get("paths", [])]
    muted = {n.id for n in ctx.graph.nodes.values() if n.muted}
    rings = int(ctx.shared.get("rings", 30))
    waist = _waist(ctx)
    weights = _group_weights(ctx, compiled)
    out: list[RayBundle] = []
    for name, blocks in _paths(ctx).items():
        if not blocks or socket != f"to_{_base_id(blocks[0])}":
            continue
        if muted & set(blocks):
            ctx.log.append(f"{node.id}: branch {name} left out (muted block on it)")
            continue
        aim = name if name in system_paths else _aim_path(ctx, blocks[0])
        if aim is None:
            raise ExecutionError(
                "exec.aiming", f"branch {name!r}: no system path starts like it", node.id
            )
        for field in range(compiled.field_count):
            for wl in range(len(compiled.wavelengths_um)):
                if weights[field, wl] <= 0:
                    continue  # weight 0: the group is not started
                rays = _start_rays(ctx, compiled, aim, rings, field, wl)
                pupil = np.stack([np.asarray(rays.pupil_x), np.asarray(rays.pupil_y)], -1).copy()
                apod = (
                    np.exp(-np.sum(pupil * pupil, axis=1) / waist**2)
                    if waist > 0
                    else np.ones(len(pupil))
                )
                apod = _weighted(apod, float(weights[field, wl]))
                position = np.stack(
                    [np.asarray(rays.pos_x), np.asarray(rays.pos_y), np.asarray(rays.pos_z)], -1
                ).copy()
                direction = np.stack(
                    [np.asarray(rays.dir_x), np.asarray(rays.dir_y), np.asarray(rays.dir_z)], -1
                ).copy()
                # the start rays' own optical path (#69), with the index of the first segment; the
                # trace moves the rays along, so it comes after their start is copied
                _, rec0 = rt.trace.trace(
                    compiled, rays, path=aim, record_path=True, max_recorded_rays=max(rays.size, 1)
                )
                start_opl = np.zeros(len(pupil))
                n_obj = _object_index(compiled, wl)
                start_opl[np.asarray(rec0.ray_indices)] = _start_opl(
                    rec0, np.arange(len(np.asarray(rec0.ray_indices))), n_obj
                )
                x, y = _input_polarisations(direction.mean(axis=0))
                n = len(pupil)
                base = RayBundle(
                    key=CoherenceKey(_coherence_source(ctx), field, wl, 0),
                    wavelength_um=float(compiled.wavelengths_um[wl]),
                    position=position,
                    direction=direction,
                    opl=start_opl,
                    index=n_obj,
                    source_index=n_obj,
                    amplitude=(np.sqrt(0.5) * apod).astype(complex),
                    source_xy=pupil,
                    alive=np.ones(n, dtype=bool),
                    path=(name,),
                    prt=np.tile(np.eye(3, dtype=complex), (n, 1, 1)),
                    source_frame=np.stack([x, y]),
                    branch=(name, -1),
                )
                if ray_paths.active():  # drawn from here: the start points of the branch
                    ray_paths.note(replace(base, path=()), position[:, None, :], np.arange(n), name)
                for p, jones in enumerate((x, y)):
                    out.append(
                        base.evolve(
                            key=CoherenceKey(_coherence_source(ctx), field, wl, p),
                            jones=jones.astype(complex),
                        )
                    )
    return out


@_of_its_system
def _block_nodes(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> Any:
    """A Raytatouille block passes each arriving bundle along its run in the bundle's branch."""
    if not _nodewise(ctx):
        return []
    compiled, layouts, _, _, _ = _runs(ctx)
    effects = _effects(ctx)
    out: list[Any] = []
    for name, bundles in inputs.items():
        if name in SURFACE_INPUTS:
            continue  # data on the surface (#173, #177), not light
        for b in bundles or []:
            if not isinstance(b, RayBundle) or b.branch is None:
                raise ExecutionError(
                    "exec.branch", "node-wise execution needs rays that know their branch", node.id
                )
            run, i = _run_of(ctx, node, b, socket)
            if not run:
                continue
            fields_next = ctx.plan is not None and any(
                ctx.plan.representations.get(link_key(lk)) in ("H", "S")
                for lk in ctx.graph.links_from(node.id, socket)
            )
            for traced in _trace_run(
                compiled,
                layouts,
                run,
                b,
                b.key.wavelength_index,
                b.key.field_index,
                False,
                first=b.branch[1] < 0,
                keep_all=True,
                owner=node.id,
                effects=effects,
            ):
                traced = traced.evolve(branch=(b.branch[0], i), path=(*b.path, node.id))
                if fields_next:
                    traced = traced.evolve(index=_medium_after(ctx, traced, b.branch[0], i))
                out.append(traced)
    return out


def _detector_nodes(ctx: Context, node: Node, inputs: dict[str, Any]) -> Any:
    """Node-wise detector: traces the arriving bundles onto its surface (R) or turns them into
    fields after the last surface and propagates them (H); spectra (S, converted on the link)
    are summed on the pixels."""
    compiled, layouts, _, _, _ = _runs(ctx)
    effects = _effects(ctx)
    planned = _input_representation(ctx, node)
    fields_wanted = planned in ("H", "S")
    if not fields_wanted and any(
        isinstance(b, FieldBundle) for arriving in inputs.values() for b in arriving or []
    ):
        # fields arrive although no plan says H (a provider without the engine's plan, #137, or
        # a field a block made on an R link): they are the light – the rays go into fields too
        fields_wanted = True
        _record_used(ctx, node, "H", "fields arrive at the detector")
    if not fields_wanted and _auto_fields(ctx, node):
        # every arriving bundle of one wavelength is judged: one that misses the detector (a
        # diffraction order beside the optics, a field point at a steep angle) gives no field,
        # one that focuses beside the window no focus near it (#135, case 3: the head shifted,
        # the first order to arrive focused millimetres off and the camera fell back to rays
        # where the ±1 orders focus); a bundle focusing near the detector decides for fields
        arriving_rays = [
            b
            for arriving in inputs.values()
            for b in arriving or []
            if isinstance(b, RayBundle) and b.branch is not None
        ]
        first = arriving_rays[0].key if arriving_rays else None
        probe: list[FieldBundle] = []
        for b in arriving_rays:
            assert b.branch is not None and first is not None
            if b.key.wavelength_index != first.wavelength_index:
                continue
            run, _ = _run_of(ctx, node, b, None)
            probe += _trace_run(
                compiled,
                layouts,
                run,
                b,
                b.key.wavelength_index,
                b.key.field_index,
                True,
                first=b.branch[1] < 0,
                keep_all=True,
                effects=effects,
            )
        fields_wanted = _near_focus(ctx, node, compiled, probe)
    bundles: list[RayBundle] = []
    fields: list[FieldBundle] = []
    spectra: list[SpectrumBundle] = []
    for arriving in inputs.values():
        for b in arriving or []:
            if isinstance(b, FieldBundle):  # turned into a field on the link (plan: H)
                fields.append(b)
                continue
            if isinstance(b, SpectrumBundle):  # turned into a spectrum on the link (plan: S)
                spectra.append(b)
                continue
            if not isinstance(b, RayBundle) or b.branch is None:
                continue
            run, _ = _run_of(ctx, node, b, None)
            traced = _trace_run(
                compiled,
                layouts,
                run,
                b,
                b.key.wavelength_index,
                b.key.field_index,
                fields_wanted,
                first=b.branch[1] < 0,
                keep_all=True,
                owner=node.id,
                effects=effects,
            )
            if fields_wanted:
                fields += traced
            else:
                bundles += traced
    return _image(ctx, node, compiled, bundles, fields, fields_wanted, 0.3, spectra, planned == "S")


EVALUATORS: dict[str, Evaluator] = {
    "rtt.source": _source_nodes,
    "rtt.section": _block_nodes,
    "rtt.splitter": _block_nodes,
    "rtt.mirror": _block_nodes,
    "rtt.detector": detector,
    # S4: new Raytatouille elements from the library
    "rtt.part.mirror": _block_nodes,
    "rtt.part.lens": _block_nodes,
    "rtt.part.stop": _block_nodes,
    "rtt.part.splitter": _block_nodes,
    "rtt.part.detector": detector,
}
# node-wise, light on an H link into the detector arrives as fields (R25), on an S link as
# plane-wave spectra (R30b); along whole paths the detector makes them itself
detector.representations = frozenset("RHS")  # type: ignore[attr-defined]


def foreign_blocks(ctx: Context, node: Node) -> list[str]:
    """The blocks of other types a detector evaluates itself (R19b: a grating as the sample on one
    of its paths, through `ctx.evaluators`). A provider of the `rtt.*` blocks alone cannot do
    that; the engine then computes the detector in its own process (CAD ADR 0010)."""
    with _in_system(ctx, node):
        if _nodewise(ctx):  # node-wise the executor evaluates every block itself
            return []
        paths = _paths(ctx)
    muted = {n.id for n in ctx.graph.nodes.values() if n.muted}
    out: list[str] = []
    for blocks in paths.values():
        if not blocks or blocks[-1] != node.id or muted & set(blocks):
            continue
        out += [
            b
            for b in blocks
            if b in ctx.graph.nodes
            and not ctx.graph.nodes[b].type_id.startswith("rtt.")
            and b not in out
        ]
    return out


detector.calls = foreign_blocks  # type: ignore[attr-defined]
