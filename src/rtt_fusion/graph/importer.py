"""Working graph from the explicit paths of a Raytatouille system (concept section 8.3).

Blocks: mirrors, detectors, stops and beam splitters are blocks of their own wherever they sit in
the model tree (a sample mirror inside an objective assembly stays exchangeable); the other
elements of a top-level node form sections – an objective becomes one block. A path is a
sequence of events at surfaces; consecutive events in the same
block form one *traversal*. Each traversal gets an input socket named after the block the light
comes from (`from_<block>`) and an output socket named after the next block (`to_<block>`), so the
same connection in several paths is one link, branches appear where one input feeds two outputs
(beam splitter: split) and merges where two inputs feed one output (combine).

Since R24 the import builds the model (`topology.Model`): the pair `from_X`/`to_X` of a block is
its port X (named after the neighbour; port frames follow with the poses), each pair of neighbours
one connection, and each path of the system a named branch – its runs are the steps, diffraction
orders of its events the channels. `graph_from_raytatouille` unrolls it into the socket form,
which is the same graph as before R24 (W39).

Only the structure of the system is read (root tree, surface ids, paths); no compilation, no
geometry. Accepts the JSON text / dict of a `.rtt.json` file or a `raytatouille.System`.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

from rtt_fusion.graph.model import (
    Graph,
    Node,
    PortSpec,
    SocketKind,
    SocketSpec,
    data_out,
    light_in,
    light_out,
)
from rtt_fusion.graph.topology import Branch, Model, Step, unroll

# representations the links of a Raytatouille block may carry: rays, fields (rtt-field) and
# plane-wave spectra (R30b: the detector images them; the executor turns them into rays in front
# of the other blocks, which trace rays)
_SECTION_REPS = "RHS"


@dataclass
class _Block:
    id: str
    name: str
    location: str
    element_type: str
    surfaces: list[str]
    ins: list[str] = field(default_factory=list)
    outs: list[str] = field(default_factory=list)
    sides: dict[str, str] = field(default_factory=dict)
    through: dict[str, list[str]] = field(default_factory=dict)
    kinds: set[str] = field(default_factory=set)
    paths: set[str] = field(default_factory=set)


def _system_dict(system: Any) -> dict[str, Any]:
    if isinstance(system, dict):
        return system
    if (
        isinstance(system, str | Path)
        and Path(str(system)).suffix == ".json"
        and Path(str(system)).exists()
    ):
        return dict(json.loads(Path(str(system)).read_text(encoding="utf-8")))
    if isinstance(system, str):
        return dict(json.loads(system))
    if hasattr(system, "to_json"):  # raytatouille.System
        return dict(json.loads(system.to_json()))
    raise TypeError("system: a dict, JSON text, a .rtt.json path or a raytatouille.System")


# element types that always form a block of their own (a sample mirror inside an objective
# assembly stays exchangeable; detectors end paths; splitters branch and combine)
_OWN_BLOCK = frozenset({"mirror", "detector", "beam_splitter"})
# a stop is a block of its own only directly below the root (an illumination stop); the aperture
# stop inside an objective assembly belongs to the objective's section


def _units(node: dict[str, Any], location: str) -> list[tuple[str, str, str, list[str]]]:
    """Elements with surfaces below a node, in tree order: (name, location, type, surfaces)."""
    own = [str(s["id"]) for s in node.get("surfaces", []) if "id" in s]
    out = [(str(node.get("name", "")), location, str(node.get("type", "")), own)] if own else []
    for j, child in enumerate(node.get("children", [])):
        out += _units(child, f"{location}/children/{j}")
    return out


def _safe_id(name: str, taken: set[str]) -> str:
    stem = re.sub(r"[^A-Za-z0-9_]+", "_", name).strip("_") or "block"
    candidate, k = stem, 2
    while candidate in taken:
        candidate, k = f"{stem}_{k}", k + 1
    taken.add(candidate)
    return candidate


#: event kinds a block's ports tell apart (reflected light leaves by another port than
#: transmitted light); any other kind (ordinary/extraordinary in a crystal) is a channel
_PORT_KINDS = frozenset({"", "transmit", "reflect"})


def event_channel(ev: dict[str, Any]) -> str:
    """The channel an event selects: a diffraction order ("S:m1") or a kind the ports do not
    tell apart ("P.S1:extraordinary"); "" for the plain way."""
    sid = str(ev.get("surface", ""))
    parts = []
    if "order" in ev:
        parts.append(f"{sid}:m{ev['order']}")
    if str(ev.get("kind", "")) not in _PORT_KINDS:
        parts.append(f"{sid}:{ev['kind']}")
    return " ".join(parts)


def model_from_raytatouille(system: Any) -> Model:
    """The model of a Raytatouille system (see the module docstring): blocks with ports named
    after their neighbours, one connection per pair of neighbours, the system's paths as named
    branches."""
    d = _system_dict(system)
    root = d.get("root", {})
    blocks: list[_Block] = []
    owner: dict[str, tuple[_Block, int]] = {}  # surface id -> (block, index within the block)
    taken: set[str] = {"source"}

    def new_block(name: str, location: str, element_type: str, surfaces: list[str]) -> None:
        b = _Block(_safe_id(name, taken), name, location, element_type, surfaces)
        blocks.append(b)
        for k, sid in enumerate(surfaces):
            owner[sid] = (b, k)

    # surfaces at which some path reflects: their elements (beam splitters modelled as thin
    # elements, mirrors) are blocks of their own
    reflecting = {
        str(ev.get("surface", ""))
        for path in d.get("paths", [])
        if isinstance(path.get("events"), list)
        for ev in path["events"]
        if ev.get("kind") == "reflect"
    }

    def own_block(unit: tuple[str, str, str, list[str]]) -> bool:
        return unit[2] in _OWN_BLOCK or any(sid in reflecting for sid in unit[3])

    for i, child in enumerate(root.get("children", [])):
        location = f"/root/children/{i}"
        units = _units(child, location)  # elements with surfaces, in tree order
        if not units:
            continue
        top_name = str(child.get("name") or f"block {i}")
        # special elements are blocks of their own; consecutive ordinary ones form sections
        groups: list[list[tuple[str, str, str, list[str]]]] = []
        for unit in units:
            if own_block(unit):
                groups.append([unit])
            elif groups and not own_block(groups[-1][0]):
                groups[-1].append(unit)
            else:
                groups.append([unit])
        ordinary = [u for u in units if not own_block(u)]
        has_detector = any(u[2] == "detector" for u in units)
        for grp in groups:
            surfaces = [sid for u in grp for sid in u[3]]
            if len(grp) == 1 and (own_block(grp[0]) or len(units) == 1):
                name, loc, etype = grp[0][0] or top_name, grp[0][1], grp[0][2]
            elif len(grp) == len(ordinary) and not has_detector:
                name, loc, etype = top_name, location, "section"
            else:
                name, loc, etype = f"{top_name}: {grp[0][0]} … {grp[-1][0]}", grp[0][1], "section"
            new_block(name, loc, etype, surfaces)
    tree_order = [sid for b in blocks for sid in b.surfaces]

    source_outs: list[str] = []
    links: list[tuple[tuple[str, str], tuple[str, str]]] = []
    path_runs: dict[str, list[tuple[str, str]]] = {}
    path_events: dict[str, list[list[Any]]] = {}  # the events of each run (Nachtrag 1)
    auto_events: dict[str, list[list[Any]]] = {}  # of "auto" paths
    order: list[str] = []  # first appearance of blocks, for the layout

    for p_index, path in enumerate(d.get("paths", [])):
        pname = str(path.get("name", f"path {p_index}"))
        events = path.get("events", "auto")
        if events == "auto" or not isinstance(events, list):
            events = [{"surface": sid} for sid in tree_order]
        # runs of consecutive events in the same block
        runs: list[tuple[_Block, list[int], list[str]]] = []
        run_orders: list[list[str]] = []  # the channels (diffraction orders) of each run
        run_events: list[list[Any]] = []
        for ev in events:
            sid = str(ev.get("surface", ""))
            if sid not in owner:
                raise ValueError(f"path {pname!r}: unknown surface {sid!r}")
            b, k = owner[sid]
            channel = event_channel(ev)
            if runs and runs[-1][0] is b:
                runs[-1][1].append(k)
                runs[-1][2].append(str(ev.get("kind", "")))
                run_events[-1].append(ev)
                if channel:
                    run_orders[-1].append(channel)
            else:
                runs.append((b, [k], [str(ev.get("kind", ""))]))
                run_events.append([ev])
                run_orders.append([channel] if channel else [])
        if isinstance(path.get("events"), list):
            path_events[pname] = run_events
        else:  # "auto": the events as Raytatouille takes them (mirrors reflect), kept for other
            # branches over the same blocks (the path itself is written back as "auto")
            mirrors = {sid for b in blocks if b.element_type == "mirror" for sid in b.surfaces}
            auto_events[pname] = [
                [{**e, "kind": "reflect"} if e["surface"] in mirrors else e for e in run]
                for run in run_events
            ]
        path_runs[pname] = [(r[0].id, " ".join(o)) for r, o in zip(runs, run_orders, strict=True)]
        prev = "source"
        for j, (b, idx, kinds) in enumerate(runs):
            if b.id not in order:
                order.append(b.id)
            in_name = f"from_{prev}"
            if in_name not in b.ins:
                b.ins.append(in_name)
            b.paths.add(pname)
            b.kinds.update(k for k in kinds if k)
            forward = len(idx) < 2 or idx[-1] >= idx[0]
            b.sides.setdefault(in_name, "" if len(idx) < 2 else ("front" if forward else "back"))
            src = ("source", f"to_{b.id}") if prev == "source" else (prev, f"to_{b.id}")
            if prev == "source" and src[1] not in source_outs:
                source_outs.append(src[1])
            if (src, (b.id, in_name)) not in links:
                links.append((src, (b.id, in_name)))
            if j + 1 < len(runs):
                nxt = runs[j + 1][0]
                out_name = f"to_{nxt.id}"
                if out_name not in b.outs:
                    b.outs.append(out_name)
                b.sides.setdefault(
                    out_name, "" if len(idx) < 2 else ("back" if forward else "front")
                )
                deps = b.through.setdefault(out_name, [])
                if in_name not in deps:
                    deps.append(in_name)
            prev = b.id

    m = Model(
        meta={
            "imported_from": "raytatouille",
            "system": str(d.get("name", "")),
            "raytatouille_paths": list(path_runs),
            # the traversals the system's paths make (block, port in, port out, channel): the
            # Raytatouille backend can pass a branch through these node-wise (R25)
            "raytatouille_runs": sorted(
                {
                    (
                        bid,
                        "source" if j == 0 else runs[j - 1][0],
                        runs[j + 1][0] if j + 1 < len(runs) else "",
                        channel,
                    )
                    for runs in path_runs.values()
                    for j, (bid, channel) in enumerate(runs)
                }
            ),
        }
    )
    m.meta["raytatouille_runs"] = [list(r) for r in m.meta["raytatouille_runs"]]
    m.add(
        Node(
            "source",
            "rtt.source",
            "Source",
            sockets=tuple(light_out(s, "RHGSP", label=s[3:]) for s in source_outs),
            position=(0.0, 0.0),
        )
    )
    for b in blocks:
        if not b.ins:
            continue  # not on any path
        merges = any(len(v) > 1 for v in b.through.values())
        splits = any(sum(1 for v in b.through.values() if i in v) > 1 for i in b.ins)
        if b.element_type == "detector":
            type_id = "rtt.detector"
        elif splits or merges:
            type_id = "rtt.splitter"
        elif b.element_type == "mirror" and len(b.surfaces) == 1:
            type_id = "rtt.mirror"
        else:
            type_id = "rtt.section"
        sockets: tuple[SocketSpec, ...] = tuple(
            light_in(n, _SECTION_REPS, b.sides.get(n, ""), n[5:]) for n in b.ins
        ) + tuple(light_out(n, _SECTION_REPS, b.sides.get(n, ""), n[3:]) for n in b.outs)
        if type_id == "rtt.detector":
            sockets += (data_out("image", "result", "image"),)
        # ports named after the neighbours, with both channels (a ghost may go back, R27)
        neighbours = list(dict.fromkeys([n[5:] for n in b.ins] + [n[3:] for n in b.outs]))
        ports = (
            tuple(
                PortSpec(
                    x, f"from_{x}", f"to_{x}", b.sides.get(f"from_{x}", b.sides.get(f"to_{x}", ""))
                )
                for x in neighbours
            )
            if type_id in ("rtt.section", "rtt.splitter")
            else ()
        )
        column = order.index(b.id) + 1
        m.add(
            Node(
                b.id,
                type_id,
                b.name,
                params={
                    "location": b.location,
                    "element_type": b.element_type,
                    "surfaces": b.surfaces,
                    "paths": sorted(b.paths),
                },
                position=(220.0 * column, 0.0),
                sockets=sockets,
                through=tuple((o, tuple(ins)) for o, ins in b.through.items()),
                ports=ports,
            )
        )
    # one connection per pair of neighbours: the ports are named after the neighbour
    # (sockets from_X / to_X); their frames follow with the poses (R26)
    _keep_system_data(m, d, blocks, path_runs, path_events, auto_events)
    for src, dst in links:
        a, b_end = (src[0], src[1][3:]), (dst[0], dst[1][5:])
        if not any({c.a, c.b} == {a, b_end} for c in m.connections):
            m.connect(a, b_end)
    # the system's paths are the branches of the model (content of the model, ADR P6)
    for pname, runs_of_path in path_runs.items():
        steps = [Step("source", None, runs_of_path[0][0])]
        for j, (bid, channel) in enumerate(runs_of_path):
            came = "source" if j == 0 else runs_of_path[j - 1][0]
            goes = runs_of_path[j + 1][0] if j + 1 < len(runs_of_path) else None
            steps.append(Step(bid, came, goes, channel))
        m.branches.append(Branch(pname, tuple(steps)))
    return m


def _keep_system_data(
    m: Model,
    d: dict[str, Any],
    blocks: list[_Block],
    path_runs: dict[str, list[tuple[str, str]]],
    path_events: dict[str, list[list[Any]]],
    auto_events: dict[str, list[list[Any]]],
) -> None:
    """All data of the system in the model (ADR, Nachtrag 1): each node of the model tree in the
    block that owns it (all its surfaces are the block's) as `rtt` {location: node}, the events
    of each traversal in the block as `runs` {"<from>><to>|<channel>": events}; the rest of the
    tree (assemblies split over blocks, elements on no path) and the system's settings in the
    source (`rtt_tree`, `rtt_system`), the order and the other keys of the paths (`rtt_paths`)."""
    entries: dict[str, dict[str, Any]] = {}
    below: dict[str, set[str]] = {}

    def walk(node: dict[str, Any], location: str) -> set[str]:
        surfaces = _tree_entry(node, location, entries)
        for j, child in enumerate(node.get("children", [])):
            if isinstance(child, dict):
                surfaces |= walk(child, f"{location}/children/{j}")
        below[location] = surfaces
        return surfaces

    walk(d.get("root", {}), "/root")
    live = {b.id: set(b.surfaces) for b in blocks if b.id in m.nodes}
    unowned: dict[str, dict[str, Any]] = {}
    owned: dict[str, dict[str, dict[str, Any]]] = {bid: {} for bid in live}
    for location, entry in entries.items():
        surfaces = below[location]
        owner = next((bid for bid, own in live.items() if surfaces and surfaces <= own), None)
        if owner is None:
            unowned[location] = entry
        else:
            owned[owner][location] = entry
    for bid, data in owned.items():
        m.nodes[bid].params["rtt"] = data
    # explicit paths first; the events of "auto" paths only where no explicit path passes
    for auto, by_path in ((False, path_events), (True, auto_events)):
        for pname, path_runs_events in by_path.items():
            runs = path_runs[pname]
            for j, ((bid, channel), events) in enumerate(zip(runs, path_runs_events, strict=True)):
                came = "source" if j == 0 else runs[j - 1][0]
                goes = runs[j + 1][0] if j + 1 < len(runs) else ""
                key = f"{came}>{goes}|{channel}"
                stored = m.nodes[bid].params.setdefault("runs", {})
                if auto:
                    stored.setdefault(key, json.loads(json.dumps(events)))
                    continue
                if stored.get(key, events) != events:
                    raise ValueError(f"block {bid}: two different traversals {key}")
                stored[key] = json.loads(json.dumps(events))
    source = m.nodes["source"].params
    source["rtt_system"] = json.loads(
        json.dumps({k: v for k, v in d.items() if k not in ("root", "paths")})
    )
    source["rtt_tree"] = unowned
    source["rtt_paths"] = [
        {
            **{k: v for k, v in p.items() if k != "events"},
            "auto": not isinstance(p.get("events", "auto"), list),
        }
        for p in d.get("paths", [])
    ]


def _tree_entry(node: dict[str, Any], location: str, out: dict[str, dict[str, Any]]) -> set[str]:
    entry = {k: v for k, v in node.items() if k != "children"}
    if "children" in node:
        entry["children"] = []
    out[location] = json.loads(json.dumps(entry))
    return {str(s["id"]) for s in node.get("surfaces", []) if isinstance(s, dict) and "id" in s}


#: parameter naming the Raytatouille system a block belongs to (#176): the id of the `rtt.source`
#: of a system imported with `add_raytatouille`; the blocks of the first system carry none
SOURCE_PARAM = "rtt_source"

_Branches = list[tuple[str, list[tuple[Any, Any, Any, Any]]]]


def add_raytatouille(model: Model, system: Any, prefix: str) -> Model:
    """Imports a further Raytatouille system into `model` (#176): a second light source with its
    own object, wavelengths, fields and paths – the heating laser of a dilatometer beside the
    camera's illumination. `model_from_raytatouille(system)` with every block id, port, socket,
    traversal (`runs`), branch and path name prefixed with `prefix` (e.g. "heat_"), every block
    (the source too) marked with `rtt_source` = the prefixed id of its source, merged into
    `model` (in place; returned). Elements both systems use (a dichroic cube, an objective)
    appear in both, as blocks of their own; a block belongs to one system and a detector images
    the light of its own source only. Light of different sources never interferes (its coherence
    groups carry the source's id). Raises ValueError if an id or a branch name exists."""
    if not prefix or not re.fullmatch(r"[A-Za-z0-9_]+", prefix):
        raise ValueError(f"prefix {prefix!r}: letters, digits and _ (e.g. 'heat_')")
    sub = model_from_raytatouille(system)
    ids = set(sub.nodes)

    def nid(x: str) -> str:
        return prefix + x if x in ids else x

    def sock(name: str) -> str:
        for head in ("from_", "to_"):
            if name.startswith(head) and name[len(head) :] in ids:
                return head + prefix + name[len(head) :]
        return name

    def run_key(key: str) -> str:
        traversal, bar, channel = key.partition("|")
        came, _, goes = traversal.partition(">")
        return f"{nid(came)}>{nid(goes) if goes else ''}{bar}{channel}"

    clash = sorted({nid(x) for x in ids} & set(model.nodes))
    if clash:
        raise ValueError(f"block ids exist already: {', '.join(clash)} (another prefix)")
    names = {prefix + b.name for b in sub.branches}
    clash = sorted(names & {b.name for b in model.branches})
    if clash:
        raise ValueError(f"branches exist already: {', '.join(clash)} (another prefix)")
    source = nid("source")
    below = max((n.position[1] for n in model.nodes.values()), default=-240.0) + 240.0
    for n in sub.nodes.values():
        params = dict(n.params)
        if "runs" in params:
            params["runs"] = {run_key(str(k)): v for k, v in params["runs"].items()}
        if "paths" in params:
            params["paths"] = [prefix + str(p) for p in params["paths"]]
        if "rtt_paths" in params:
            params["rtt_paths"] = [
                {**p, "name": prefix + str(p["name"])} for p in params["rtt_paths"]
            ]
        params[SOURCE_PARAM] = source
        model.add(
            Node(
                nid(n.id),
                n.type_id,
                n.name,
                params=params,
                position=(n.position[0], n.position[1] + below),
                muted=n.muted,
                sockets=tuple(
                    replace(s, name=sock(s.name), label=nid(s.label))
                    if s.kind is SocketKind.LIGHT
                    else s
                    for s in n.sockets
                ),
                through=tuple((sock(o), tuple(sock(i) for i in ins)) for o, ins in n.through),
                ports=tuple(
                    replace(
                        p,
                        name=nid(p.name),
                        in_socket=sock(p.in_socket),
                        out_socket=sock(p.out_socket),
                    )
                    for p in n.ports
                ),
            )
        )
    for c in sub.connections:
        model.connections.append(
            replace(c, a=(nid(c.a[0]), nid(c.a[1])), b=(nid(c.b[0]), nid(c.b[1])))
        )
    for b in sub.branches:
        model.branches.append(
            Branch(
                prefix + b.name,
                tuple(
                    Step(
                        nid(s.node),
                        None if s.port_in is None else nid(s.port_in),
                        None if s.port_out is None else nid(s.port_out),
                        s.channel,
                    )
                    for s in b.steps
                ),
            )
        )
    meta = model.meta
    meta.setdefault("imported_from", "raytatouille")
    meta["raytatouille_paths"] = [
        *meta.get("raytatouille_paths", []),
        *(prefix + str(p) for p in sub.meta.get("raytatouille_paths", [])),
    ]
    meta["raytatouille_runs"] = [
        *meta.get("raytatouille_runs", []),
        *(
            [nid(str(r[0])), nid(str(r[1])), nid(str(r[2])) if r[2] else "", r[3]]
            for r in sub.meta.get("raytatouille_runs", [])
        ),
    ]
    return model


def node_sources(nodes: list[Node], branches: _Branches) -> dict[str, str | None]:
    """The system each block belongs to (#176), by id: its `rtt_source`, else the marked source
    of the branches through it if they all come from one (a part of the library added to a second
    system), else None – the first system."""
    by_id = {n.id: n for n in nodes}

    def key(node_id: Any) -> str | None:
        n = by_id.get(str(node_id))
        value = None if n is None else n.params.get(SOURCE_PARAM)
        return None if value is None else str(value)

    through: dict[str, set[str | None]] = {}
    for _, steps in branches:
        if not steps:
            continue
        origin = key(steps[0][0])
        for s in steps:
            through.setdefault(str(s[0]), set()).add(origin)
    out: dict[str, str | None] = {}
    for n in nodes:
        mark = n.params.get(SOURCE_PARAM)
        if mark is not None:
            out[n.id] = str(mark)
            continue
        seen = through.get(n.id, set())
        out[n.id] = next(iter(seen)) if len(seen) == 1 else None
    return out


def _of_source(
    nodes: list[Node], branches: _Branches, source: str | None
) -> tuple[list[Node], _Branches]:
    """The blocks and branches of one system (`node_sources`; a branch by its first block)."""
    sources = node_sources(nodes, branches)
    mine = [n for n in nodes if sources.get(n.id) == source]
    return mine, [b for b in branches if b[1] and sources.get(str(b[1][0][0])) == source]


def system_from_model(model: Model, source: str | None = None) -> dict[str, Any]:
    """The Raytatouille system of a model (ADR, Nachtrag 1): the system's settings and the tree
    from the source and the blocks (each node at its location), the paths from the branches
    (the events of each step from its block's `runs`). After an import without edits it is the
    imported system. A step through a block of another kind (a grating in place of a mirror)
    without events ends the branch's path as in `system_from_graph`; a Raytatouille block without
    them is an error. Groups count with their active variant (resolved as for computing).
    `source`: the system of a further source (`add_raytatouille`, its `rtt_source`); None: the
    first system."""
    if model.groups:
        from rtt_fusion.graph.topology import flatten

        model = flatten(model)
    branches: _Branches = [
        (b.name, [(s.node, s.port_in, s.port_out, s.channel) for s in b.steps])
        for b in model.branches
    ]
    from rtt_fusion.graph.parts import prepare_parts  # new parts of the library are elements too

    nodes, branches = _of_source(list(prepare_parts(model.nodes).values()), branches, source)
    return _system(nodes, branches, strict=True)


def system_from_graph(graph: Graph, source: str | None = None) -> dict[str, Any] | None:
    """The Raytatouille system of an unrolled graph (S2): as `system_from_model`, from the data
    its blocks carry (copies `id@k` share them) and the branches in `graph.meta["branches"]`;
    a branch whose steps have no recorded events (a ghost, a step through a block of another
    kind) is no path – the backend passes it block by block. None without data (an old graph).
    `source`: as in `system_from_model`."""
    branches: _Branches = [
        (str(b["name"]), [(s[0], s[1], s[2], s[3] if len(s) > 3 else "") for s in b["steps"]])
        for b in graph.meta.get("branches", [])
    ]
    nodes, branches = _of_source(
        [n for n in graph.nodes.values() if "@" not in n.id], branches, source
    )
    if not any(n.type_id == "rtt.source" and "rtt_system" in n.params for n in nodes):
        return None
    return _system(nodes, branches, strict=False)


def _system(nodes: list[Node], branches: _Branches, strict: bool) -> dict[str, Any]:
    by_id = {n.id: n for n in nodes}
    sources = [n for n in nodes if n.type_id == "rtt.source"]
    source = sources[0] if sources else None
    if source is None or "rtt_system" not in source.params:
        raise ValueError("the model carries no Raytatouille system (import it again)")
    if len(sources) > 1:
        raise ValueError(
            "several rtt.source blocks in one system: import a further system with "
            "add_raytatouille (its blocks carry rtt_source)"
        )
    d: dict[str, Any] = json.loads(json.dumps(source.params["rtt_system"]))
    entries: dict[str, dict[str, Any]] = dict(source.params.get("rtt_tree", {}))
    for node in nodes:  # a block that replaced a Raytatouille block keeps its data (rtt)
        entries.update(node.params.get("rtt", {}))

    def index_path(location: str) -> list[int]:
        return [int(x) for x in location.split("/")[3::2]]  # /root/children/i/children/j

    tree = {loc: json.loads(json.dumps(e)) for loc, e in entries.items()}
    for location in sorted(tree, key=index_path):
        if location == "/root":
            continue
        parent, _, index = location.rpartition("/children/")
        children = tree[parent].setdefault("children", [])
        k = int(index)
        while len(children) <= k:
            children.append(None)
        children[k] = tree[location]
    root = tree.get("/root", {"type": "assembly", "children": []})
    # a block removed in the workflow: its place stays as an empty assembly (the other locations
    # keep their meaning)
    _fill_gaps(root)
    names = {name for name, _ in branches}
    order = source.params.get("rtt_paths", [])
    extras = {str(p["name"]): p for p in order}
    ordered = [str(p["name"]) for p in order if str(p["name"]) in names]
    ordered += [name for name, _ in branches if name not in extras]
    steps_of = dict(branches)
    paths: list[dict[str, Any]] = []
    for name in ordered:
        extra = {k: v for k, v in extras.get(name, {"name": name}).items() if k != "auto"}
        if extras.get(name, {}).get("auto"):
            paths.append({**extra, "events": "auto"})
            continue
        events: list[Any] = []
        for node_id, port_in, port_out, channel in steps_of[name]:
            if port_in is None:
                continue  # the source
            runs = by_id[node_id].params.get("runs", {}) if node_id in by_id else {}
            key = f"{port_in}>{port_out or ''}|{channel}"
            if key not in runs:
                block = by_id.get(node_id)
                if strict and (block is None or block.type_id.startswith("rtt.")):
                    raise ValueError(f"branch {name!r}: no events for {node_id} {key}")
                # a ghost or a block of another kind: no path of this name; the beginning of
                # the branch aims its rays (the backend passes the branch block by block)
                if events:
                    paths.append({"name": f"{name} (aim)", "events": events})
                events = []
                break
            events += runs[key]
        if events:
            paths.append({**extra, "events": events})
    d["root"] = root
    d["paths"] = paths
    return d


def _fill_gaps(node: dict[str, Any], location: str = "/root") -> None:
    """Empty assemblies in the places of removed blocks, named after their location (node names
    are unique in a system: two removed blocks must not both be "(removed)")."""
    children = node.get("children", [])
    for k, c in enumerate(children):
        here = f"{location}/children/{k}"
        if c is None:
            children[k] = {"type": "assembly", "name": f"(removed {here})", "children": []}
        elif isinstance(c, dict):
            _fill_gaps(c, here)


def _all_children(node: dict[str, Any]) -> list[Any]:
    out: list[Any] = []
    for c in node.get("children", []):
        out.append(c)
        if isinstance(c, dict):
            out += _all_children(c)
    return out


def graph_from_raytatouille(system: Any) -> Graph:
    """The working graph (socket form) of a Raytatouille system: `model_from_raytatouille`
    unrolled (`topology.unroll`)."""
    from rtt_fusion.graph.registry import builtin_registry

    return unroll(model_from_raytatouille(system), builtin_registry())


#: settings of a new system (ADR Nachtrag 1, no import): mm/µm, the d line, an entrance pupil of
#: 4 mm, one field point on the axis
NEW_SYSTEM: dict[str, Any] = {
    "schema_version": "0.9.0",
    "name": "New system",
    "units": {"length": "mm", "wavelength": "um"},
    "wavelengths": [{"um": 0.5876, "reference": True}],
    "aperture": {"type": "epd", "value": 4.0},
    "fields": {"points": [{}]},
}


def new_system(name: str = "New system") -> Model:
    """A Raytatouille system made in the workflow, without an import: a source with the settings
    of `NEW_SYSTEM` (editable like an imported system's), an empty tree, a stop at z = 0 and a
    detector at z = 50 from the library and the branch "main" through them. Further parts go in
    between (connections and branch steps through their ports); everything is computed and saved
    like an imported system."""
    from rtt_fusion.graph.parts import PARTS

    def part(kind: str, z: float) -> dict[str, Any]:
        element: dict[str, Any] = json.loads(json.dumps(PARTS[kind][1]))
        element["pose"] = {"position": [0.0, 0.0, z], "rotation_deg": [0.0, 0.0, 0.0]}
        return element

    m = Model()
    m.add(
        Node(
            "source",
            "rtt.source",
            "Source",
            params={
                "rtt_system": {**json.loads(json.dumps(NEW_SYSTEM)), "name": name},
                "rtt_tree": {"/root": {"type": "assembly", "name": name, "children": []}},
                "rtt_paths": [],
            },
            position=(0.0, 0.0),
        )
    )
    m.add(
        Node(
            "stop",
            "rtt.part.stop",
            "Stop",
            params={"rtt_new": part("stop", 0.0)},
            position=(220.0, 0.0),
        )
    )
    m.add(
        Node(
            "detector",
            "rtt.part.detector",
            "Detector",
            params={"rtt_new": part("detector", 50.0)},
            position=(440.0, 0.0),
        )
    )
    m.connect(("source", "out"), ("stop", "front"))
    m.connect(("stop", "back"), ("detector", "in"))
    m.branches.append(
        Branch(
            "main",
            (
                Step("source", None, "out"),
                Step("stop", "front", "back"),
                Step("detector", "in", None),
            ),
        )
    )
    return m
