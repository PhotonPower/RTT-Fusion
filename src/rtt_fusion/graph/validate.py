"""Checks of a working graph (concept sections 3 and 4) with diagnostic codes.

Codes (severity): graph.node_type_unknown, graph.socket_unknown, graph.link_direction,
graph.kind_mismatch, graph.data_type_mismatch, graph.no_common_representation,
graph.transport_unsupported, graph.input_multiple (errors); graph.cycle (error);
graph.param_unknown, graph.detector_unconnected (warnings).

Cycles are looked for on the level of sockets: links plus each node's internal dependencies
(`through`), so an objective passed in both directions is no cycle (concept section 4); a real
feedback (multiple reflection, resonator) is one and belongs into an iteration meta block.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import Any

from rtt_fusion.graph.model import (
    Category,
    Direction,
    Graph,
    GraphError,
    Node,
    SocketKind,
    SocketSpec,
)
from rtt_fusion.graph.registry import NodeTypeRegistry


@dataclass(frozen=True)
class Diagnostic:
    code: str
    severity: str  # "error" or "warning"
    message: str
    location: str  # node id, "node.socket" or "a.s -> b.t"


def node_sockets(node: Node, registry: NodeTypeRegistry) -> tuple[SocketSpec, ...]:
    """The sockets of a node: its own for types with dynamic sockets, else the type's."""
    t = registry.get(node.type_id)
    if node.sockets:
        extra = t.extra_sockets if t is not None else ()
        names = {s.name for s in node.sockets}
        own = tuple(node.sockets) + tuple(s for s in extra if s.name not in names)
    else:
        own = t.sockets if t is not None else ()
    if t is not None and t.category in _POSED and not any(s.name == "pose" for s in own):
        own = (*own, POSE_INPUT)  # every block with a pose has the offset input (R26)
    return own


#: the offset input of every block with a pose (R26): six values, driven by meta blocks
POSE_INPUT = SocketSpec("pose", Direction.IN, SocketKind.DATA, frozenset({"drive"}), "", "pose")
_POSED = (Category.SOURCE, Category.DOMAIN, Category.SPLITTER, Category.DETECTOR)
#: parameters prepare_parts gives a library part (its place in the system), not set by the user
PART_DERIVED = ("rtt", "runs", "surfaces", "location", "element_type")
#: the Raytatouille data a block keeps when it replaced a Raytatouille block (`replace_block`, ADR
#: Nachtrag 1): the generated system still holds the element, of the system it belongs to
#: (`rtt_source`, #176); known on every block
CARRIED = ("rtt", "runs", "rtt_source")
#: data inputs of a Raytatouille block that change its surface: a height map (#173), a
#: temperature map for the thermoreflectance (#177), the interfaces and the index path of a
#: layered sample (#175 L2)
SURFACE_INPUTS = ("height", "temperature", "interfaces", "index_path")


def node_through(node: Node, registry: NodeTypeRegistry) -> dict[str, tuple[str, ...]]:
    """Internal dependencies output -> inputs; default: every output on every light input. A
    Raytatouille block with the surface inputs `height` (#173), `temperature` (#177),
    `interfaces` or `index_path` (#175): every output also depends on them (the maps change the
    surfaces the light meets)."""
    t = registry.get(node.type_id)
    pairs = node.through or (t.through if t is not None else ())
    if pairs:
        out = dict(pairs)
        if node.type_id.startswith("rtt."):
            surface_inputs = [
                s.name
                for s in node_sockets(node, registry)
                if s.name in SURFACE_INPUTS and s.direction is Direction.IN
            ]
            for name in surface_inputs:
                out = {o: ins if name in ins else (*ins, name) for o, ins in out.items()}
        return out
    sockets = node_sockets(node, registry)
    ins = tuple(s.name for s in sockets if s.direction is Direction.IN)
    return {s.name: ins for s in sockets if s.direction is Direction.OUT}


def replace_block(graph: Any, registry: NodeTypeRegistry, node_id: str, new: Node) -> Node:
    """`Graph.replace_node` with the socket map found from the sockets: linked sockets of the old
    block move to the new block's socket of the same name, else to the only new socket of the same
    direction and kind (a mirror's `from_objective`/`to_objective` -> a grating's `in`/`out`);
    where several fit, the one on the same side, else the only one of the front port (a grating's
    `out`, not its `back_out`).
    Raises GraphError if a linked socket has no unique counterpart. On a model (version 2):
    `topology.replace_in_model` (ports, branch steps; ValueError if not unique)."""
    from rtt_fusion.graph.topology import Model, replace_in_model

    if isinstance(graph, Model):
        return replace_in_model(graph, registry, node_id, new)
    old = graph.node(node_id)
    new_sockets = node_sockets(new, registry)
    names = {s.name for s in new_sockets}
    mapping: dict[str, str] = {}
    linked = {lk.source[1] for lk in graph.links_from(node_id)} | {
        lk.target[1] for lk in graph.links_to(node_id)
    }
    for spec in node_sockets(old, registry):
        if spec.name not in linked or spec.name in names:
            continue
        fits = [s for s in new_sockets if s.direction is spec.direction and s.kind is spec.kind]
        if len(fits) > 1:  # e.g. a grating's front `out` and back `back_out` (#120)
            side = [s for s in fits if spec.side and s.side == spec.side]
            fits = side if len(side) == 1 else [s for s in fits if s.side in ("", "front")]
        same = [s.name for s in fits]
        if len(same) != 1:
            raise GraphError(
                f"no unique socket of {new.type_id} for {old.id}.{spec.name} ({len(same)} fit)"
            )
        mapping[spec.name] = same[0]
    if len(set(mapping.values())) != len(mapping):
        raise GraphError(f"two sockets of {old.id} would share one socket of {new.type_id}")
    # the replaced block's Raytatouille data stay with the new block (ADR Nachtrag 1): the element
    # remains in the generated system, its place is where the new block acts (R19b)
    for key in CARRIED:
        if key in old.params and key not in new.params:
            new.params[key] = old.params[key]
    placed: Node = graph.replace_node(node_id, new, mapping)
    return placed


def validate(graph: Graph, registry: NodeTypeRegistry) -> list[Diagnostic]:
    out: list[Diagnostic] = []

    def err(code: str, msg: str, loc: str) -> None:
        out.append(Diagnostic(code, "error", msg, loc))

    def warn(code: str, msg: str, loc: str) -> None:
        out.append(Diagnostic(code, "warning", msg, loc))

    sockets: dict[str, dict[str, SocketSpec]] = {}
    for node in graph.nodes.values():
        t = registry.get(node.type_id)
        if t is None:
            err("graph.node_type_unknown", f"unknown block type {node.type_id!r}", node.id)
            sockets[node.id] = {s.name: s for s in node.sockets}
            continue
        own = node_sockets(node, registry)
        sockets[node.id] = {s.name: s for s in own}
        names = [s.name for s in own]
        for name in sorted({n for n in names if names.count(n) > 1}):
            err(
                "graph.socket_duplicate",
                f"block type {node.type_id!r} has several sockets named {name!r} (an input and an "
                "output); a socket name is unique within a block - a fault of the block's plugin",
                f"{node.id}.{name}",
            )
        known = {p.name for p in t.params}
        if node.type_id.startswith("rtt.part."):  # placed in the system by prepare_parts (S4)
            known |= set(PART_DERIVED)
        if known:
            known |= set(CARRIED)
        if known and not t.dynamic_sockets:
            for name in node.params:
                if (
                    name not in known
                    and name not in ("pose", "pose_offset")
                    and not name.startswith(("pose_by_", "_"))
                ):
                    warn(
                        "graph.param_unknown",
                        f"parameter {name!r} is not one of {t.type_id}",
                        node.id,
                    )

    for lk in graph.links:
        loc = f"{lk.source[0]}.{lk.source[1]} -> {lk.target[0]}.{lk.target[1]}"
        a = sockets.get(lk.source[0], {}).get(lk.source[1])
        b = sockets.get(lk.target[0], {}).get(lk.target[1])
        if a is None or b is None:
            missing = lk.source if a is None else lk.target
            err("graph.socket_unknown", f"no socket {missing[1]!r} on {missing[0]!r}", loc)
            continue
        if a.direction is not Direction.OUT or b.direction is not Direction.IN:
            err("graph.link_direction", "a link runs from an output to an input", loc)
            continue
        if a.kind is not b.kind:
            err(
                "graph.kind_mismatch",
                f"{a.kind.value} socket linked to a {b.kind.value} socket",
                loc,
            )
            continue
        if a.kind is SocketKind.DATA:
            if a.accepts != b.accepts:
                err(
                    "graph.data_type_mismatch",
                    f"data type {next(iter(a.accepts))} does not fit {next(iter(b.accepts))}",
                    loc,
                )
            continue
        common = a.accepts & b.accepts
        if not common:
            err(
                "graph.no_common_representation",
                f"no common representation ({''.join(sorted(a.accepts))} / "
                f"{''.join(sorted(b.accepts))});"
                " insert a conversion",
                loc,
            )
        elif lk.transport != "auto" and lk.transport not in common:
            err(
                "graph.transport_unsupported",
                f"transport {lk.transport} not accepted by both sockets "
                f"({''.join(sorted(common))})",
                loc,
            )

    for (node_id, socket), n in Counter(lk.target for lk in graph.links).items():
        if n > 1:
            err(
                "graph.input_multiple",
                f"{n} links into one input; use a combining block",
                f"{node_id}.{socket}",
            )

    for node in graph.nodes.values():
        t = registry.get(node.type_id)
        if t is not None and t.category is Category.DETECTOR and not graph.links_to(node.id):
            warn("graph.detector_unconnected", "detector without light", node.id)

    cycle = find_cycle(graph, registry)
    if cycle:
        err(
            "graph.cycle",
            "feedback loop: " + " -> ".join(cycle) + " (use an iteration block)",
            cycle[0],
        )
    return out


def find_cycle(graph: Graph, registry: NodeTypeRegistry) -> list[str]:
    """A cycle on the socket level as a list of "node.socket", or [] if the graph is acyclic.
    Inputs and outputs are separate vertices, so an input and an output of the same name (a fault
    reported as graph.socket_duplicate) are no loop."""
    Vertex = tuple[str, str, str]  # (node, "in" | "out", socket)
    edges: dict[Vertex, list[Vertex]] = {}
    for lk in graph.links:
        edges.setdefault((lk.source[0], "out", lk.source[1]), []).append(
            (lk.target[0], "in", lk.target[1])
        )
    for node in graph.nodes.values():
        for out_name, ins in node_through(node, registry).items():
            for i in ins:
                edges.setdefault((node.id, "in", i), []).append((node.id, "out", out_name))
    state: dict[Vertex, int] = {}  # 1: on the stack, 2: done
    stack: list[Vertex] = []

    def visit(v: Vertex) -> list[Vertex]:
        state[v] = 1
        stack.append(v)
        for w in edges.get(v, ()):
            if state.get(w) == 1:
                return [*stack[stack.index(w) :], w]
            if w not in state:
                found = visit(w)
                if found:
                    return found
        stack.pop()
        state[v] = 2
        return []

    for v in list(edges):
        if v not in state:
            found = visit(v)
            if found:
                return [f"{node}.{socket}" for node, _, socket in found]
    return []


def errors(diagnostics: list[Diagnostic]) -> list[Diagnostic]:
    return [d for d in diagnostics if d.severity == "error"]
