"""Meta blocks (stage R20, concept section 7): repetition around an acyclic working graph.

The core graph stays acyclic; a meta block repeats the part of the graph in front of one output
(the "subgraph" it encloses) with changed parameters and collects the results:

- `meta.sweep`: a parameter of a block over a list of values (wavelength, tilt, defocus, path
  difference, …),
- `meta.replicates`: the same over replicate values (seeds, realisations) with the mean of the
  collected images as result (late averaging, concept section 5),
- `meta.optimise`: one parameter within bounds for the extremum of a measure of the collected
  result (bounded scalar search; adjoint gradients of solvers come later).

The parameter is addressed as "block.param" or "block.param[i]" (an entry of a list parameter,
e.g. "mirror.point[0]"); the collected output as "block.socket". In the graph a meta block can be
linked instead (R22): its output "drive" into the "drive" input of a mirror, section or splitter
(the block then moves along its surface normal by the value in mm – a piezo phase shifter, the
optical path changes exactly as the geometry says), and the output to observe into its input
"observe". The executor's cache makes a
repetition recompute only what lies behind the changed block (concept section 6). A meta block's
own result is cached under a key that contains the key of the observed output and the varied
parameter, so it is computed again when anything in front of the observed output changes.

Measures of a collected image (`imaging.Image`): "peak", "centre" (mean of the 3×3 central
pixels), "power"; of a number: the number; of another meta block's result (a meta block around
a meta block, e.g. a tolerance varied around a scan): the mean of its measures.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from rtt_fusion._types import FloatArray
from rtt_fusion.graph.execute import Context, Evaluator, ExecutionError
from rtt_fusion.graph.imaging import Image
from rtt_fusion.graph.model import Category, Node, NodeType, ParamSpec, data_in, data_out
from rtt_fusion.graph.pose import COMPONENTS
from rtt_fusion.graph.registry import NodeTypeRegistry

MEASURES = ("peak", "centre", "power")
_ADDRESS = re.compile(r"^(?P<node>[^.\[\]]+)\.(?P<param>[^.\[\]]+)(\[(?P<index>\d+)\])?$")


@dataclass
class MetaResult:
    """Values of the parameter, the collected results and their measure; `best` (optimisation)
    and `mean` (replicates) where they apply."""

    parameter: str
    values: list[float] = field(default_factory=list)
    results: list[Any] = field(default_factory=list)
    measures: list[float] = field(default_factory=list)
    measure: str = "peak"
    mean: Any = None
    best: float | None = None


def measure_of(result: Any, measure: str) -> float:
    if isinstance(result, Image):
        v = np.asarray(result.values)
        if measure == "peak":
            return float(v.max()) if v.size else 0.0
        if measure == "power":
            return result.power
        if measure == "centre":
            ny, nx = v.shape
            return float(v[ny // 2 - 1 : ny // 2 + 2, nx // 2 - 1 : nx // 2 + 2].mean())
        raise ExecutionError("exec.param", f"unknown measure {measure!r} ({', '.join(MEASURES)})")
    if isinstance(result, int | float | np.floating):
        return float(result)
    if isinstance(result, MetaResult):  # a meta block around a meta block (e.g. a tolerance
        # around a scan): the mean of the inner measures
        return float(np.mean(result.measures)) if result.measures else float("nan")
    raise ExecutionError("exec.meta", f"no measure for a {type(result).__name__}")


class _Parameter:
    """A settable parameter "block.param" or "block.param[i]" of the graph."""

    def __init__(self, ctx: Context, address: str, where: str) -> None:
        m = _ADDRESS.match(address.strip())
        if m is None:
            raise ExecutionError("exec.param", f"parameter {address!r}: use block.param[i]", where)
        self.node_id, self.name = m["node"], m["param"]
        self.index = int(m["index"]) if m["index"] is not None else None
        if self.node_id not in ctx.graph.nodes:
            raise ExecutionError("exec.param", f"no block {self.node_id!r}", where)
        self.node = ctx.graph.nodes[self.node_id]
        self.graph = ctx.graph
        self.saved = self.node.params.get(self.name)

    def set(self, value: float) -> None:
        if self.index is None:
            self.node.params[self.name] = value
        else:
            current = list(self.node.params.get(self.name) or [])
            while len(current) <= self.index:
                current.append(0.0)
            current[self.index] = value
            self.node.params[self.name] = current
        self._actuate()

    def restore(self) -> None:
        if self.saved is None:
            self.node.params.pop(self.name, None)
        else:
            self.node.params[self.name] = self.saved
        self._actuate()

    def _actuate(self) -> None:
        """An actuator passes its new value on to the system and the blocks it carries."""
        if self.node.type_id == "fusion.actuator":
            from rtt_fusion.graph.actuator import apply_actuators

            apply_actuators(self.graph)


def _collect(ctx: Context, node: Node) -> tuple[str, str]:
    observed = ctx.graph.links_to(node.id, "observe")
    if observed:  # the output linked into "observe" (shown in the graph)
        return observed[0].source
    target = str(node.params.get("collect", ""))
    if "." not in target:
        raise ExecutionError("exec.param", "collect: give the output as block.socket", node.id)
    block, socket = target.split(".", 1)
    if block not in ctx.graph.nodes:
        raise ExecutionError("exec.param", f"collect: no block {block!r}", node.id)
    return block, socket


def _address(ctx: Context, node: Node) -> str:
    """The parameter the block varies: the "drive" of the block linked to its drive output (a
    phase shifter on a mirror: displacement along the surface normal, mm), else `parameter`."""
    driven = ctx.graph.links_from(node.id, "drive")
    if driven:
        target, socket = driven[0].target
        if socket == "pose":  # an offset component of the block's pose (R26); drivers add
            component = str(node.params.get("component", "dz"))
            if component not in COMPONENTS:
                raise ExecutionError("exec.param", f"component {component!r}", node.id)
            return f"{target}.pose_by_{node.id}[{COMPONENTS.index(component)}]"
        return f"{target}.drive"
    return str(node.params.get("parameter", ""))


def _run(ctx: Context, node: Node, values: list[float]) -> MetaResult:
    if ctx.evaluate is None:
        raise ExecutionError("exec.meta", "meta blocks need the executor", node.id)
    block, socket = _collect(ctx, node)
    address = _address(ctx, node)
    parameter = _Parameter(ctx, address, node.id)
    measure = str(node.params.get("measure", "peak"))
    out = MetaResult(address, measure=measure)
    try:
        for i, v in enumerate(values):
            parameter.set(float(v))
            ctx.report(
                i / max(len(values), 1),
                f"{node.name or node.id}: {out.parameter} = {v:.6g} ({i + 1}/{len(values)})",
            )
            with ctx.span(i / max(len(values), 1), (i + 1) / max(len(values), 1)):
                result = ctx.evaluate(block, socket)
            out.values.append(float(v))
            out.results.append(result)
            out.measures.append(measure_of(result, measure))
    finally:
        parameter.restore()
    return out


def sweep(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> MetaResult:
    values = [float(v) for v in node.params.get("values", [])]
    if not values:
        start, stop = float(node.params.get("start", 0.0)), float(node.params.get("stop", 1.0))
        count = int(node.params.get("count", 11))
        values = [float(v) for v in np.linspace(start, stop, max(count, 1))]
    return _run(ctx, node, values)


def replicates(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> MetaResult:
    values = [float(v) for v in node.params.get("values", [])] or [
        float(k) for k in range(int(node.params.get("count", 8)))
    ]
    out = _run(ctx, node, values)
    images = [r for r in out.results if isinstance(r, Image)]
    if images and len(images) == len(out.results):
        mean = np.mean([np.asarray(i.values) for i in images], axis=0)
        groups = [g for i in images for g in i.groups]
        out.mean = Image(
            np.asarray(mean, dtype=float),
            images[0].extent,
            float(np.mean([i.ray_power for i in images])),
            list(dict.fromkeys(groups)),
            unit=images[0].unit,
        )
    elif out.measures:
        out.mean = float(np.mean(out.measures))
    return out


def optimise(ctx: Context, node: Node, socket: str, inputs: dict[str, Any]) -> MetaResult:
    from scipy.optimize import minimize_scalar

    lo, hi = (float(v) for v in node.params.get("bounds", [0.0, 1.0]))
    if not lo < hi:
        raise ExecutionError("exec.param", "bounds: lower < upper", node.id)
    sign = -1.0 if str(node.params.get("goal", "maximum")) == "maximum" else 1.0
    tolerance = float(node.params.get("tolerance", 1e-6 * (hi - lo)))
    trace = MetaResult(
        str(node.params.get("parameter", "")), measure=str(node.params.get("measure", "peak"))
    )

    scan = int(node.params.get("scan", 9))
    budget = scan + 30  # scan + a bounded search usually needs fewer; the bar then jumps to the end
    calls = [0]

    def merit(x: float) -> float:
        i = calls[0]
        calls[0] += 1
        with ctx.span(min(i / budget, 0.99), min((i + 1) / budget, 1.0)):
            step = _run(ctx, node, [x])
        trace.values += step.values
        trace.results += step.results
        trace.measures += step.measures
        return sign * step.measures[0]

    # a coarse scan first, so that the bounded search starts in the right basin
    grid: FloatArray = np.linspace(lo, hi, scan)
    scores = [merit(float(x)) for x in grid]
    k = int(np.argmin(scores))
    a, b = float(grid[max(k - 1, 0)]), float(grid[min(k + 1, len(grid) - 1)])
    res = minimize_scalar(merit, bounds=(a, b), method="bounded", options={"xatol": tolerance})
    trace.best = float(res.x)
    return trace


def _param(name: str, type_: str, default: Any, description: str = "", **kw: Any) -> ParamSpec:
    return ParamSpec(name, type_, default, description=description, **kw)


_COMMON = (
    _param("parameter", "text", "", "block.param or block.param[i], e.g. mirror.point[0]"),
    _param("collect", "text", "", "output to collect: block.socket, e.g. camera.image"),
    _param("measure", "choice", "peak", "measure of each result", options=MEASURES),
    _param(
        "component",
        "choice",
        "dz",
        "offset component when the drive goes into a block's pose input (mm, rad)",
        options=COMPONENTS,
    ),
)

TYPES = (
    NodeType(
        "meta.sweep",
        Category.META,
        (
            data_out("results", "result", "results"),
            data_out("drive", "drive", "drive"),
            data_in("observe", "result", "observe"),
        ),
        (
            *_COMMON,
            _param("values", "numbers", [], "values (empty: start, stop, count)"),
            _param("start", "number", 0.0),
            _param("stop", "number", 1.0),
            _param("count", "integer", 11, minimum=1),
        ),
        through=(("results", ()),),
        description="Sweep: a parameter over values, the output collected per value",
    ),
    NodeType(
        "meta.replicates",
        Category.META,
        (
            data_out("results", "result", "results"),
            data_out("drive", "drive", "drive"),
            data_in("observe", "result", "observe"),
        ),
        (
            *_COMMON,
            _param("values", "numbers", [], "replicate values (empty: 0 … count − 1)"),
            _param("count", "integer", 8, minimum=1),
        ),
        through=(("results", ()),),
        description="Replicates: repeated with replicate values, images averaged",
    ),
    NodeType(
        "meta.optimise",
        Category.META,
        (
            data_out("results", "result", "results"),
            data_out("drive", "drive", "drive"),
            data_in("observe", "result", "observe"),
        ),
        (
            *_COMMON,
            _param("bounds", "numbers", [0.0, 1.0], "lower and upper bound"),
            _param("goal", "choice", "maximum", options=("maximum", "minimum")),
            _param("scan", "integer", 9, minimum=3, description="coarse scan before the search"),
            _param("tolerance", "number", 0.0, description="0: 1e−6 of the bounds"),
        ),
        through=(("results", ()),),
        description="Optimisation of one parameter for the extremum of a measure",
    ),
)

EVALUATORS: dict[str, Evaluator] = {
    "meta.sweep": sweep,
    "meta.replicates": replicates,
    "meta.optimise": optimise,
}


def _key_extra(ctx: Context, node: Node) -> list[Any]:
    """A meta block's result depends on the output it observes and on what it varies: both are
    part of its cache key (the executor computes the observed key without evaluating)."""
    try:
        observed: Any = _collect(ctx, node)
    except ExecutionError:
        observed = "observe=?"
    return [observed, f"varies={_address(ctx, node)}"]


for _ev in EVALUATORS.values():
    _ev.key_extra = _key_extra  # type: ignore[attr-defined]


def register(registry: NodeTypeRegistry) -> dict[str, Evaluator]:
    for t in TYPES:
        registry.add(t)
    return dict(EVALUATORS)
