# RTT-Fusion reference for agents

rtt-fusion 0.3.x (PyPI `rtt-fusion`, import `rtt_fusion`, MIT). This file ships in the wheel:
`python -m rtt_fusion.reference` (`--list`, `--section 2.4`, `--blocks fg.grating`),
`rtt_fusion.reference("planner")`. English; facts checked against the code of this version.

- **What:** optical set-ups as a node workflow: blocks (sources, lenses, mirrors, gratings,
  stacks, particles, detectors, meta blocks) joined by light links. Light on a link is rays (R),
  hybrid fields (H) or plane-wave spectra (S); a planner picks the representation per link, the
  executor converts at the ports. Rigorous solvers (FourierGrating RCWA, CliffordBem BEM) are blocks.
- **Core:** numpy + scipy only. Works out of the box: `optics.*`, `meta.*`, `display.*`, rays (R),
  planner, checks, file format, `fg.grating` from a stored Jones table.
- **Optional modules** (section 0.1; fieldtracing, fouriergrating and raytatouille on PyPI, the
  others from GitHub): `fieldtracing` → H and S
  (fields, spectra, `fusion.convert`, wave-optical images); `fouriergrating` → `fg.stack`,
  `fg.grating` from a configuration, `adapters.fouriergrating`; `cliffordbem` → `fusion.particle`;
  `raytatouille` → `rtt.*` blocks; `specklebem`, `hpfem`, `bwpm` → their adapters only. Binary
  wheels contain the C++ extension `rtt_fusion._diffraction` (faster `fg.grating` with rays).
- **Check at run time:** `rtt_fusion.graph.workflow.available()` → `{'R'}` or `{'R','H','S'}`
  (fieldtracing found); `importlib.util.find_spec("cliffordbem") is not None`; section 7.
- **Units:** mm, vacuum wavelength µm, rad (`*_deg` params: degrees), k in 1/mm, irradiance W/mm².

## Contents

0.1 Installing the optional modules · 1 Mental model (1.1 graph and model, 1.2 blocks, 1.3 light
and data types, 1.4 planner, 1.5 conversions at ports, 1.6 coherence and branches, 1.7 units,
frames, signs, 1.8 polarisation) · 2 Recipes, runnable (2.1 rays, 2.2 model, file, document,
2.3 plan inspection, 2.4 fields at a focus, 2.5 converting, 2.6 stack and grating with S,
2.7 particle, 2.8 interferometer and sweep, 2.9 Raytatouille systems, 2.10 an adapter directly,
2.11 a .rttf document, 2.12 actuators) · 3 Block catalogue (generated) · 4 Public API by module ·
5 Diagnostics and log lines · 6 Gotchas and performance · 7 Discovering more at run time

## 0.1 Installing the optional modules

From PyPI (binary wheels; the import names stay `fieldtracing`, `fouriergrating`, `raytatouille`):

```bash
pip install rtt-fusion photonpower-fieldtracing fouriergrating raytatouille
```

The others only from GitHub. Below are the commits the CI of this release tests against
(`requirements-modules.txt` of the repository; the first three are the alternative to PyPI). Each
needs a C++ toolchain to build (FourierGrating: Eigen 3.4, fetched if missing).

```bash
pip install "fieldtracing @ git+https://github.com/PhotonPower/Fieldtracing.git@ea6da7b2d457ee8938fc079b21ed87d1b78504cf"
pip install "fouriergrating @ git+https://github.com/PhotonPower/FourierGrating.git@174ef93d4e3b41ece7bb2f9a70055909e247ee25"
pip install "cliffordbem @ git+https://github.com/PhotonPower/CliffordBem.git@41e64e627b82f96766c7cfe4f7d663864a5e5cfe"
pip install "raytatouille @ git+https://github.com/PhotonPower/Raytatouille.git@708b6dda655a4bd0f20fb9f34b51c61d51761590"
pip install "bwpm @ git+https://github.com/PhotonPower/BWPM.git@ef2de941d226d364db000a977963b0eba24aea44"
pip install "hpfem @ git+https://github.com/PhotonPower/hp-FEM.git@dce07d5d5cc52681715044310c03a10c088d20e7" gmsh  # BLAS/LAPACK
pip install "pybind11<3" && pip install --no-build-isolation "specklebem @ git+https://github.com/PhotonPower/SpeckleBem.git@4f04efe26b71f95122ff58cc7589641ba7e8b28f#subdirectory=python"
```

## 1 Mental model

### 1.1 Graph and model

- `Graph` (socket form, file version 1): `nodes` {id: `Node`}, directed `links` (`Link(source=(node,
  socket), target=(node, socket), transport)`), `meta`. The executor and the planner work on it.
  Acyclic on socket level (inside a block only the `through` dependencies count).
- `Model` (topology form, file version 2): nodes with **ports** (a port = a reference surface with
  an *in* and an *out* channel), undirected `connections` between two ports (`Connection(a=(node,
  port), b=(node, port), transport, transport_back)`), data/observer `links`, and **branches**:
  named step lists source → detector, `Step(node, port_in, port_out, channel)`. Only the branches
  given are computed (nothing is enumerated). Groups (`Group`/`Variant`) hold sub-models.
- `unroll(model, registry) -> Graph`: one copy of a node per visit (`id`, `id@2`, …) and
  `fusion.sum` junctions; socket paths = the branches. `model_from_graph` goes back.
- Values flow on demand: `Executor.evaluate(node, socket)` computes what that output needs;
  results are cached by a content hash (type, params, upstream keys, planned representation).

### 1.2 Blocks

- `Node(id, type_id, name="", params={}, position=(0,0), muted=False, sockets=(), through=(),
  ports=())`; type from a `NodeTypeRegistry` (`NodeType`: category, sockets, params, through,
  ports, scatter, port_frames; category source, domain, splitter, detector, conversion, data,
  analysis, group or meta). Missing params take the `ParamSpec.default`.
- Light sockets accept a subset of R H G S T P; data sockets one type of `DATA_TYPES` (N, Q,
  field_map, occupancy, voxel_materials, shape, height_map, temperature_map, height_maps (a list
  of height maps, top down), response_map, scattering_stats, result, drive, bsdf, nk, topography,
  particles). Every source/domain/splitter/detector block also has the data input `pose`.
- An evaluator `f(ctx, node, socket, inputs) -> value` computes one output; light values are
  lists of bundles. Attributes on it: `representations` (native, default R), `produces(node)`,
  `key_extra`, `uncached`. The node it gets has world coordinates (pose applied, section 1.7).
- Muted block: light passes unchanged, data outputs give None.

### 1.3 Light and data types

| Rep | On a link (Python type) | Module | Needs |
|---|---|---|---|
| R | `RayBundle`: one coherence group of rays (position, direction, OPL mm, complex amplitude, `prt`, `jones`, `alive`) | `graph.light` | – |
| H | `FieldBundle`: Fieldtracing `GridlessField`/`GriddedField` on a port `Plane` (u, v, n frame), phase ψ = k₀·OPL | `graph.field` | fieldtracing |
| S | `SpectrumBundle`: `ports.PlaneWaves` (kx, ky 1/mm in the plane frame; field (N, 2) transverse; `solid_angle` dΩ if continuous; `orders`) on a `Plane`, phase reference at its origin; `support` = sampling for S → H | `graph.spectrum` | fieldtracing |
| G | `ports.GriddedField` (ny, nx, 2) on a centred grid | `ports` | adapters only; not run on links |
| P | rays without phase (incoherent) | planner only | not executable |
| T | T-matrix | planner only | not executable |

- Data: `imaging.Image` (detector result: `values[j, i]` at (u_i, v_j) W/mm², `extent` (u0, u1,
  v0, v1) mm, `power` W, `ray_power`, `groups`, `note`), `meta.MetaResult`, `display.View`,
  `drive` (a number set by a meta block).
- Tables: `couplings.jones_table.JonesTable` (power-normalised Jones matrices per order over λ, σ;
  file format `raytatouille-result`), `graph.condense.Table` (plane-wave table of a condensed
  group), FourierGrating configurations (dicts, µm).

### 1.4 Planner

`plan(graph, registry, Requirements(available, outputs, max_paths, validity, native, produces))`
→ `Plan` (representation and reason per link key `"a.out -> b.in"`, conversions inside blocks,
fusion paths, diagnostics, cost). `Executor.check()` plans before every run (`Executor.plan`).

1. A fixed transport is kept (error if not available: `plan.representation_unavailable`).
2. "auto": admissible = accepted by both sockets ∩ `available` ∩ validity hook; then the cheapest
   by ranking R 1 < P 1.5 < H 3 < S 4 < G 6 < T 8 plus conversion operators (rays_to_field R→H 1,
   field_to_rays 1, pft H→S 2, orders_to_rays S→R 1, fft/inverse_fft G↔S 2, …); never P while a
   coherent one is admissible.
3. S only between two blocks that both take S natively (`Requirements.native`; decision 3).
4. **R30f:** an "auto" link between two S-native blocks is **S outright** when the light leaving
   the source block is a spectrum: the block makes S whatever comes in (`produces`:
   `fusion.convert` with `to="S"`), or it passes what it gets and *all* its inputs arrive on S
   links (fixed S, only S admissible, or this rule). Propagates along chains of native blocks
   (grating, stack, condensed group, particle, detectors). Reason text: `"spectra from <id>; S
   kept between blocks that take it natively (among RHS)"`.
5. Rays never become spectra on their own: rays → grating → stack → detector stays R. S appears
   where you ask (fixed S on a link, `fusion.convert(to="S")`, a source that emits S). Not applied
   with mixed inputs, before a block without S (lens, mirror, `rtt.*` section), when validity
   rejects S, or without `native` (abstract planning).
6. With only R available (the `Executor` default!) every "auto" link is R.

### 1.5 Conversions at ports (`Executor._convert`)

- Link planned H: rays from the source become a field on the port plane (R → H, plane through the
  centroid ⟂ mean direction); planned S: R → H → S or H → S (PFT if the local Fresnel number is
  large, else FFT on a grid).
- At the consumer: if it does not take H natively it gets rays back (H → R); a spectrum goes to
  S → H if the consumer takes H, else S → H → R; a consumer that takes S keeps it on its plane.
- A fixed transport R on the link forces rays at the consumer; a block that got a field returns
  one. Fields and spectra are not moved between port planes by the executor: the consuming block
  propagates them (`spectrum.propagate`, Fieldtracing's planner).
- `Context.used[link_key]` records what really flowed (`representation`, `chain` e.g. `"R→H→S"`,
  `reason`); `workflow.with_used` merges it into the plan.

### 1.6 Coherence and branches

- `CoherenceKey(source, field_index, wavelength_index, polarisation)`: amplitudes add within a
  key, intensities across keys. Diffraction orders keep the key of the incident bundle.
- `optics.collimated_source`: one bundle per field angle × wavelength (polarisation from the
  param). `rtt.source` (unpolarised Raytatouille source): two orthogonal polarisations = two
  groups with half the power. Each field point × wavelength carries the power factor
  w_λ·w_field of the system (`wavelengths[].weight`, `fields.points[].weight`, ≥ 0, default 1;
  absolute, not normalised – a spectrum or a weighted extended source; amplitude × √(w_λ·w_field),
  for R and H, whole paths and node-wise); a group of weight 0 is not traced (#155).
- Several Raytatouille sources (`add_raytatouille`, #176): the groups of a further source carry
  its id as `CoherenceKey.source` (the first system keeps "source"), so their light never
  interferes; a detector images the light of its own source only.
- Splitters split into channels and combine coherently per group; a detector sums amplitudes of
  all bundles of one key, then intensities.
- Branches name the way (`Branch(name, steps)`); a step through a group names the inner branch as
  `channel`. `RayBundle.branch` carries (branch, position) for node-wise Raytatouille execution.

### 1.7 Units, frames, signs

- Lengths mm; vacuum wavelengths µm (`wavelengths_um`, `wavelength_um`); OPL mm vacuum-equivalent;
  k₀ = 2π/(λ·1e-3) 1/mm; angles rad except `field_angles_deg`, Raytatouille `rotation_deg`;
  FourierGrating configs µm; `fusion.particle.radius_um` µm; irradiance W/mm², powers W.
- Right-handed, main direction +z; fields ∝ exp(i(k·r − ωt)); k_z = √(n²k₀² − k⊥²) with Im ≥ 0.
- Fresnel Convention A: s = k_in × N/|…|, p = k̂ × s; at normal incidence r_p = −r_s. Plane
  mirror default `reflectance_amplitude = -1`.
- `Plane.make(origin, normal, up=(0,1,0))`: u = up × n, v = n × u. A detector with normal
  (0, 0, −1) has u = −x, v = +y (image seen from the light). Image `values[j, i]` ↔ (u_i, v_j).
- Normals: `optics.detector` and `optics.plane_mirror` `normal` points back towards the incoming
  light (default (0, 0, −1) for light along +z); `optics.interface`: `n_front` on the side `normal`
  points to; `fg.stack`: `normal` towards the front (superstrate) side; `fg.grating`: `normal`,
  `grating_vector` (local x, ⟂ grooves). Port frames: outward normal, light leaves the node
  along it; two connected ports must face each other (`graph.port_facing`).
- Ports of the S representation: phase 1 at the plane origin; `PlaneWaves.ez()` from transversality.
- Poses: `params["pose"] = {"position": [mm], "rotation": [rad], "pivot": [mm]}`, intrinsic
  X→Y→Z (R = Rx·Ry·Rz), p_parent = position + pivot + R·(p − pivot); offsets `pose_offset`
  (dx, dy, dz, rx, ry, rz) plus `pose_by_<driver>`; points (`point`, `center`) and directions
  (`normal`, `direction`, `axis`, `up`, `grating_vector`, `polarisation`) are transformed.

### 1.8 Polarisation (R31)

- Field of a ray: `a · prt · jones`; `amplitude` a (N,) complex, `prt` (N, 3, 3) complex (None =
  identity), `jones` (3,) complex source field direction. `RayBundle.field_vectors()` gives it,
  `field_direction()` gives prt·jones. Real `prt`/`jones` (older port data) are cast to complex128.
- Elliptical polarisation survives every conversion: `light.split_field(f) -> (a, ê)` with
  |a| = |f|, ê a complex unit vector, phase along the major axis of the ellipse.
- `optics.interface` and condensed groups carry the full Fresnel/table matrix in prt (mixed s/p,
  TIR phase exact); mirrors multiply prt by I − 2nnᵀ; gratings and stacks use their PRT matrices.
- `optics.collimated_source`: `polarisation` is the major axis p̂, `ellipticity_deg` χ (±45°
  circular) makes it elliptical: ê = cos χ·p̂ + i sin χ·(d × p̂); χ > 0 means S3 > 0 under
  e^(−iωt). JSON and the GUI use χ; from Python `polarisation` may also be complex (`[1, 1j, 0]`,
  then χ must be 0).
- All images are vectorial: R (`imaging.coherent_image`, R32) interpolates a·prt·jones per ray,
  fields of one coherence key add as vectors, so crossed polarisations do not interfere (as H, S).

## 2 Recipes

Blocks marked `python run` are executed by the package's tests; `needs=` names the optional
modules they require. Each block is self-contained.

### 2.1 Rays: build, run, read

```python run
from rtt_fusion.graph import Graph, Node, validate, workflow
from rtt_fusion.graph.execute import Executor

reg, ev = workflow.registry()  # built-in + optional-module block types, and their evaluators
g = Graph()
g.add(Node("src", "optics.collimated_source",
           params={"center": [0, 0, -5], "radius": 1.0, "rings": 10, "wavelengths_um": [0.55]}))
g.add(Node("lens", "optics.thin_lens", params={"point": [0, 0, 0], "focal_length": 50.0}))
g.add(Node("cam", "optics.detector",
           params={"point": [0, 0, 40], "normal": [0, 0, -1], "half_size": [0.3, 0.3],
                   "pixels": [64, 64]}))
g.connect(("src", "out"), ("lens", "in"))           # (node, socket) -> (node, socket)
g.connect(("lens", "out"), ("cam", "in"))
assert validate(g, reg) == []                        # list of Diagnostic
ex = Executor(g, reg, ev)                            # available defaults to {"R"}
img = ex.evaluate("cam", "image")                    # imaging.Image
print(img.values.shape, img.extent, img.power, img.note)  # (64, 64) … ≈ π W (1 W/mm², r = 1 mm)
assert abs(img.power - 3.14) < 0.05
print(ex.plan.to_dict()["links"])  # {'src.out -> lens.in': {'representation': 'R', ...}, ...}
print(ex.results().keys())         # every data output of detectors and analyses
print(ex.context.log)              # notes of the run (conversions, propagation methods, ...)
```

### 2.2 Model with ports and branches; file; workflow document; .rttf container

```python run
import json
from rtt_fusion.graph import Model, Node, io, unroll, validate_model, workflow
from rtt_fusion.graph.execute import Executor

reg, ev = workflow.registry()
m = Model()
m.add(Node("src", "optics.collimated_source", params={"center": [0, 0, -5], "radius": 1.0}))
m.add(Node("lens", "optics.thin_lens", params={"point": [0, 0, 0], "focal_length": 50.0}))
m.add(Node("cam", "optics.detector",
           params={"point": [0, 0, 40], "normal": [0, 0, -1], "half_size": [0.3, 0.3]}))
m.connect(("src", "out"), ("lens", "in"))             # (node, PORT) – see "ports" in section 3
m.connect(("lens", "out"), ("cam", "in"))
m.branch("main", ("src", None, "out"), ("lens", "in", "out"), ("cam", "in", None))
assert validate_model(m, reg) == []
g = unroll(m, reg)                                    # socket graph for the executor
img = Executor(g, reg, ev, available=workflow.available()).evaluate("cam", "image")

text = json.dumps(io.model_to_dict(m), indent=1)      # rtt-fusion-graph version 2
m2 = io.model_from_dict(json.loads(text), reg)        # also reads version 1
doc = workflow.model_document(m2, reg)                # what a front end stores and shows
assert set(doc) == {"model", "types", "diagnostics", "plan", "providers"}
print(doc["plan"]["links"], doc["plan"]["connections"])  # per link / per connection+direction

# Raytatouille Fusion document (.rttf, JSON "nfcad" v2): the workflow document under "workflow"
rttf = {"format": "nfcad", "version": 2, "units": "mm", "layers": [], "groups": [],
        "entities": [], "plugins": {}, "workflow": doc}
with open("demo.rttf", "w", encoding="utf-8") as f:
    json.dump(rttf, f)
with open("demo.rttf", encoding="utf-8") as f:
    back = io.model_from_dict(json.load(f)["workflow"]["model"], reg)
assert set(back.nodes) == {"src", "lens", "cam"}
```

File format `rtt-fusion-graph` (`graph.io`):

```text
v1 (Graph):  {"format": "rtt-fusion-graph", "version": 1, "meta": {},
  "nodes": [{"id", "type", "name"?, "params"?, "position"?: [x, y], "muted"?, "sockets"?, "through"?}],
  "links": [{"from": [node, socket], "to": [node, socket], "transport"?: "auto"|"R"|"H"|"S"|...}]}
v2 (Model):  {"format": "rtt-fusion-graph", "version": 2, "meta": {},
  "nodes": [... as v1, "ports"?: [{"name", "in", "out", "side"}]],
  "connections": [{"ports": [[node, port], [node, port]], "transport"?: "R" | {"forward": "R", "back": "H"}}],
  "links": [data/observer links as v1, "branch"?: name],
  "branches": [{"name", "steps": [[node, port_in|null, port_out|null, channel?]]}]}
group node:  {"id", "type": "group", "variant": active, "variants": {name: {"nodes", "connections",
  "links", "branches", "ports": {port: [node, port]}, "params": {name: "node.param[i]"}}},
  "condense"?: {"sigma_max": 0.2, "count": 5}}
```

`.rttf` (Raytatouille Fusion CAD file, `"format": "nfcad"`): `entities` (CAD geometry), `plugins`
{plugin id: {"params": …}} (e.g. workflow: rays, pixels, gaussian_waist), `workflow` = the
document of `workflow.model_document` (`model` v2, `types` = block library, `diagnostics`,
`plan`, `providers`), optional `results` (saved display images). Old documents may hold
`workflow.graph` (v1) instead of `model`: read with `io.from_dict`. Rename `fusion.grating` →
`fg.grating` happens on load (`io.TYPE_ALIASES`).

### 2.3 Plan inspection

```python run
from rtt_fusion.graph import Graph, Node, workflow
from rtt_fusion.graph.execute import Executor

reg, ev = workflow.registry()
g = Graph()
g.add(Node("src", "optics.collimated_source", params={"center": [0, 0, -1], "radius": 0.5}))
g.add(Node("cam", "optics.detector", params={"point": [0, 0, 5], "normal": [0, 0, -1]}))
link = g.connect(("src", "out"), ("cam", "in"))
diagnostics, plan = workflow.checked(g, reg)   # graph check + plan as a front end sees it
print(plan["links"])         # {"src.out -> cam.in": {"representation": "R", "reason": "lowest cost ..."}}
print(plan["conversions"], plan["cost"], diagnostics)
g.set_transport(link, "R")   # fix a transport; "auto" lets the planner choose
ex = Executor(g, reg, ev, available=workflow.available())
ex.check()                   # validates, plans, raises ExecutionError on errors
print(ex.plan.representations, ex.plan.reasons, ex.plan.conversions)
ex.evaluate("cam", "image")
shown = workflow.with_used(ex.plan.to_dict(), ex.context.used)  # + "used", "used_chain"
print({k: v.get("used") for k, v in shown["links"].items()})
```

### 2.4 Fields (H) at a focus

A ray image at a focus is empty (all rays meet in a point, `Image.note` says so); use H on the
link into the detector.

```python run needs=fieldtracing
from rtt_fusion.graph import Graph, Node, workflow
from rtt_fusion.graph.execute import Executor

reg, ev = workflow.registry()
g = Graph()
g.add(Node("src", "optics.collimated_source",
           params={"center": [0, 0, -5], "radius": 1.0, "rings": 12, "wavelengths_um": [0.55]}))
g.add(Node("lens", "optics.aplanatic_lens",
           params={"point": [0, 0, 0], "focal_length": 10.0, "aperture_radius": 2.0}))
g.add(Node("cam", "optics.detector", params={"point": [0, 0, 10], "normal": [0, 0, -1],
                                             "half_size": [0.01, 0.01], "pixels": [32, 32]}))
g.connect(("src", "out"), ("lens", "in"))
g.connect(("lens", "out"), ("cam", "in"), "H")       # fixed transport H
ex = Executor(g, reg, ev, available=workflow.available())   # {"R", "H", "S"}
img = ex.evaluate("cam", "image")                    # Airy pattern, NA 0.1
print(ex.plan.to_dict()["conversions"])   # [{'node': 'lens', 'chain': 'RH', 'operators': ['rays_to_field'], ...}]
print(ex.context.log)                     # ['src: H propagation 9.97 mm by debye (...)']
assert img.values.max() == img.values[16, 16] and img.power > 0.9 * 3.14
```

### 2.5 Converting between representations

```python run needs=fieldtracing
from rtt_fusion.graph import Graph, Node, workflow
from rtt_fusion.graph import field as fl, spectrum as sp
from rtt_fusion.graph.execute import Executor

reg, ev = workflow.registry()
g = Graph()
g.add(Node("src", "optics.collimated_source",
           params={"center": [0, 0, -1], "radius": 0.05, "gaussian_waist": 0.02}))
g.add(Node("toS", "fusion.convert", params={"to": "S"}))   # explicit conversion block
g.add(Node("cam", "optics.detector", params={"point": [0, 0, 5], "normal": [0, 0, -1],
                                             "half_size": [0.1, 0.1], "pixels": [32, 32]}))
g.connect(("src", "out"), ("toS", "in"))
g.connect(("toS", "out"), ("cam", "in"))
ex = Executor(g, reg, ev, available=workflow.available())
img = ex.evaluate("cam", "image")
assert ex.plan.representations["toS.out -> cam.in"] == "S"   # R30f: S behind a spectrum
sb = ex.evaluate("toS", "out")[0]                  # SpectrumBundle (continuous: has dΩ)
rays = ex.evaluate("src", "out")[0]                # RayBundle
fb = fl.rays_to_field(rays)                        # R -> H (port plane from the rays)
s2 = sp.field_to_spectrum(fb)                      # H -> S (method "auto": PFT or FFT)
h2 = sp.spectrum_to_field(s2)                      # S -> H
r2 = sp.spectrum_to_rays(s2)                       # S -> H -> R
r3 = fl.field_to_rays(fb)                          # H -> R
print(fl.field_power(fb), sp.spectrum_power(s2), fl.field_power(h2), img.power)  # all ≈ 6.3e-4 W
assert abs(sp.spectrum_power(sb) / fl.field_power(fb) - 1) < 0.01
```

G ↔ S on ports (no fieldtracing): `ports.to_plane_waves(GriddedField) -> PlaneWaves`,
`ports.to_gridded(PlaneWaves, nx, ny, dx, dy)`; powers `ports.power`, `ports.spectrum_power`.
`fusion.convert` with `to` G or P: `exec.convert_unsupported`.

### 2.6 Stack and grating with spectra (S)

```python run needs=fieldtracing,fouriergrating
from rtt_fusion.graph import Graph, Node, workflow
from rtt_fusion.graph.execute import Executor
from rtt_fusion.graph.spectrum import spectrum_power

reg, ev = workflow.registry()
film = {  # FourierGrating configuration (µm); homogeneous layers, listed from the back (substrate)
    "dimension": "1D", "solver": "rcwa", "truncation": {"Nx": 0}, "period_um": {"x": 1.0},
    "materials": {"air": {"n": 1.0}, "film": {"n": 2.0}},
    "superstrate": "air", "substrate": "air",
    "layers": [{"type": "homogeneous", "thickness_um": 0.1, "material": "film"}],
}
g = Graph()
g.add(Node("src", "optics.collimated_source",
           params={"center": [0, 0, -1], "radius": 1.0, "rings": 12, "wavelengths_um": [0.55]}))
g.add(Node("lens", "optics.aplanatic_lens",
           params={"point": [0, 0, 0], "focal_length": 10.0, "aperture_radius": 2.0}))
g.add(Node("toS", "fusion.convert", params={"to": "S"}))
g.add(Node("film", "fg.stack", params={"config": film, "point": [0, 0, 5], "normal": [0, 0, -1]}))
g.add(Node("cam", "optics.detector", params={"point": [0, 0, 10], "normal": [0, 0, -1],
                                             "half_size": [0.01, 0.01], "pixels": [32, 32]}))
g.connect(("src", "out"), ("lens", "in"))
g.connect(("lens", "out"), ("toS", "in"))
g.connect(("toS", "out"), ("film", "front_in"))      # light in through the front
g.connect(("film", "back_out"), ("cam", "in"))       # transmitted through the back
ex = Executor(g, reg, ev, available=workflow.available())
img = ex.evaluate("cam", "image")
print({k: v for k, v in ex.plan.representations.items()})  # toS→film S, film→cam S (R30f)
assert ex.plan.representations["film.back_out -> cam.in"] == "S"

grating = {  # binary grating, period 2 µm, on glass
    "dimension": "1D", "solver": "rcwa", "truncation": {"Nx": 8}, "period_um": {"x": 2.0},
    "materials": {"air": {"n": 1.0}, "glass": {"n": 1.5}}, "superstrate": "air",
    "substrate": "glass",
    "layers": [{"type": "lamellar1d", "thickness_um": 0.3, "breakpoints_um": [0, 1.0, 2.0],
                "materials": ["glass", "air"]}],
}
g.remove("film"); g.remove("cam")
g.add(Node("gr", "fg.grating", params={"config": grating, "side": "reflected",
                                       "point": [0, 0, 9.0], "normal": [0, 0, -1],
                                       "field_transfer": "interpolated"}))
g.connect(("toS", "out"), ("gr", "in"))
ex = Executor(g, reg, ev, available=workflow.available())
orders = ex.evaluate("gr", "out")                    # one SpectrumBundle per order
incident = spectrum_power(ex.evaluate("toS", "out")[0])
print({int(o.waves.orders[0][0]): spectrum_power(o) / incident for o in orders})  # m -> efficiency
assert 0 < sum(spectrum_power(o) for o in orders) < incident
```

`fg.grating` alternatives: `table` (path) / `table_data` (a `raytatouille-result` document of a
`JonesTable`) for rays without the solver; `orders` restricts the orders. With rays and a
configuration the block builds its table around the incident rays (`sigma_step`, `sigma_margin`).

### 2.7 Particle (CliffordBem) in a focus

```python run needs=cliffordbem
import numpy as np
from rtt_fusion.graph import Graph, Node, workflow
from rtt_fusion.graph.execute import Executor
from rtt_fusion.graph.particle import ray_powers

reg, ev = workflow.registry()
g = Graph()
g.add(Node("src", "optics.collimated_source",
           params={"center": [0, 0, -1], "radius": 1.0, "rings": 8, "wavelengths_um": [0.633]}))
g.add(Node("lens", "optics.aplanatic_lens",
           params={"point": [0, 0, 0], "focal_length": 2.0, "aperture_radius": 1.0}))
g.add(Node("p", "fusion.particle", params={"point": [0, 0, 2.0], "radius_um": 0.2, "index": 1.5,
                                           "refinement": 2, "n_theta": 12, "n_phi": 24}))
g.connect(("src", "out"), ("lens", "in"))
g.connect(("lens", "out"), ("p", "in"))   # rays in, backscattered rays out (Debye way)
ex = Executor(g, reg, ev, available=workflow.available())
back = ex.evaluate("p", "out")[0]         # RayBundle leaving the particle centre
inc = ex.evaluate("lens", "out")[0]
ratio = ray_powers(back, np.asarray(back.alive)).sum() / ray_powers(inc, np.asarray(inc.alive)).sum()
print(ratio, ex.context.log)              # backscattered share (≈ 0.024 here)
assert 0 < ratio < 1
```

With S on the link into the particle (`g.connect(..., "S")`, needs fieldtracing) it takes the
spectrum as it is and gives a spectrum (100 wavelengths in front of the particle).

### 2.8 Interferometer, drive and sweep

```python run
import numpy as np
from rtt_fusion.graph import Graph, Node, workflow
from rtt_fusion.graph.execute import Executor

reg, ev = workflow.registry()
g = Graph()
g.add(Node("src", "optics.collimated_source", params={"center": [0, 0, -10], "radius": 2.0}))
g.add(Node("bs", "optics.beam_splitter", params={"point": [0, 0, 0], "normal": [-1, 0, 1]}))
g.add(Node("mA", "optics.plane_mirror", params={"point": [0, 0, 20], "normal": [0, 0, -1]}))
g.add(Node("mB", "optics.plane_mirror", params={"point": [20, 0, 0], "normal": [-1, 0, 0]}))
g.add(Node("cam", "optics.detector", params={"point": [-30, 0, 0], "normal": [1, 0, 0],
                                             "half_size": [2.5, 2.5], "pixels": [32, 32]}))
for a, b in [(("src", "out"), ("bs", "in")), (("bs", "t"), ("mA", "in")),
             (("mA", "out"), ("bs", "t_in")), (("bs", "r"), ("mB", "in")),
             (("mB", "out"), ("bs", "r_in")), (("bs", "merged"), ("cam", "in"))]:
    g.connect(a, b)
lam = 0.6328e-3  # mm (default wavelength 0.6328 µm)
g.add(Node("sweep", "meta.sweep", params={"parameter": "mB.drive", "collect": "cam.image",
                                          "measure": "centre", "values": [0, lam / 8, lam / 4]}))
ex = Executor(g, reg, ev)
res = ex.evaluate("sweep", "results")      # meta.MetaResult
print(res.values, np.round(res.measures, 3))   # [0, 7.9e-05, 1.6e-04] [1. 0.5 0.]
assert np.allclose(res.measures, [1.0, 0.5, 0.0], atol=1e-6)
print(ex.calls)   # evaluator calls per output: only blocks behind mB were recomputed
```

Instead of `parameter`, link the meta block: `g.connect(("sweep", "drive"), ("mB", "drive"))` and
`g.connect(("cam", "image"), ("sweep", "observe"))`; with a `pose` input the drive moves the
offset `component` (dx … rz). A block that replaced a Raytatouille block (`fg.grating`,
`hpfem.grating` as the sample) has the same `drive` input and moves the surface it replaced – a
z-scan of a rigorous sample; its table / field operator is reused (it does not depend on the
position), unless an actuator carries it (`keep_pose`). `meta.replicates` averages images; `meta.optimise` searches
`bounds` for `goal` maximum/minimum.


### 2.9 Raytatouille systems (`rtt.*` blocks)

```python run needs=raytatouille
from rtt_fusion.graph import backend_rtt, new_system, unroll, workflow
from rtt_fusion.graph.execute import Executor

reg, ev = workflow.registry()
m = new_system("demo")             # rtt.source -> rtt.part.stop -> rtt.part.detector, branch "main"
g = unroll(m, reg)
evaluators = {**backend_rtt.EVALUATORS, **ev}        # rtt.* evaluators are not in registry()
shared = {"rings": 8, "pixels": [64, 64]}           # pupil rings, image size of rtt detectors
ex = Executor(g, reg, evaluators, shared, available=workflow.available())
img = ex.evaluate("detector", "image")
print(img.extent, img.power)       # window = detector aperture (±5 mm), EPD 4 mm
```

Import a system (dict, JSON text, `.rtt.json` path or `rt.System`): `model_from_raytatouille(s)`
→ `Model` (blocks named after their neighbours, system paths as branches), or
`graph_from_raytatouille(s)` → `Graph`. The blocks carry the system (`rtt_system`/`rtt_tree`/
`rtt_paths` on `rtt.source`, `rtt`/`runs` on the others); only graphs without these need
`shared["system"]`. Other `shared` keys: `"materials"` (`rt.MaterialLibrary`;
`embedded.load_catalogs(lib, source.params)` adds the stored glass catalogues), `"rings"` (30),
`"pixels"` ([256, 256]), `"gaussian_waist"` (relative to the pupil radius), `"auto_fields"`
(detector switches to H near a focus), `"rtt_execution"` ("auto"|"paths"|"nodes"),
`"field_tolerance"`. Swap a block, keeping its links: `replace_block(graph, reg, "test_mirror",
Node("gr", "fg.grating", params=...))`.

**A second source** (#176; a heating laser beside the camera's illumination): a Raytatouille
system has one object, one wavelength list and one field list, so a light source of its own is a
system of its own. `add_raytatouille(m, heating_system, "heat_")` imports it into the model `m`
(in place): every id, port, branch and path name gets the prefix, every block `rtt_source =
"heat_source"`. Elements both beams pass (dichroic, objective) are blocks in both systems. The
backend computes each block in the system of its source; a detector belongs to one system (e.g.
`heat_img` in the sample plane: link its `image` to `hpfem.thermoelastic.heating`).
`system_from_model(m, "heat_source")` is the second system. A library part added to the second
system belongs to it through its branches (or set `params["rtt_source"]`).

**Write documents as models (version 2).** Import the system as a model and swap blocks there:
`m = model_from_raytatouille(system)`, `replace_block(m, reg, "sample", Node("sample",
"fg.grating", params=...))` – the connections and branch steps move to the new block's ports (a
mirror's port → `front`; a block the light passes → `front` where it enters, `back` where it
leaves; ValueError if not unique), and it keeps the old block's Raytatouille data. Store
`workflow.model_document(m, reg)` under `"workflow"` of the `.rttf` (section 2.2), never a socket
graph (`workflow.graph`, version 1: no branches, groups or sections in the editor). A grating in
transmission goes on through its back port `back_out`. Check before writing: no error in
`doc["diagnostics"]`, and `unroll(io.model_from_dict(doc["model"], reg), reg)` succeeds.

### 2.10 An adapter directly (plane waves on ports)

```python run needs=fouriergrating
import numpy as np
from rtt_fusion.adapters import fouriergrating as fga
from rtt_fusion.ports import PlaneWaves

cfg = {"dimension": "1D", "solver": "rcwa", "truncation": {"Nx": 0}, "period_um": {"x": 1.0},
       "materials": {"air": {"n": 1.0}, "glass": {"n": 1.5}},
       "superstrate": "air", "substrate": "glass", "layers": []}   # one interface air|glass
h = fga.prepare(fga.Structure(cfg), [0.55])
port = fga.front_port(h, 0.55)                     # Port(z=0, direction=+1, index 1, λ)
inc = PlaneWaves(port, np.array([0.0]), np.array([0.0]), np.array([[1.0 + 0j, 0.0]]))
out = fga.apply(h, inc)                            # {"front": reflected, "back": transmitted}
r = out["front"].field[0, 0]
print(r, out["front"].orders)                      # ≈ -0.2 (Convention A, phase at the port)
assert abs(r - (1 - 1.5) / (1 + 1.5)) < 1e-9
```

All adapters: `describe()`, `prepare(structure, wavelengths_um) -> Handle`, `apply(handle,
incident)`, `apply_many(handle, incidents)`, `estimate(handle)`; outputs `"front"` (reflected,
direction −1) and `"back"` (transmitted, +1).

### 2.11 Run a saved `.rttf` document

```python
import json
from rtt_fusion.graph import backend_rtt, embedded, io, unroll, workflow
from rtt_fusion.graph.execute import Executor

reg, ev = workflow.registry()
wf = json.load(open("set-up.rttf", encoding="utf-8"))["workflow"]
model = io.model_from_dict(wf["model"], reg)
graph = unroll(model, reg)
shared = {"rings": 30, "pixels": [256, 256]}
if any(n.type_id.startswith("rtt.") for n in graph.nodes.values()):
    import raytatouille as rt
    lib = rt.MaterialLibrary()
    for n in graph.nodes.values():
        if n.type_id == "rtt.source":
            embedded.load_catalogs(lib, n.params)     # glass catalogues stored in the document
    shared["materials"] = lib
ex = Executor(graph, reg, {**backend_rtt.EVALUATORS, **ev}, shared, available=workflow.available())
results = ex.results()          # {(node, socket): value} of every detector/analysis output
```


### 2.12 Actuators: one value for a stage

A stage of the setup – a table under an exposure head, a rotation mount, a focus drive – is a
`fusion.actuator`. Its value sets a free parameter of the Raytatouille system (`parameter`; within
the `min`/`max` of its row) and moves the blocks the stage carries (`moves`, "block.component" or
"block.component*factor"; dx dy dz in mm, rx ry rz in rad, in degrees with `unit` "deg") by
factor·(value − `zero`), as their pose offset `pose_by_<actuator>`. A carried block that replaced
a Raytatouille element keeps its own pose (`keep_pose`), so the move counts once.

```python
g.add(Node("head_x", "fusion.actuator", params={
    "value": 0.25, "parameter": "DX", "moves": "E1.dx, G1.dx, G2.dx, E2.dx"}))
g.add(Node("gap", "fusion.actuator", params={       # grating distance DP, nominally 8 mm
    "value": 10.5, "zero": 8.0, "parameter": "DP", "moves": "G2.dz, E2.dz"}))
```

The executor applies the actuators before a run; a meta block drives one through its input
`drive` (added to `value`): `g.connect(("sweep", "drive"), ("head_x", "drive"))`. A muted actuator
does nothing. Unknown parameters or blocks, an expression parameter or a value outside the range
are `exec.param`.

## 3 Block catalogue (generated)

Generated from the registry by `tools/gen_llm_reference.py`; do not edit by hand.
`python -m rtt_fusion.reference --blocks --live` prints it from the installed registry.

<!-- BEGIN GENERATED: block catalogue (python tools/gen_llm_reference.py) -->
48 block types. Per type: category and description; needs (optional packages); native = representations the evaluator computes in (the executor converts the rest at its ports); sockets as `name` in|out light:<accepted representations>[@side] or data:<type> (blocks of category source/domain/splitter/detector also get the data input `pose`, type drive); ports as name(in socket→out socket), the names `Model.connect` and branch steps use; through = output ← inputs it depends on; `param name type = default [unit] range of options – description`.

### analysis.camera_image
analysis: Irradiance image of a detector with many rays.
- needs: no evaluator in this package (planned type: `exec.no_evaluator`); native: – (no evaluator)
- sockets: `in` in light:GHPRS; `image` out data:result
- ports: in(in→·)
- param `rays` integer = 200000 range 1000… – rays per field and wavelength
- param `pixels` integer = 512 range 16…8192

### analysis.camera_noise
analysis: Camera signal with shot, dark, read and quantisation noise and saturation (linear model of EMVA 1288) from an irradiance image; a detection limit.
- needs: nothing (numpy); evaluator in `rtt_fusion.graph.camera` (linear camera model of EMVA 1288: shot, dark, read and quantisation noise, saturation); native: – (data block, no light)
- sockets: `irradiance` in data:result; `image` out data:result; `sigma` out data:result; `report` out data:result
- param `exposure_s` number = 0.001 [s] range 0… – exposure time
- param `wavelength_um` number = 0.55 [µm] range 1e-06… – photon energy h c/λ (the image keeps no wavelength)
- param `pixel_mm` numbers = [] [mm] – pixel size [p] or [pu, pv]; empty: the pixel of the image grid
- param `quantum_efficiency` number = 0.6 range 0…1 – total quantum efficiency η (fill factor included)
- param `full_well_e` number = 10000.0 [e⁻] range 1… – full-well capacity: the charge is clipped there
- param `read_noise_e` number = 5.0 [e⁻ rms] range 0… – read noise σ_r (normal)
- param `dark_current_e_s` number = 10.0 [e⁻/s] range 0… – dark current μ_I (Poisson, like the light)
- param `unit` choice = "electrons" of electrons|DN
- param `bits` integer = 12 range 1…32 – bit depth
- param `electrons_per_dn` number = 0.0 [e⁻/DN] range 0… – 1/K; 0: the full well fills the ADC range above the offset
- param `offset_dn` number = 0.0 [DN] range 0… – dark offset; a few σ_d/K keep the noise at zero light above 0 DN
- param `frames` integer = 1 range 1…100000 – independent frames averaged
- param `noise` choice = "sample" of sample|expectation – sample: one realisation from the seed; expectation: no random numbers
- param `seed` integer = 0 range 0… – seed of the realisation

### bindoptix.signal
analysis: Detected photon rate per receptor, spot, time and detector region (BindOptiX signal model from F, M, Q, B).
- needs: bindoptix (pure Python without its C++ core; `adapters.bindoptix`); evaluator in `rtt_fusion.graph.datanodes`; native: – (data block, no light)
- sockets: `excitation` in data:field_map; `response` in data:response_map; `dipoles` in data:Q; `occupancy` in data:occupancy; `rates` out data:result
- param `epsilon_per_molar_cm` number = 80000.0 [1/(M·cm)] range 0… – molar extinction coefficient at excitation
- param `quantum_yield` number = 0.9 range 0…1 – intrinsic quantum yield q₀ in the host medium
- param `excitation_um` number = 0.633 [µm] range 0…
- param `emission_um` number = 0.67 [µm] range 0…
- param `power_mw` number = 1.0 [mW] range 0… – incident power at the input port
- param `anchors_um` numbers = [[0.0, 0.0, 0.0]] [µm] – anchor (x, y, z) per spot of the occupancy, sensor frame; one triple for all spots
- param `regions` text = "" – label=region, … : detector regions of the response table bound to detectors (empty: the only region)
- param `port_irradiance_w_m2_per_mw` number = 0.0 [W/m² per mW] range 0… – irradiance at the spot per mW at the input port (0: the map is per mW already)
- param `port_irradiance_status` choice = "P" of L|K|P – L literature, K calibration, P placeholder
- param `port_irradiance_reference` text = "" – source of L or K

### bindoptix.time_loop
meta: Time loop of a biosensor: optics once per receptor state, images over time from BindOptiX's occupancy B (Σ f_s(t)·I_s).
- needs: nothing itself (meta block; its B from `data.occupancy` needs bindoptix); evaluator in `rtt_fusion.graph.time_loop`; native: – (data block, no light)
- sockets: `occupancy` in data:occupancy; `observe` in data:result; `results` out data:result
- through: results ← occupancy
- param `emitter` text = "" – emitter block whose state is varied (empty: the only one)
- param `collect` text = "" – observed output block.socket if nothing is linked to observe
- param `dark_states` text = "" – states without fluorophores, comma-separated (e.g. cell)
- param `measure` choice = "power" of peak|centre|power – measure of the images over time

### biooptomd.layer
data: Refractive-index profile n(z) (N) and dipole series per receptor state (Q, BioOptoMD's sensor frame) of a BioOptoMD run.
- needs: nothing; reads a run directory (`adapters.biooptomd.read_layer`, manifest `biooptomd-layer.json`); evaluator in `rtt_fusion.graph.datanodes`; native: – (data block, no light)
- sockets: `profile` out data:N; `dipoles` out data:Q
- param `directory` file = "" – BioOptoMD output; run directory with biooptomd-layer.json (or the manifest itself)

### data.field_map
data: Excitation field map F from a file (FieldMap; hp-FEM, BindOptiX).
- needs: bindoptix (reads the `raytatouille-result` file); native: – (data block, no light)
- sockets: `field_map` out data:field_map
- param `file` file = "" – raytatouille-result file

### data.occupancy
data: Occupancy B of the receptor states over time from a file (BindOptiX).
- needs: bindoptix (reads the `raytatouille-result` file); native: – (data block, no light)
- sockets: `occupancy` out data:occupancy
- param `file` file = "" – raytatouille-result file

### data.response_map
data: Emitter response table M from a file (EmitterResponseTable; hp-FEM).
- needs: bindoptix (reads the `raytatouille-result` file); native: – (data block, no light)
- sockets: `response_map` out data:response_map
- param `file` file = "" – raytatouille-result file

### display.beam
analysis: Display: the light at a block output (probe), intensity on its port plane.
- needs: nothing; fields on its input: fieldtracing; native: HR
- sockets: `in` in light:HR; `view` out data:result
- ports: in(in→·)
- through: view ← in
- param `title` text = "" – window title (default: the block name)
- param `pixels` integer = 128 range 16…2048
- param `margin` number = 0.1 range 0… – window margin

### display.height_map
analysis: Display: a height map (e.g. of an interferometric evaluation) in nm.
- needs: nothing; native: R
- sockets: `in` in data:height_map; `view` out data:result
- param `title` text = "" – window title (default: the block name)

### display.image
analysis: Display: an image result (camera, detector) in its own window.
- needs: nothing; native: R
- sockets: `in` in data:result; `view` out data:result
- param `title` text = "" – window title (default: the block name)

### display.plot
analysis: Display: curves of a sweep / optimisation, or profiles of an image.
- needs: nothing; native: R
- sockets: `in` in data:result; `view` out data:result
- param `title` text = "" – window title (default: the block name)

### emitter.dipole_layer
source: Fluorophores at a sensor surface (Q, N) emitting through a planar stack, near field and supercritical light included (S, one coherence group per emitter).
- needs: fieldtracing (the spectra carry a point-source sampling); evaluator in `rtt_fusion.graph.emitter`, physics in `couplings.dipole_layers`; native: S
- sockets: `dipoles` in data:Q; `profile` in data:N; `out` out light:S
- ports: out(·→out)
- param `center` point = [0.0, 0.0, 0.0] [mm] – point on the sensor surface under the emitters
- param `direction` point = [0.0, 0.0, 1.0] – direction of the collected light (away from the surface)
- param `up` point = [0.0, 1.0, 0.0] – fixes the in-plane axes
- param `collect` choice = "substrate" of substrate|solution – half-space the light is collected from
- param `wavelength_um` number = 0.67 [µm] range 0… – emission wavelength
- param `n_substrate` number = 1.52 range 1…
- param `n_solution` number = 1.333 range 1… – index above the surface (N's solvent if N is connected)
- param `layers` numbers = [] – rows (thickness nm, Re n, Im n) between substrate and surface, bottom-up (e.g. 50, 0.197, 3.44 for gold)
- param `state` text = "" – receptor state of Q (empty: the first)
- param `samples` integer = 20 range 1… – emitters drawn from Q (each a coherence group)
- param `seed` integer = 0
- param `height_nm` number = 5.0 [nm] range 0… – without Q: height of the one dipole above the surface
- param `dipole` point = [0.0, 0.0, 1.0] – without Q: orientation of the one dipole (sensor frame)
- param `power_w` number = 1.0 [W] range 0… – power a free dipole in the emitter's medium would emit
- param `na` number = 1.52 range 0… – largest n sin θ of the waves (default: up to grazing)
- param `n_theta` integer = 32 range 4…
- param `n_phi` integer = 48 range 8…
- param `distance` number = 0.01 [mm] range 0… – port plane in front of the surface along direction

### emitter.response_map
data: Emitter response table M of a planar stack for BindOptiX (decay, radiative and detected rates per height and detector region).
- needs: bindoptix (builds its EmitterResponseTable); physics in `couplings.dipole_layers`; native: – (data block, no light)
- sockets: `profile` in data:N; `response_map` out data:response_map
- param `wavelength_um` number = 0.67 [µm] range 0… – emission wavelength
- param `n_substrate` number = 1.52 range 1…
- param `n_solution` number = 1.333 range 1… – index above the surface (N's solvent if N is connected)
- param `layers` numbers = [] – rows (thickness nm, Re n, Im n) between substrate and surface, bottom-up (e.g. 50, 0.197, 3.44 for gold)
- param `heights_nm` numbers = [2.0, 5.0, 10.0, 20.0, 50.0] [nm] – heights of the emitters above the surface (increasing)
- param `regions` text = "camera=substrate:0:1.45" – name=substrate|solution:na_lo:na_hi, … – detector regions as bands of n sin θ

### fg.grating
splitter: Periodic sample (FourierGrating table): diffraction orders as channels.
- needs: `table`/`table_data` (Jones table): nothing for rays, the optional C++ extension `rtt_fusion._diffraction` speeds them up; `fouriergrating`/`config`: fouriergrating; H or S: fieldtracing and a configuration (a table turns fields and spectra into rays); native: HRS
- sockets: `in` in light:HRS@front; `out` out light:HRS@front; `back_out` out light:HRS@back; `drive` in data:drive; `drive` in data:drive
- ports: front(in→out); back(·→back_out)
- through: out ← in; back_out ← in
- param `drive` number = 0.0 [mm] – shift along the surface normal (set by a meta block's drive, e.g. a z-scan): moves the replaced surface, the solution stays
- param `table` file = "" – Jones table (raytatouille-result file); Check workflow stores it in the block (table_data) and clears the path
- param `fouriergrating` file = "" – FourierGrating configuration: the block builds its table around the rays (R) or computes every plane wave of a field (H); Check workflow stores it in the block (config) and clears the path
- param `config` data = {} – the FourierGrating configuration held by the block (before the file)
- param `table_data` data = {} – the Jones table held by the block (before the file)
- param `side` choice = "reflected" of reflected|transmitted – the orders at out (with a configuration); back_out always gives the transmitted orders
- param `orders` numbers = [] – orders to pass on; empty: all of the table
- param `n_in` number = 1.0 – index of the incident medium (R, built)
- param `sigma_step` number = 0.01 range 1e-05… – σ step of the table; spacing of the Jones table's nodes in the direction cosines σ = n·sin θ of the incident rays (cubic interpolation between them): smaller is more exact and needs more FourierGrating solves
- param `sigma_margin` number = 0.01 range 0… – σ margin of the table; how far the table reaches beyond the σ range of the incident rays
- param `point` point = [0.0, 0.0, 0.0] [mm]
- param `normal` point = [0.0, 0.0, 1.0]
- param `grating_vector` point = [1.0, 0.0, 0.0] – local x, ⟂ grooves
- param `field_transfer` choice = "exact" of exact|interpolated – exact: FourierGrating per plane wave; interpolated: from a verified sub-grid of the spectrum (1e-8), much faster for wide beams
- param `field_threshold` number = 1e-10 – plane waves below this share of the largest amplitude are left out (H)
- param `field_grid_max` integer = 1024 – at most this many grid points per axis for a field (H)

### fg.stack
domain: Layer stack (FourierGrating, exact per ray): coating, filter, mirror layers.
- needs: fouriergrating; H or S: also fieldtracing; native: HRS
- sockets: `front_in` in light:HRS@front; `front_out` out light:HRS@front; `back_in` in light:HRS@back; `back_out` out light:HRS@back
- ports: front(front_in→front_out); back(back_in→back_out)
- through: front_out ← front_in, back_in; back_out ← front_in, back_in
- param `fouriergrating` file = "" – FourierGrating configuration of the stack: homogeneous layers, listed from the substrate (back) upwards to the superstrate (front); Check workflow stores it in the block (config) and clears the path
- param `config` data = {} – the FourierGrating configuration held by the block (before the file)
- param `point` point = [0.0, 0.0, 0.0] [mm]
- param `normal` point = [0.0, 0.0, 1.0] – towards the front (superstrate)
- param `field_threshold` number = 1e-10 – plane waves below this share of the largest amplitude are left out (H)
- param `field_transfer` choice = "exact" of exact|interpolated – exact: FourierGrating per plane wave; interpolated: from a verified sub-grid of the spectrum (1e-8), much faster for wide beams
- param `field_grid_max` integer = 1024 – at most this many grid points per axis for a field (H)

### fusion.actuator
meta: Actuator: a stage that sets a system parameter and carries blocks along.
- needs: nothing (applied to the graph before a run, `rtt_fusion.graph.actuator`; its `parameter` needs a Raytatouille system); native: – (data block, no light)
- sockets: `drive` in data:drive
- param `value` number = 0.0 – position of the stage
- param `unit` choice = "mm" of mm|deg|rad|µm| – unit of the value; deg: rotations of the carried blocks in degrees
- param `parameter` text = "" – free parameter of the Raytatouille system set to the value, e.g. DX
- param `moves` text = "" – blocks carried along: block.component or block.component*factor, comma-separated (dx dy dz in mm, rx ry rz), e.g. G1.dx, G2.dx
- param `zero` number = 0.0 – value at which the carried blocks stand where the model puts them
- param `drive` number = 0.0 – added to the value (set by a meta block)

### fusion.condensed
domain: Condensed group (R29): plane-wave tables of its inner branches.
- needs: made by `unroll` from a group with `condense`; what its inner blocks need; S: fieldtracing; native: RS
- sockets: + dynamic (per node, from the import or `unroll`)

### fusion.convert
conversion: Conversion between representations (R → H, H ↔ G, G ↔ S, …).
- needs: fieldtracing for every real conversion (`exec.convert_unsupported` without it); native: HRS (`produces`: its output carries param `to`)
- sockets: `in` in light:GHPRST; `out` out light:GHPRST
- ports: in(in→·); out(·→out)
- through: out ← in
- param `to` choice = "H" of R|H|G|S|P

### fusion.particle
domain: Particle (CliffordBem BEM): backscattered light of a focused beam.
- needs: cliffordbem; S in or out: also fieldtracing; native: RS
- sockets: `in` in light:HRS; `out` out light:HRS
- ports: front(in→out)
- through: out ← in
- param `point` point = [0.0, 0.0, 0.0] [mm] – particle centre
- param `radius_um` number = 0.25 [µm] range 0…
- param `index` number = 1.5 – refractive index of the particle
- param `n_medium` number = 1.0 – index of the medium around it
- param `refinement` integer = 4 range 1…7 – icosphere level
- param `n_theta` integer = 40 range 4… – far-field quadrature
- param `n_phi` integer = 80 range 8…

### fusion.sum
splitter: Junction of unrolled branches: the sum of the light arriving at one state.
- needs: nothing (structural: the executor adds what arrives; made by `unroll`); native: – (no evaluator)
- sockets: + dynamic (per node, from the import or `unroll`)

### group
domain: Group (R28): a sub-model with variants; in the socket form it keeps the group's pose and exported parameters for the blocks inside.
- needs: nothing (structural: `unroll`/`flatten` resolve it into its blocks); native: – (no evaluator)
- sockets: + dynamic (per node, from the import or `unroll`)

### hpfem.bonded_part
data: Bonded part on an adhesive layer: stroke and deformation of its top under heating, adhesive shrinkage or a uniform temperature change (hp-FEM, axisymmetric).
- needs: hpfem ≥ 0.7 (boundary heat flux, axisymmetric heat conduction; ≥ 0.8 for modulated heating); evaluator in `rtt_fusion.graph.hpfem_thermoelastic`, adapter `adapters.hpfem_thermoelastic` (`radii`: a cylindrical part on an adhesive layer on the substrate, axisymmetric; loads heating, shrinkage, uniform temperature change; `motion` the stroke and residual of the part's top); native: – (data block, no light)
- sockets: `heating` in data:result; `shrinkage` in data:result; `height` out data:height_map; `residual` out data:height_map; `motion` out data:result; `temperature` out data:result; `temperature_map` out data:temperature_map; `profile` out data:result; `height_phase` out data:result; `report` out data:result
- param `part` data = {…} (see `registry.get(...).params`) – the cylindrical part on top: radius (mm), height (mm), conductivity (W/(m K)), expansion (1/K), youngs_modulus (Pa), poisson_ratio, heat_capacity (ρc, J/(m³ K); for modulated heating), shrinkage (linear free shrinkage s; > 0 shrinks; steady only; default 0)
- param `adhesive` data = {…} (see `registry.get(...).params`) – the adhesive layer under the part: thickness (mm; 0: the part sits on the substrate), radius (mm; 0: the part's), conductivity (W/(m K)), expansion (1/K), youngs_modulus (Pa), poisson_ratio, heat_capacity (ρc, J/(m³ K); for modulated heating), shrinkage (linear free shrinkage s; > 0 shrinks; steady only; default 0)
- param `substrate` data = {…} (see `registry.get(...).params`) – the substrate, a half space to the depth of the domain: conductivity (W/(m K)), expansion (1/K), youngs_modulus (Pa), poisson_ratio, heat_capacity (ρc, J/(m³ K); for modulated heating), shrinkage (linear free shrinkage s; > 0 shrinks; steady only; default 0)
- param `absorptance` number = 0.65 range 0…1 – share of the heating irradiance the part's top absorbs (1 − R); light beside the part is not absorbed
- param `spot_power` number = 0.01 [W] range 0… – power of a Gaussian heating spot on the part's axis (without a heating input); 0: no heating
- param `spot_radius` number = 0.05 [mm] range 1e-06… – 1/e² radius of the Gaussian heating spot (without a heating input)
- param `frequency` number = 0.0 [Hz] range 0… – modulation of the heating; 0: steady; > 0: amplitudes and phase lags (needs heat_capacity ρc everywhere; no shrinkage, no temperature_change)
- param `temperature_change` number = 0.0 [K] – uniform temperature change of the whole assembly against its stress-free state (e.g. < 0: cooled down from the curing temperature); steady only
- param `support` choice = "sliding" of sliding|clamped – bottom of the computed substrate block: sliding (u_z = 0; a substrate of one material expands freely like a half space) or clamped
- param `domain_radius` number = 0.0 [mm] range 0… – radius and depth of the computed domain (heat sink there); 0: 20 × the part (or the adhesive) and 100 × the spot
- param `order` integer = 3 range 1…8 – polynomial order
- param `cells_per_spot` integer = 12 range 2…200 – cells across the heated spot and across the part's top (the mesh grows away from them and is graded towards the edges and interfaces)
- param `points` integer = 101 range 3…2001 – grid of the outputs without a heating input (points per edge)
- param `size` number = 0.0 [mm] range 0… – edge of the output grid without a heating input; 0: 1.25 × the diameter of the part (or the adhesive)

### hpfem.grating
splitter: Periodic sample computed by hp-FEM (finite elements): diffraction orders as channels.
- needs: hpfem (builds its Jones table from the job, 2 FEM solves per node); evaluator in `rtt_fusion.graph.hpfem_grating`; H or S arrive as rays (fieldtracing for the conversion); native: R
- sockets: `in` in light:HRS@front; `out` out light:HRS@front; `back_out` out light:HRS@back; `drive` in data:drive; `drive` in data:drive
- ports: front(in→out); back(·→back_out)
- through: out ← in; back_out ← in
- param `drive` number = 0.0 [mm] – shift along the surface normal (set by a meta block's drive, e.g. a z-scan): moves the replaced surface, the solution stays
- param `job` file = "" – hp-FEM job (JSON, problem 'grating'): cell, mesh, materials, stack and solver; Check workflow stores it in the block (job_data) and clears the path
- param `job_data` data = {} – the hp-FEM job held by the block (before the file)
- param `side` choice = "reflected" of reflected|transmitted – the orders at out; back_out always gives the transmitted orders
- param `orders` numbers = [] – orders to pass on; empty: -1, 0, 1
- param `sigma_step` number = 0.01 range 1e-05… – σ step of the table; spacing of the Jones table's nodes in the direction cosines σ = n·sin θ of the incident rays (cubic interpolation between them); every node is 2 hp-FEM solves
- param `sigma_margin` number = 0.01 range 0… – σ margin of the table; how far the table reaches beyond the σ range of the incident rays
- param `max_nodes` integer = 400 range 16… – Most table nodes; a wider bundle stops with a message instead of starting this many hp-FEM solves
- param `point` point = [0.0, 0.0, 0.0] [mm] – top of the grating
- param `normal` point = [0.0, 0.0, 1.0]
- param `grating_vector` point = [1.0, 0.0, 0.0] – local x (the job's x), ⟂ lines

### hpfem.thermoelastic
data: Thermoelastic deformation of a laser-heated sample (hp-FEM, axisymmetric, steady or modulated; layers may shrink).
- needs: hpfem ≥ 0.7 (boundary heat flux, axisymmetric heat conduction; ≥ 0.8 for modulated heating); evaluator in `rtt_fusion.graph.hpfem_thermoelastic`, adapter `adapters.hpfem_thermoelastic` (steady or modulated, axisymmetric; input `heating` an irradiance Image or a Gaussian spot; input `shrinkage` an Image of the top layer's s; `interfaces` a list of HeightMap, `optical_path` Δ(OPL) of the transparent layers, `index_path` its part by the index alone – both for a layered sample's `rtt.section`); native: – (data block, no light)
- sockets: `heating` in data:result; `shrinkage` in data:result; `height` out data:height_map; `temperature` out data:result; `temperature_map` out data:temperature_map; `profile` out data:result; `height_phase` out data:result; `temperature_phase` out data:result; `interfaces` out data:height_maps; `interfaces_phase` out data:result; `optical_path` out data:height_map; `optical_path_phase` out data:result; `index_path` out data:height_map; `report` out data:result
- param `stack` data = […] (see `registry.get(...).params`) – layers from the top down: name, thickness (mm; 0 for the substrate, the last one), conductivity (W/(m K)), expansion (1/K), youngs_modulus (Pa), poisson_ratio, heat_capacity (ρc, J/(m³ K); for modulated heating), shrinkage (linear free shrinkage s, eigenstrain −s I; > 0 shrinks; steady only; default 0), refractive_index (n of a transparent layer; the leading layers, not the substrate) and thermo_optic (dn/dT, 1/K)
- param `absorptance` number = 0.65 range 0…1 – share of the heating irradiance the surface absorbs (1 − R)
- param `spot_power` number = 0.01 [W] range 0… – power of a Gaussian heating spot (without a heating input)
- param `spot_radius` number = 0.05 [mm] range 1e-06… – 1/e² radius of the Gaussian heating spot (without a heating input)
- param `frequency` number = 0.0 [Hz] range 0… – modulation of the heating; 0: steady; > 0: amplitudes and phase lags (every layer needs heat_capacity ρc)
- param `domain_radius` number = 0.0 [mm] range 0… – radius and depth of the computed domain (heat sink there); 0: 100 × the spot
- param `defects` data = [] – voids: [{depth, height, radius} in mm, optional filling conductivity W/(m K) and heat_capacity J/(m³ K)] – one cylinder on the axis below the spot (depth: of its top below the surface; conductivity 0: empty); empty: none
- param `order` integer = 3 range 1…8 – polynomial order
- param `cells_per_spot` integer = 12 range 2…200 – cells across the heated spot (the mesh grows outside)
- param `points` integer = 101 range 3…2001 – grid of the outputs without a heating input (points per edge)
- param `size` number = 0.0 [mm] range 0… – edge of the output grid without a heating input; 0: 6 × the spot radius

### material.curing
data: Curing of a light-curing polymer: dose → conversion (first order) → linear free shrinkage, pointwise from the irradiance image of the curing light (form model).
- needs: nothing (numpy); evaluator in `rtt_fusion.graph.curing` (form model #178 S2: dose E t → conversion p = p_max (1 − exp(−(D − D₀)/D_c)) → shrinkage s = s_max p/p_max; output `shrinkage` fits the input `shrinkage` of `hpfem.thermoelastic`); native: – (data block, no light)
- sockets: `irradiance` in data:result; `conversion` out data:result; `shrinkage` out data:result; `report` out data:result
- param `exposure_s` number = 10.0 [s] range 0… – exposure time
- param `characteristic_dose_mj_cm2` number = 100.0 [mJ/cm²] range 0… – characteristic dose D_c; p reaches (1 − 1/e) p_max at D₀ + D_c (placeholder: use the resin's data)
- param `threshold_dose_mj_cm2` number = 0.0 [mJ/cm²] range 0… – threshold dose D₀; no conversion below it (e.g. inhibitor used up first)
- param `max_conversion` number = 1.0 range 0…1 – final conversion p_max; conversion under an unlimited dose; 1: p counted from the end state
- param `final_shrinkage` number = 0.01 – final shrinkage s_max; free shrinkage at p = p_max (dimensionless; > 0 shrinks; placeholder)
- param `shrinkage_kind` choice = "linear" of linear|volumetric – final_shrinkage linear, or volumetric S_V (then s_max = S_V/3)
- param `intensity_exponent` number = 1.0 range 0… – intensity exponent a; effective dose E_ref (E/E_ref)^a t; 1: reciprocal (only E t counts)
- param `reference_irradiance_mw_cm2` number = 100.0 [mW/cm²] range 0… – reference irradiance E_ref; irradiance at which the effective dose is E t (unused for a = 1)

### meta.optimise
meta: Optimisation of one parameter for the extremum of a measure.
- needs: nothing; native: R
- sockets: `results` out data:result; `drive` out data:drive; `observe` in data:result
- through: results ← –
- param `parameter` text = "" – block.param or block.param[i], e.g. mirror.point[0]
- param `collect` text = "" – output to collect: block.socket, e.g. camera.image
- param `measure` choice = "peak" of peak|centre|power – measure of each result
- param `component` choice = "dz" of dx|dy|dz|rx|ry|rz – offset component when the drive goes into a block's pose input (mm, rad)
- param `bounds` numbers = [0.0, 1.0] – lower and upper bound
- param `goal` choice = "maximum" of maximum|minimum
- param `scan` integer = 9 range 3… – coarse scan before the search
- param `tolerance` number = 0.0 – 0: 1e−6 of the bounds

### meta.replicates
meta: Replicates: repeated with replicate values, images averaged.
- needs: nothing; native: R
- sockets: `results` out data:result; `drive` out data:drive; `observe` in data:result
- through: results ← –
- param `parameter` text = "" – block.param or block.param[i], e.g. mirror.point[0]
- param `collect` text = "" – output to collect: block.socket, e.g. camera.image
- param `measure` choice = "peak" of peak|centre|power – measure of each result
- param `component` choice = "dz" of dx|dy|dz|rx|ry|rz – offset component when the drive goes into a block's pose input (mm, rad)
- param `values` numbers = [] – replicate values (empty: 0 … count − 1)
- param `count` integer = 8 range 1…

### meta.sweep
meta: Sweep: a parameter over values, the output collected per value.
- needs: nothing; native: R
- sockets: `results` out data:result; `drive` out data:drive; `observe` in data:result
- through: results ← –
- param `parameter` text = "" – block.param or block.param[i], e.g. mirror.point[0]
- param `collect` text = "" – output to collect: block.socket, e.g. camera.image
- param `measure` choice = "peak" of peak|centre|power – measure of each result
- param `component` choice = "dz" of dx|dy|dz|rx|ry|rz – offset component when the drive goes into a block's pose input (mm, rad)
- param `values` numbers = [] – values (empty: start, stop, count)
- param `start` number = 0.0
- param `stop` number = 1.0
- param `count` integer = 11 range 1…

### optics.aplanatic_lens
domain: Ideal aplanatic lens (sine condition, Richards-Wolf illumination).
- needs: nothing (numpy/scipy); H or S on its links: fieldtracing; native: R
- sockets: `in` in light:HRS; `out` out light:HRS
- ports: in(in→·); out(·→out)
- through: out ← in
- param `point` point = [0.0, 0.0, 0.0] [mm]
- param `axis` point = [0.0, 0.0, 1.0]
- param `focal_length` number = 10.0 [mm]
- param `aperture_radius` number = 5.0 [mm]

### optics.beam_splitter
splitter: Plane beam splitter (Michelson / Linnik arrangement).
- needs: nothing (numpy/scipy); H or S on its links: fieldtracing; native: R
- sockets: `in` in light:HRS; `r` out light:HRS; `t` out light:HRS; `r_in` in light:HRS; `t_in` in light:HRS; `merged` out light:HRS
- ports: in(in→·); r(r_in→r); t(t_in→t); merged(·→merged)
- through: r ← in; t ← in; merged ← r_in, t_in
- param `point` point = [0.0, 0.0, 0.0] [mm]
- param `normal` point = [0.0, 0.0, -1.0]
- param `up` point = [0.0, 1.0, 0.0] – direction of the local v axis
- param `drive` number = 0.0 [mm] – shift along the normal
- param `r` number = 0.7071067811865476
- param `t` number = 0.7071067811865476

### optics.collimated_source
source: Collimated beam (plane wave per field angle and wavelength).
- needs: nothing (numpy/scipy); H or S on its links: fieldtracing; native: R
- sockets: `out` out light:HRS
- ports: out(·→out)
- param `center` point = [0.0, 0.0, 0.0] [mm]
- param `direction` point = [0.0, 0.0, 1.0]
- param `radius` number = 1.0 [mm] range 0…
- param `rings` integer = 20 range 1…
- param `wavelengths_um` numbers = [0.6328] [µm]
- param `field_angles_deg` numbers = [[0.0, 0.0]] [deg]
- param `irradiance` number = 1.0 [W/mm²]
- param `polarisation` point = [1.0, 0.0, 0.0] – field direction (elliptical: the major axis)
- param `ellipticity_deg` number = 0.0 [deg] range -45…45 – 0: linear; ±45: circular; > 0: the field turns from the polarisation towards direction × polarisation (S3 > 0, e^(−iωt))
- param `up` point = [0.0, 1.0, 0.0] – direction of the local v axis
- param `gaussian_waist` number = 0.0 [mm] range 0… – 0: uniform; > 0: Gaussian amplitude exp(−ρ²/w²)

### optics.detector
detector: Plane detector: coherent image (amplitudes per coherence group).
- needs: nothing (numpy/scipy); H or S on its links: fieldtracing; native: HRS
- sockets: `in` in light:HRS; `image` out data:result
- ports: in(in→·)
- through: image ← in
- param `point` point = [0.0, 0.0, 0.0] [mm]
- param `normal` point = [0.0, 0.0, -1.0]
- param `up` point = [0.0, 1.0, 0.0] – direction of the local v axis
- param `drive` number = 0.0 [mm] – shift along the normal
- param `half_size` numbers = [1.0, 1.0] [mm]
- param `pixels` numbers = [128, 128]

### optics.ideal_imaging
domain: Ideal aplanatic microscope (objective + tube lens, magnification M) for angular spectra (S), Richards–Wolf.
- needs: fieldtracing (point-source sampling of the image spectrum); evaluator in `rtt_fusion.graph.ideal_imaging`; native: S
- sockets: `in` in light:S; `out` out light:S
- ports: in(in→·); out(·→out)
- param `point` point = [0.0, 0.0, 0.0] [mm] – object point (on the axis, in the object plane)
- param `axis` point = [0.0, 0.0, 1.0]
- param `up` point = [0.0, 1.0, 0.0] – fixes the in-plane axes
- param `image_point` point = [0.0, 0.0, 200.0] [mm] – where the object point is imaged
- param `magnification` number = 40.0 range 0… – lateral magnification |M| (the image is inverted)
- param `na` number = 1.4 range 0… – object-side NA
- param `n_image` number = 1.0 range 1… – image-side index

### optics.interface
domain: Plane interface of two media (Fresnel, s and p).
- needs: nothing (numpy/scipy); H or S on its links: fieldtracing; native: R
- sockets: `front_in` in light:HRS@front; `front_out` out light:HRS@front; `back_in` in light:HRS@back; `back_out` out light:HRS@back
- ports: front(front_in→front_out); back(back_in→back_out)
- through: front_out ← front_in, back_in; back_out ← front_in, back_in
- param `point` point = [0.0, 0.0, 0.0] [mm]
- param `normal` point = [0.0, 0.0, -1.0]
- param `up` point = [0.0, 1.0, 0.0] – direction of the local v axis
- param `drive` number = 0.0 [mm] – shift along the normal
- param `n_front` number = 1.0 – index on the side the normal points to
- param `n_back` number = 1.5 – index behind

### optics.plane_mirror
domain: Plane mirror.
- needs: nothing (numpy/scipy); H or S on its links: fieldtracing; native: R
- sockets: `in` in light:HRS; `out` out light:HRS; `drive` in data:drive
- ports: front(in→out)
- through: out ← in
- param `point` point = [0.0, 0.0, 0.0] [mm]
- param `normal` point = [0.0, 0.0, -1.0]
- param `up` point = [0.0, 1.0, 0.0] – direction of the local v axis
- param `drive` number = 0.0 [mm] – shift along the normal
- param `reflectance_amplitude` number = -1.0

### optics.splitter
splitter: Lossless splitter with four ports (Stokes relations).
- needs: nothing (numpy/scipy); H or S on its links: fieldtracing; native: R
- sockets: `front_a_in` in light:HRS@front; `front_a_out` out light:HRS@front; `front_b_in` in light:HRS@front; `front_b_out` out light:HRS@front; `back_a_in` in light:HRS@back; `back_a_out` out light:HRS@back; `back_b_in` in light:HRS@back; `back_b_out` out light:HRS@back
- ports: front_a(front_a_in→front_a_out); front_b(front_b_in→front_b_out); back_a(back_a_in→back_a_out); back_b(back_b_in→back_b_out)
- through: front_a_out ← front_b_in, back_a_in; front_b_out ← front_a_in, back_b_in; back_a_out ← back_b_in, front_a_in; back_b_out ← back_a_in, front_b_in
- param `point` point = [0.0, 0.0, 0.0] [mm]
- param `normal` point = [0.0, 0.0, -1.0]
- param `up` point = [0.0, 1.0, 0.0] – direction of the local v axis
- param `drive` number = 0.0 [mm] – shift along the normal
- param `r` number = 0.7071067811865476
- param `t` number = 0.7071067811865476

### optics.thin_lens
domain: Paraxial thin lens (matrix optics, any incidence).
- needs: nothing (numpy/scipy); H or S on its links: fieldtracing; native: R
- sockets: `in` in light:HRS; `out` out light:HRS
- ports: in(in→·); out(·→out)
- through: out ← in
- param `point` point = [0.0, 0.0, 0.0] [mm]
- param `axis` point = [0.0, 0.0, 1.0]
- param `focal_length` number = 10.0 [mm]
- param `aperture_radius` number = 1000000000.0 [mm]

### rtt.detector
detector: Detector / camera: amplitudes within, intensities across coherence groups.
- needs: raytatouille; evaluators in `rtt_fusion.graph.backend_rtt.EVALUATORS`, not in `workflow.registry()` (section 2.9); H or S: also fieldtracing; native: HRS
- sockets: `in` in light:GHPRS; `image` out data:result; + dynamic (per node, from the import or `unroll`)
- ports: in(in→·)
- param `surface` text = ""
- param `pixels` integer = 512 range 16…8192 – pixels (long side)
- param `half_size` numbers = [] [mm] – image window [hu, hv]; empty: the detector aperture

### rtt.mirror
domain: Mirror (one surface, reflecting).
- needs: raytatouille; evaluators in `rtt_fusion.graph.backend_rtt.EVALUATORS`, not in `workflow.registry()` (section 2.9); native: R
- sockets: `in` in light:GHRS; `out` out light:GHRS; `drive` in data:drive; `height` in data:height_map; `temperature` in data:temperature_map; + dynamic (per node, from the import or `unroll`)
- ports: front(in→out)
- through: out ← in
- param `surface` text = ""
- param `offset` point = [0.0, 0.0, 0.0] [mm] – shift of the elements of the block (Raytatouille backend)
- param `drive` number = 0.0 [mm] – shift along the surface normal (set by a phase shifter's drive)
- param `height_offset` point = [0.0, 0.0] [mm] – where the centre of a height map at the input height (and of a temperature map at the input temperature) lies on the surface (local x, y)
- param `height_outside` choice = "zero" of zero|edge – the height beyond the map: 0 or the value at its edge
- param `thermoreflectance` number = 0.0 [1/K] – thermoreflectance coefficient C_TR: R = R0 (1 + C_TR ΔT) with the temperature map at the input temperature (magnitude; 0: off)
- param `thermoreflectance_phase` number = 0.0 [rad/K] – change of the reflection phase with the temperature C_φ: r → r e^(i C_φ ΔT), the same phase at every wavelength (a positive C_φ delays the wave like a longer path; 0: off)

### rtt.part.detector
detector: Raytatouille detector (a new element).
- needs: raytatouille; evaluators in `rtt_fusion.graph.backend_rtt.EVALUATORS`, not in `workflow.registry()` (section 2.9); H or S: also fieldtracing; native: HRS
- sockets: `in_in` in light:HRS@front; `image` out data:result
- ports: in(in_in→·)
- through: image ← in_in
- param `rtt_new` data = {…} (see `registry.get(...).params`) – the Raytatouille element (pose, surfaces, glass)

### rtt.part.lens
domain: Raytatouille lens (a new element).
- needs: raytatouille; evaluators in `rtt_fusion.graph.backend_rtt.EVALUATORS`, not in `workflow.registry()` (section 2.9); native: R
- sockets: `front_in` in light:HRS@front; `front_out` out light:HRS@front; `back_in` in light:HRS@back; `back_out` out light:HRS@back
- ports: front(front_in→front_out); back(back_in→back_out)
- param `rtt_new` data = {…} (see `registry.get(...).params`) – the Raytatouille element (pose, surfaces, glass)

### rtt.part.mirror
domain: Raytatouille mirror (a new element).
- needs: raytatouille; evaluators in `rtt_fusion.graph.backend_rtt.EVALUATORS`, not in `workflow.registry()` (section 2.9); native: R
- sockets: `front_in` in light:HRS@front; `front_out` out light:HRS@front
- ports: front(front_in→front_out)
- param `rtt_new` data = {…} (see `registry.get(...).params`) – the Raytatouille element (pose, surfaces, glass)

### rtt.part.splitter
splitter: Raytatouille beam splitter (a new element).
- needs: raytatouille; evaluators in `rtt_fusion.graph.backend_rtt.EVALUATORS`, not in `workflow.registry()` (section 2.9); native: R
- sockets: `front_a_in` in light:HRS@front; `front_a_out` out light:HRS@front; `front_b_in` in light:HRS@front; `front_b_out` out light:HRS@front; `back_a_in` in light:HRS@back; `back_a_out` out light:HRS@back; `back_b_in` in light:HRS@back; `back_b_out` out light:HRS@back
- ports: front_a(front_a_in→front_a_out); front_b(front_b_in→front_b_out); back_a(back_a_in→back_a_out); back_b(back_b_in→back_b_out)
- param `rtt_new` data = {…} (see `registry.get(...).params`) – the Raytatouille element (pose, surfaces, glass)

### rtt.part.stop
domain: Raytatouille stop (a new element).
- needs: raytatouille; evaluators in `rtt_fusion.graph.backend_rtt.EVALUATORS`, not in `workflow.registry()` (section 2.9); native: R
- sockets: `front_in` in light:HRS@front; `front_out` out light:HRS@front; `back_in` in light:HRS@back; `back_out` out light:HRS@back
- ports: front(front_in→front_out); back(back_in→back_out)
- param `rtt_new` data = {…} (see `registry.get(...).params`) – the Raytatouille element (pose, surfaces, glass)

### rtt.section
domain: Sequential surfaces of a Raytatouille system (e.g. an objective, or a layered sample: interfaces and index path of transparent layers).
- needs: raytatouille; evaluators in `rtt_fusion.graph.backend_rtt.EVALUATORS`, not in `workflow.registry()` (section 2.9); native: R
- sockets: `front_in` in light:GHPRST@front; `back_out` out light:GHPRST@back; `back_in` in light:GHPRST@back; `front_out` out light:GHPRST@front; `drive` in data:drive; `interfaces` in data:height_maps; `index_path` in data:height_map; + dynamic (per node, from the import or `unroll`)
- ports: front(front_in→front_out); back(back_in→back_out)
- through: back_out ← front_in; front_out ← back_in
- param `location` text = "" – node of the Raytatouille model tree
- param `offset` point = [0.0, 0.0, 0.0] [mm] – shift of the elements of the block (Raytatouille backend)
- param `drive` number = 0.0 [mm] – shift along the surface normal (set by a phase shifter's drive)
- param `height_offset` point = [0.0, 0.0] [mm] – where the centres of the maps at the inputs interfaces and index_path lie on the surfaces (local x, y)
- param `height_outside` choice = "zero" of zero|edge – the height beyond the map: 0 or the value at its edge
- param `layer_bottom` text = "" – layered sample: the surface below the transparent layers, where a pass through them ends or starts (index_path); empty: the second surface

### rtt.source
source: Field points, wavelengths, polarisation of a system (coherence groups); each group with the power factor w_λ·w_field of the system's weights.
- needs: raytatouille; evaluators in `rtt_fusion.graph.backend_rtt.EVALUATORS`, not in `workflow.registry()` (section 2.9); native: R
- sockets: `out` out light:GHPRS
- ports: out(·→out)
- param `system` file = "" – Raytatouille system
- param `fields` text = "" – field indices; empty: all
- param `wavelengths` text = "" – wavelength indices; empty: all
- param `gaussian_waist` number = 0.0 range 0… – Gaussian illumination exp(−ρ²/w²) of this source, w relative to the pupil radius (a laser; #176); 0: the run's setting (default uniform)
- param `fibre_core_radius` number = 0.0 [mm] range 0… – end of a multimode fibre at every field point (#205): core radius; the image is then the irradiance from ray hits; 0: point sources
- param `fibre_na` number = 0.22 range 0…1 – numerical aperture of the fibre (directions evenly filled)
- param `fibre_rays` integer = 100000 range 100… – rays per field point and wavelength of a fibre source
- param `rtt_system` data = {} – settings of the system
- param `rtt_tree` data = {} – tree nodes no block owns
- param `rtt_paths` data = [] – order and keys of the paths
- param `rtt_catalogs` data = [] – glass catalogue files
- param `rtt_catalog_data` data = [] – glass catalogues (stored)

### rtt.splitter
splitter: Beam splitter: splits into channels, combines coherently per group.
- needs: raytatouille; evaluators in `rtt_fusion.graph.backend_rtt.EVALUATORS`, not in `workflow.registry()` (section 2.9); native: R
- sockets: `in` in light:GHRS; `r` out light:GHRS; `t` out light:GHRS; `r_in` in light:GHRS; `t_in` in light:GHRS; `merged` out light:GHRS; `drive` in data:drive; + dynamic (per node, from the import or `unroll`)
- ports: in(in→·); r(r_in→r); t(t_in→t); merged(·→merged)
- through: r ← in; t ← in; merged ← r_in, t_in
- param `surface` text = ""
- param `offset` point = [0.0, 0.0, 0.0] [mm] – shift of the elements of the block (Raytatouille backend)
- param `drive` number = 0.0 [mm] – shift along the surface normal (set by a phase shifter's drive)
<!-- END GENERATED: block catalogue -->

## 4 Public API by module

Signatures abbreviated; `reg` = `NodeTypeRegistry`; (g) = re-exported by `rtt_fusion.graph`.
`rtt_fusion`: `__version__`, `reference(section=None) -> str` (this file or one section).

### 4.1 rtt_fusion.graph.model (g)

- `Graph(nodes={}, links=[], meta={})`: `add(node)`, `remove(id)`, `connect(source, target,
  transport="auto") -> Link`, `disconnect(link)`, `set_transport(link, t) -> Link`,
  `insert_on_link(link, node, in_socket, out_socket)`, `replace_node(id, new, socket_map)`,
  `set_muted(id, muted=True)`, `node(id)`, `links_from(id, socket=None)`, `links_to(...)`,
  `unique_id(stem)`. `GraphError` for bad edits (checks are separate: `validate`).
- `Node`, `Link(source, target, transport)` (frozen), `NodeType`, `ParamSpec(name, type, default,
  unit, minimum, maximum, options, group, label, description)` (`type`: number, integer, boolean,
  choice, text, file, files, numbers, point, entity, data), `SocketSpec`, `PortSpec(name,
  in_socket, out_socket, side, label)`, `PortFrame`, `Category`, `Direction`, `SocketKind`;
  helpers `light_in(name, accepts="RHGSTP", side, label)`, `light_out`, `data_in(name, type)`,
  `data_out`; constants `LIGHT_REPRESENTATIONS`, `DATA_TYPES`, `TRANSPORTS`.

### 4.2 rtt_fusion.graph.registry (g)

- `builtin_registry() -> reg` (rtt.*, fusion.convert/sum/condensed, group, analysis/data stubs;
  no optics). `reg.add(t)`, `reg.get(id)`, `id in reg`, `reg.types(category=None)` (sorted),
  `reg.add_adapter(describe, type_id=None)`; `node_type_from_describe(describe)`.

### 4.3 rtt_fusion.graph.workflow (front-end facade)

- `registry() -> (reg, evaluators)`: built-in types plus `OPTIONAL_MODULES` (optics, condense,
  grating, stack, particle, meta, display, conversion); evaluators of those (not `rtt.*`).
- `available() -> frozenset` executable representations ({R} or {R, H, S}).
- `checked(graph, reg, evaluators=None) -> (diagnostics: list[dict], plan: dict)`.
- `native_of(graph, evaluators=None)`, `produces_of(graph, evaluators=None)`: planner callbacks.
- `catalogue(reg) -> list[dict]` (block library: type, category, description, sockets, params,
  through, ports).
- `model_document(model, reg, describe=None, keep_fields=None, providers=None, recorded=None)
  -> {"model", "types", "diagnostics", "plan", "providers"}`.
- `connection_plan(graph, model, reg, plan)`, `with_used(plan, used, graph=None, model=None,
  reg=None)`, `model_id("x@2") -> "x"`, `embed_files(model|graph)` (file contents into blocks),
  `kept_fields(document)`, `block_states(raw, model_ids)`.

### 4.4 rtt_fusion.graph.execute

- `Executor(graph, reg, evaluators, shared=None, available=frozenset("R"), cache=None,
  environment=None, operators=None)`: `check()`, `evaluate(node, socket)`, `results() ->
  {(node, socket): value}`, `status(wanted=None) -> {node: up to date}`, `needed(wanted)`,
  `native(id)`, `produces(id)`; attributes `plan`, `context`, `cache`, `operators`, `calls`.
- `Context`: `graph`, `shared` (settings, section 2.9), `log: list[str]`, `plan`, `used`,
  `evaluators`, `registry`, `evaluate(node, socket)` (for meta blocks), `progress(part, text)`,
  `on_node(id)`, `operators`; `report(part, text)`, `span(a, b)`.
- `ExecutionError(code, message, location)` (`.code`, `.location`); `ResultCache(limit_bytes=1 GiB)`
  (LRU, `warnings`); `EXECUTABLE`={R}, `WITH_FIELDS`={R,H}, `WITH_SPECTRA`={R,H,S};
  `Evaluator = Callable[[Context, Node, str, dict], Any]`; `produced_by(node, evaluators)`.
- `rtt_fusion.graph.ray_paths.ray_paths(graph, reg, evaluators, shared, detectors=None,
  min_power=0.0) -> (list[RayPath], log)`: rays to draw, from the sources to the detectors, also
  through blocks of other kinds (gratings, stacks): the detectors computed node-wise with R only,
  every Raytatouille trace recorded and the pieces joined by ray (`source_xy`, coherence key, the
  bundle's `path`). `RayPath(path, field, wavelength_um, points (n, k, 3) NaN after a loss,
  power)`; `min_power`: leave out bundles weaker than that share of the strongest through the same
  block. Lower-level: `recording()`, `note(bundle, points, rows, owner)`, `joined(pieces)`.

### 4.5 rtt_fusion.graph.planner (g: plan, Plan, Requirements)

- `plan(graph, reg, Requirements(...)) -> Plan`; `Plan.representations`, `.reasons`,
  `.conversions` (`Conversion(node, in_socket, out_socket, operators)`, `.chain` e.g. "RHS"),
  `.paths`, `.diagnostics`, `.cost`, `.ok`, `.representation(link)`, `.to_dict()`;
  `link_key(link)`; `OPERATORS`, `CHAINS`, `REPRESENTATION_COST`, `PREFERENCE`, `NATIVE_ONLY`.

### 4.6 rtt_fusion.graph.topology (g)

- `Model`: `add`, `connect(a, b, transport="auto", transport_back=None)`, `branch(name,
  *steps)` (steps as `Step` or tuples), `connection_at(end)`; fields `nodes`, `connections`,
  `links`, `branches`, `groups`, `observe_branch`, `meta`.
- `Connection`, `Step`, `Branch`, `Group(variants, active, condense=None).add_to(model, node)`,
  `Variant(model, ports, params)`; `ModelError(diagnostics)`.
- `unroll(model, reg) -> Graph`, `flatten(model, reg)`, `validate_model(model, reg)`,
  `connection_diagnostics(model, reg)`, `node_ports(node, reg)`, `port_frames(model, reg)`,
  `set_variant(model, group_id, name)`, `section_to_group(model, node_id)`,
  `model_from_graph(graph, reg)`.

### 4.7 rtt_fusion.graph.validate (g: validate, errors, find_cycle, replace_block, Diagnostic)

- `validate(graph, reg) -> list[Diagnostic(code, severity, message, location)]`,
  `errors(diags)`, `find_cycle(graph, reg)`, `replace_block(graph, reg, node_id, new)`,
  `node_sockets(node, reg)`, `node_through(node, reg)`.

### 4.8 rtt_fusion.graph.io (g: dumps, loads, save, load, model_to_dict, model_from_dict)

- v1 `to_dict(graph)`, `from_dict(d)`, `dumps`, `loads`, `save(graph, path)`, `load(path)`;
  v2 `model_to_dict(model)`, `model_from_dict(d, reg)` (reads v1 too); `FORMAT`, `VERSION`=1,
  `MODEL_VERSION`=2, `TYPE_ALIASES`.

### 4.9 Light: graph.light, graph.field, graph.spectrum, graph.imaging

- `light`: `RayBundle(key, wavelength_um, position, direction, opl, amplitude, source_xy, alive,
  irradiance=1, path=(), jones=None, prt=None, source_cos=1, source_frame=None, index=1,
  source_index=1, branch=None)`: `.size`, `.k0`, `.field_direction()`, `.field_vectors()`,
  `.evolve(**changes)`; `CoherenceKey`; `Plane(origin, normal, u, v)`, `Plane.make(origin,
  normal, up)`, `plane.intersect(bundle) -> (moved, uv)`; `split_field`, `split_along`,
  `physical_split`, `rotation_between`, `concat`.
- `field` (fieldtracing): `FieldBundle(key, plane, field, path, branch)`; `rays_to_field(bundle,
  plane=None)` (one field of all samples), `rays_to_fields(bundle, plane=None)` (one field per
  sheet of a folded ray map – the conversions R -> H on links and at detectors use it),
  `field_to_rays(fb)`, `field_power(fb)`, `propagate_to(fb, plane, window=None,
  tolerance=None) -> (fb, notes)`, `field_image(fields, plane, hu, hv, nx, ny, log=None,
  progress=None, tolerance=None) -> Image`, `port_plane(bundle)`, `field_tolerance(shared)`,
  `FieldError`.
- `spectrum` (fieldtracing): `SpectrumBundle(key, plane, waves, path, branch, support)`
  (`.continuous`, `.refractive_index`, `.wavelength_um`, `.k0`); `field_to_spectrum(fb,
  method="auto", tolerance=None, notes=None, max_points=1024)`, `spectrum_to_field(sb, notes)`,
  `rays_to_spectrum(bundle, plane=None, tolerance=None, notes=None)`, `spectrum_to_rays(sb,
  notes)`, `propagate(sb, plane, notes)` (exact, in the spectrum), `spectrum_image(spectra,
  fields, plane, hu, hv, nx, ny, ...)`, `spectrum_power(sb)` (W), `overlapping_orders(spectra)`,
  `SupportError`; constants `SUM_BUDGET`, `SUM_BLOCK`, `CUT_WARNING`, `MIN_FRESNEL`.
- `imaging`: `Image(values, extent, ray_power, groups, note)` (`.power`, `.pixel_area`),
  `coherent_image(bundles, plane, hu, hv, nx, ny)` (R, vectorial since R32).

### 4.10 Block modules (`EVALUATORS`; `register(reg) -> evaluators` adds the types)

- `optics` (evaluators `source`, `mirror`, `beam_splitter`, `thin_lens`, `aplanatic_lens`,
  `interface`, `splitter`, `detector`; `hexapolar(rings)` pupil points).
- `grating`: `grating(ctx, node, socket, inputs)`, `load_table(path)`, `table_from_document(doc)`,
  `split_prt`; `stack`: `stack(...)`, `stack_config(config, from_back=False)`; `particle`:
  `particle(...)`, `ray_powers(bundle, alive)`, `rays_to_spectrum`, `spectrum_to_rays`,
  `OUT_WAVELENGTHS`; `condense`: `build_table`, `apply`, `condensed_node`; `conversion`:
  `convert`, `produces`; `meta`: `MetaResult(parameter, values, results, measures, measure,
  mean, best)`, `measure_of(result, measure)`, `MEASURES`; `display`: `View(kind, title, image,
  curves, x_label, y_label, unit)`, `Curve(name, x, y)`.
- `backend_rtt`: `EVALUATORS` (rtt.source/section/splitter/mirror/detector, rtt.part.*),
  `detector`, `foreign_blocks`.
- `importer` (g: `model_from_raytatouille`, `graph_from_raytatouille`, `new_system`,
  `add_raytatouille(model, system, prefix)`), `system_from_model(model, source=None)`,
  `system_from_graph(graph, source=None)`, `node_sources(nodes, branches)`, `NEW_SYSTEM`; `parts.PARTS`,
  `parts.prepare_parts(nodes)`.
- `pose`: `Isometry(rotation, translation)` (`from_pose`, `@`, `inverse`, `point`, `vector`),
  `rotation_xyz`, `angles_xyz`, `placement(node)`, `posed(node)`, `offset_of`, `COMPONENTS`.
- `embedded`: `FILE_PARAMS`, `embed_files(model)`, `embed_nodes(nodes)`, `load_catalogs(lib,
  params)`. `remote`: `BlockProvider(types, evaluators, prepare=None)` (`catalogue()`,
  `handle(request)`), `register_remote(reg, catalogues, call, root, local=None)`, `remote_types`.

### 4.11 Ports, adapters, couplings, data

- `rtt_fusion.ports`: `Port(z, direction ±1, index, wavelength_um)` (`.k0`, `.kz(kx, ky)`),
  `GriddedField(port, dx, dy, field (ny, nx, 2))`, `PlaneWaves(port, kx, ky, field (N, 2),
  orders=None, solid_angle=None)` (`.ez()`, `.power_density()`), `to_plane_waves(g, threshold)`,
  `to_gridded(s, nx, ny, dx, dy)`, `power(g)`, `spectrum_power(s, cone_na=None)`.
- `rtt_fusion.adapters.<fouriergrating|cliffordbem|specklebem|hpfem|bwpm>` (section 2.10);
  `Structure` per adapter (FourierGrating: `Structure(config)`; CliffordBem: `Structure(mesh,
  eps_particle, n_background, center_mm, z_front_mm, z_back_mm, tol)`); `front_port`,
  `back_port`; CliffordBem/SpeckleBem `scatter`, `scattered_plane_waves`; `adapters.biooptomd`
  (`read_profile_csv`, `profile_layers`, `stack_along_z`, `dipoles_from_tracker`; run directory
  `read_layer(path) -> Layer(profile, dipoles, source)`, `write_layer(dir, profile, dipoles)`,
  manifest `biooptomd-layer.json`; Q = `DipoleSeries(series={state: (n_rep, n_frames, 7) nm},
  dt_ps)` in BioOptoMD's sensor frame, `.in_rtt_frame(state, surface_z_mm, light_from)`);
  `adapters.bindoptix` (`read(port, path)` for `field_map`/`response_map`/`occupancy`,
  `bind_regions(text, regions)`, `signal(...) -> SignalResult(times_s, spots, labels, rates)`;
  needs `bindoptix`, pure Python without its core).
- `couplings.jones_table`: `JonesTable(orders, side, wavelengths_um, sigma_x, sigma_y,
  period_um, n_in, n_out, jones)`, `build_table(handle, wavelengths_um, sigma_x, sigma_y,
  orders, side)`, `point_table`, `direct_jones`, `jones_many`, `interpolate(table, order, λ, σx,
  σy, method="cubic")`, `near_rayleigh_anomaly`, `prt_matrix`, `prt_many`.
  `couplings.grating_table`: `order_efficiencies`, `with_efficiencies(system, surface_id,
  table)`. `couplings.focus.richards_wolf(port, na, focus_mm, ...) -> PlaneWaves`.
- `couplings.dipole_layers` (K5a): `Stack(n_bottom, layers=((n, t_mm), …) bottom-up, n_top,
  z_bottom)`; `rates(stack, λ_um, z0_mm, p, na=0) -> Rates(total, up, down, collected, na,
  .absorbed)` normalised to the free dipole in the emitter's medium (total: Chance–Prock–Silbey);
  `angular_spectrum(stack, λ_um, z0, p, theta, phi, side='bottom'|'top') -> (N, 3)` A per solid
  angle, supercritical light included. Emitter in a lossless medium; indices may be complex.
  `angular_spectrum_grid(stack, λ, z0, theta, phi, side) -> (3 dipoles, Nθ, Nφ, 3)`,
  `free_power(stack, λ, z0)`, `band_power(stack, λ, z0, p, side, na_lo, na_hi)`. Blocks
  `emitter.dipole_layer` (K5b): Q/N → S per emitter; `emitter.response_map` (K5d): stack →
  BindOptiX `EmitterResponseTable` (`adapters.bindoptix.response_table`, `response_tensors`,
  `parse_regions`: "name=substrate|solution:na_lo:na_hi, …", bands must not overlap).
- `rtt_fusion.convert`: `hemisphere(n_theta, n_phi, forward)`, `far_field_to_spectrum(...)`;
  `phasespace`: `field_to_packets`, `coupling_into_gaussian_mode`; `portdata.write(value,
  folder) -> handle`, `portdata.read(handle, folder)` (values as JSON + .npy);
  `results.to_json(type, data)`, `load_json(text)`, `encode`, `decode` (`raytatouille-result`).

## 5 Diagnostics and log lines

`Diagnostic.severity` "error" stops a run (`Executor.check` raises `ExecutionError(code, ...)`);
"warning" does not. `location`: node id, `"node.socket"` or a link key `"a.s -> b.t"`.

### 5.1 Graph checks (`validate`, `validate_model`, `connection_diagnostics`)

| Code | Meaning | Fix |
|---|---|---|
| graph.node_type_unknown | type id not in the registry | use `workflow.registry()`; register the module / plugin |
| graph.provider_missing | (document) type from a plugin that is not loaded | install/start that plugin |
| graph.socket_unknown | link names a missing socket | see section 3 for socket names |
| graph.link_direction | link not output → input | swap source/target |
| graph.kind_mismatch | light linked to data | link light to light, data to data |
| graph.data_type_mismatch | data types differ | match the data type |
| graph.no_common_representation | sockets share no representation | insert `fusion.convert` |
| graph.transport_unsupported | fixed transport not accepted by both sockets | choose one both accept or "auto" |
| graph.input_multiple | several links into one input | one link per input; in a model, branches + `fusion.sum` |
| graph.cycle | feedback loop on socket level | use branches (model) or a meta block |
| graph.socket_duplicate | a block has two sockets of one name (an input and an output) | rename one in the block's plugin |
| graph.param_unknown (warning) | param not in the type (typo!) | check `reg.get(type).params` |
| graph.detector_unconnected (warning) | detector without light | connect it |
| graph.no_branch | model with light blocks but without branches / detector no branch ends at | `model.branch(...)` |
| graph.branch_impossible | step not possible (port, connection, source→detector) | fix ports/connections of the step |
| graph.branch_duplicate | two branches with one name or the same steps | rename / drop |
| graph.port_unknown, graph.port_links | unknown port; several connections at one port | ports in section 3; split in blocks |
| graph.group_variant, _ports, _params, _branch | group inconsistent | same exported ports/params in all variants; inner branch names |
| graph.branch_backend | step through a Raytatouille block no system path makes | fix the branch or the system |
| graph.observer_ambiguous | observed node has several copies | give the link a `branch` |
| graph.port_facing, graph.port_behind, graph.port_medium | connected ports do not face / one behind the other / different media | fix `point`/`normal`/indices/pose |
| graph.port_aperture, _near_field, _tilt (warnings) | apertures miss; ports closer than 10 λ (evanescent fields lost); tilt > 1e-6 rad on an H connection (resampled) | check geometry |
| graph.file_unreadable, graph.file_external (warnings) | file param unreadable / CAD layer file stays outside | store content in `config`/`table_data` (`workflow.embed_files`) |

### 5.2 Planner (`plan.*`)

| Code | Meaning | Fix |
|---|---|---|
| plan.representation_unavailable | fixed transport not in `available` | pass `available=workflow.available()`; install fieldtracing |
| plan.no_representation | no admissible representation on a link (reasons listed) | other transport, conversion block |
| plan.no_operator | no conversion chain between two representations | change transports |
| plan.incoherent_merge (warning) | paths arrive without phase (P) | avoid P |
| plan.paths_truncated (warning) | > `max_paths` fusion paths | raise `Requirements.max_paths` |
| plan.no_output (warning) | no detector/analysis output | add a detector |

### 5.3 Execution (`ExecutionError.code`)

| Code | Meaning | Fix |
|---|---|---|
| exec.transport_unsupported | fixed transport the executor cannot run | `Executor(..., available=workflow.available())` |
| exec.no_evaluator | no evaluator for the type | add `backend_rtt.EVALUATORS` (rtt.*), the module's `register`, or the plugin |
| exec.socket_unknown, exec.cycle | bad output name; cycle (also a meta block observing itself) | names from section 3 |
| exec.param | invalid parameter (e.g. polarisation along the beam, grating without table/config) | fix params |
| exec.data | a data file of a data block is missing or invalid (e.g. BioOptoMD manifest, shape of a dipole series) | the message names file and field |
| exec.field | H conversion/propagation not admissible (caustic at the port, tilted planes, …) | move the port plane, other transport |
| exec.spectrum_support | continuous spectrum without sampling cannot become H or R (behind `fusion.condensed`) | keep S up to an S-native detector |
| exec.mixed_representations | rays and fields on one detector input | same transport on all links into it |
| exec.convert_unsupported | `fusion.convert` to G/P, or fieldtracing missing | to R/H/S; install fieldtracing |
| exec.solver | solver missing or failed (FourierGrating, CliffordBem) | install it; check config |
| exec.grating_range | wavelength outside the Jones table | wider table / configuration |
| exec.particle | too few rays reach the particle, or rays not towards it | aim the focus at `point` |
| exec.condense | group not laterally invariant/isotropic, probe lost, σ too large | lower `sigma_max`; don't condense lenses |
| exec.meta, exec.display | meta block without executor / no measure; display without input | link the observed output |
| exec.no_system, exec.system, exec.compile | Raytatouille: no system; generated system invalid; does not compile (missing glass catalogue) | `shared["system"]`, `shared["materials"]` with the AGF catalogue |
| exec.aiming, exec.branch, exec.split, exec.no_surface, exec.pose | Raytatouille paths cannot be aimed / followed / split; unknown surface or tree node | fix the system or the branch |
| exec.remote | a block of another process failed | see provider log |

### 5.4 Log lines (`Executor.context.log`, warnings, prefixed with the link key)

- `exec.spectrum_cut: <share> of the power left out of the spectrum (...)` – evanescent or
  backward waves dropped (> `CUT_WARNING` = 1e-6); move the port, smaller NA.
- `exec.spectrum_rays: ...` – S → R of a bundle narrower than 10 λ, or diffraction orders whose
  spectra overlap (rays lose their interference); keep S to the detector.
- Informational: `H -> S by the PFT, N waves`, `H -> S by an FFT on n×n points`, `S -> H by the
  inverse PFT/FFT`, `H propagation d mm by <method> (...)`, `image from the sum of N plane waves`,
  `the sum of N waves would alias ... – S -> H`, `field converted to rays (the table is for rays)`,
  `CliffordBem operator prepared`. `Image.note`: too few pixel centres covered (spot smaller
  than the pixels or outside the window) – adjust `half_size`/`pixels`.
- Front ends may add their own `check.*` codes (Raytatouille Fusion: `check.no_evaluator` =
  `exec.no_evaluator` reported at check time).

## 6 Gotchas and performance

### 6.1 Gotchas

1. `Executor(...)` runs only R by default: pass `available=workflow.available()` for H/S, else
   fixed H/S → `exec.transport_unsupported` and "auto" never picks H/S.
2. `workflow.registry()` has no evaluators for `rtt.*`: merge `backend_rtt.EVALUATORS`.
3. `builtin_registry()` lacks `optics.*`, gratings, …: use `workflow.registry()` or each module's
   `register(reg)` (e.g. `optics.register(reg)` returns its evaluators).
4. `from rtt_fusion.graph import validate` is the function; the module is
   `importlib.import_module("rtt_fusion.graph.validate")`. `graph.optics`, `graph.grating`,
   `graph.stack`, `graph.particle`, `graph.meta` are modules.
5. Model API takes **port** names, Graph API **socket** names (beam splitter ports `in`, `r`,
   `t`, `merged`; sockets `in`, `r`, `t`, `r_in`, `t_in`, `merged`; interface ports `front`,
   `back`). `io.load`/`loads` read only v1; a v2 file needs `model_from_dict` + `unroll`.
6. A model with light blocks computes nothing without branches (`graph.no_branch`; a model of data
   blocks only needs none); `unroll` raises `ModelError`
   with all diagnostics.
7. Param typos are only warnings (`graph.param_unknown`) – the default is used silently.
8. R images are empty/wrong at a focus or caustic (`Image.note`); use H or S into the detector.
   Detector and field planes must be parallel for H (tilted: resampled geometrically, warning).
9. Units mix: geometry mm, wavelengths µm, FourierGrating configs µm, particle radius µm,
   `field_angles_deg` degrees, poses rad (Raytatouille JSON `rotation_deg` degrees).
10. `fg.stack` layers are listed from the substrate (back) upwards; the light from the back sees
    them reversed. `fg.grating` with only a table converts fields/spectra to rays (log line).
11. `rtt.detector`: the Python backend takes the image size from `shared["pixels"]`, the window
    from `half_size` or the aperture; its own `pixels` param is not read there.
12. The cache key covers node params and plain `shared` values; objects in `shared` (a compiled
    system, a material library) are not hashed: pass `environment=` or a fresh `cache`.
    Mutating `node.params` between runs is fine (keys change).
13. Complex `polarisation` only from Python; JSON documents and the GUI use `ellipticity_deg`.

### 6.2 Performance knobs

- Rays: `rings` of `optics.collimated_source` (3k² + 3k + 1 rays); `shared["rings"]` for
  `rtt.*`; detector `pixels`.
- Gratings/stacks with H or S: `field_transfer="interpolated"` (transfer from a verified sub-grid
  of the spectrum, tolerance 1e-8; much faster for wide beams; falls back to exact with a log line);
  `field_threshold` (drop weak plane waves, default 1e-10), `field_grid_max` (grid points per
  axis, 1024). Rays with a configuration: `sigma_step`, `sigma_margin` (table nodes), `orders`.
- Spectra: S images sum waves × pixels directly up to `spectrum.SUM_BUDGET` (5e8 terms) in blocks
  of `SUM_BLOCK`; beyond, or if the sum would alias, S → H and Fieldtracing propagation. Narrow
  windows near the focus are cheap; large windows far away go through H.
- `shared["field_tolerance"]` = ε of Fieldtracing's selection rules (default 0.02).
- Particle: `refinement` (icosphere level, 4× the triangles per level), `n_theta`, `n_phi`; BEM
  operators are kept in `Executor(operators=ResultCache())` across runs and poses.
- Condensed groups (`Group(..., condense={"sigma_max": 0.2, "count": 5})`): one table per inner
  branch and wavelength, reused across runs (operator store).
- Caching: reuse `cache=ResultCache(limit_bytes)` across executors; `Executor.status()` tells what
  is up to date; meta blocks recompute only what lies behind the changed block.
- C++ extension `rtt_fusion._diffraction` (binary wheels): per-ray loop of `fg.grating`.

## 7 Discovering more at run time

```python run
import rtt_fusion
from rtt_fusion.graph import workflow
from rtt_fusion.graph.execute import Executor

print(rtt_fusion.__version__, sorted(workflow.available()))
reg, ev = workflow.registry()
print([t.type_id for t in reg.types()])                      # every block type
t = reg.get("optics.detector")
print([s.to_dict() for s in t.sockets], [p.to_dict() for p in t.params])
print(t.to_dict()["through"], t.description)
print({k: sorted(getattr(e, "representations", "R")) for k, e in ev.items()})  # native reps
print(workflow.catalogue(reg)[0]["type"])                    # the editor's block library
print(rtt_fusion.reference("1.4")[:200])                     # one section of this file
help(Executor.evaluate)
```

- Command line: `python -m rtt_fusion.reference --list | --section NAME | --blocks [TYPE ...]
  [--live]`.
- Module docstrings are detailed (stages, formulas, sources): `help(rtt_fusion.graph.spectrum)`,
  `help(rtt_fusion.graph.planner)`, `help(rtt_fusion.graph.backend_rtt)`.
- Optional modules: `importlib.util.find_spec(name) is not None` for fieldtracing,
  fouriergrating, cliffordbem, raytatouille, specklebem, hpfem, bwpm; C++ extension:
  `importlib.util.find_spec("rtt_fusion._diffraction")`.
- Adapters: `rtt_fusion.adapters.<name>.describe()` (method, representation, ports, validity).
- Repository (docs in German, tests as usage examples): https://github.com/PhotonPower/RTT-Fusion.
