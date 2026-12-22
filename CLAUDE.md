# Working in this repository

THGEM + micromegas-mesh cascade in Garfield++. The physics and the user-facing interface are in
[`README.md`](README.md); the code map, the neBEM/grid reasoning and the extension checklists are in
[`docs/manual.md`](docs/manual.md). **Read both before changing anything** — this file does not
repeat them. What follows is the operating knowledge that does not belong in either: how to build it
on this machine, what the acceptance gate is, what costs hours if you get it wrong, and which
decisions are already settled.

---

## The machine

ROOT 6.36.06 and Python 3.12 both come from `/Users/luca/miniforge3`; PyROOT, PyQt5 and numpy are
importable from that `python3`. Garfield++ is a **shared workspace install**, not a per-project one:

```
/Users/luca/Documents/software/Garfield++/local/garfield
```

`CMakeLists.txt` finds it automatically through `THGEM_MESH_SHARED_GARFIELD_HINT` (`../../local/garfield`),
so the hint only needs overriding if the workspace moves. ROOT's bundled `FindVdt.cmake` does not
locate Vdt here, which is why the configure line passes it explicitly:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DVDT_INCLUDE_DIR=/Users/luca/miniforge3/include \
  -DVDT_LIBRARY=/Users/luca/miniforge3/lib/libvdt.dylib \
  -DCMAKE_PREFIX_PATH="/Users/luca/Documents/software/Garfield++/local/garfield;/Users/luca/miniforge3"
cmake --build build -j4
```

Running the binary by hand needs two variables; CTest sets them itself.

```bash
export GARFIELD_INSTALL=/Users/luca/Documents/software/Garfield++/local/garfield
export HEED_DATABASE=$GARFIELD_INSTALL/share/Heed/database
```

### If you are on a different machine

Every absolute path above is specific to this one, and two pieces of state do not travel with a
clone:

- **`field_cache/` is gitignored.** A fresh clone has none of the 222 MB, so the first run of any
  config is a cold solve — about an hour for the default, longer for the two unsampled configs. The
  smoke test is the exception: it is small enough to solve inside its 600 s timeout, which is what
  makes CTest usable on a cold checkout.
- **`results/` is gitignored**, so `tools/verify_geometry_view.py` has nothing to scan until a run
  exists. It exits 1 with *"No run directories found"* and **no `VERDICT:` line at all** — which is
  how you tell a fresh clone from a real `FAIL`. It bails before even the run-independent arc check,
  so give it a `--field-only` run first (or pass a run directory as an argument).

The committed `gas/*.gas` Magboltz table *does* travel, which is the one thing that would otherwise
cost hours on a fresh clone. Keep it committed.

Set `GARFIELD_INSTALL` to wherever Garfield++ actually is, drop the Vdt arguments if that machine's
ROOT finds Vdt on its own, and update the paths in `README.md`'s *Build* section rather than leaving
them pointing at this machine.

---

## The acceptance gate

Three things must pass before any commit. None of them takes more than a few minutes once the
caches are warm.

```bash
cmake --build build -j4 && ctest --test-dir build --output-on-failure && python3 tools/verify_geometry_view.py
```

1. **The build is warning-clean** under `-Wall -Wextra -Wpedantic -Wshadow`, which `CMakeLists.txt`
   sets unconditionally. A new warning is a failure, not a note.
2. **`ctest` passes.** One test, `smoke_thgem_mesh_sim`, with a fixed seed and a 600 s timeout; it
   runs from the project root so it finds the committed gas table and the warm `field_cache/`.
   Cold it is ~160 s, warm ~4 s. The grid was deliberately tuned to 29×29×73 to keep margin against
   that timeout — if you widen the smoke geometry, re-check the cold time, not the warm one.
3. **`tools/verify_geometry_view.py` prints `VERDICT: PASS`** (exit 0). It checks the Geometry tab's
   closed-form cut arc against brute force over 30 k cases, the `derived` potential chain against
   `fields` in every `results/*/run_config.json` (legacy runs carrying the retired key included), and
   `_GeoView.estimate_objects` against what the renderer actually draws. **The estimator is exact**
   — it reads 0.0 % off on every geometry, and the tolerance is 2 % for that reason. If you ever see
   a few percent, something really is wrong; do not widen the tolerance to make it green.

### The fixed point

The smoke run is bit-reproducible. These numbers have been identical across three months and across
the `e_amplification_kvcm` → `delta_v_mesh_anode_V` reparameterisation:

| quantity | value |
|---|---|
| `mean_gain_thgem` | 13.333333 |
| `mean_gain_amp` | 154.783333 |
| `mean_mesh_transparency` | 0.896825 |
| `mean_avalanche_size` | 390818.333333 |
| `mean_anode_charge_fC` | 9.657325 |

If a change you believe is a pure refactor moves any of them, it is not a refactor. The default
config's potential stack is the companion fixed point: `wire −2300 · thgem_top −2200 ·
thgem_bot −1000 · mesh −900 · anode 0 V`.

---

## What costs hours

`field_cache/` currently holds **222 MB** across 19 files and is gitignored. A cold solve of the
default config is on the order of an hour, almost all of it in the two grid-sampling passes; the
65×65×245 weighting solve took ~43 minutes. The committed `gas/*.gas` Magboltz table is the other
piece of expensive state — deleting it triggers a multi-hour regeneration.

**So the cache keys are the most dangerous code in the project.** Three functions, each with a
different and deliberate scope:

| function | covers | excludes |
|---|---|---|
| `GeometryKey` (`src/thgem_mesh_sim.cc:2325`) | geometry **and** discretisation **and** the snapped mesh lattice | applied voltages — on purpose |
| `DeriveFieldCacheName` (`:2371`) | the above plus the voltages | — |
| `DeriveWeightingCacheName` (`:2390`) | geometry only | voltages, so a whole ΔV scan reuses one weighting solve |

Two verified consequences worth preserving: changing only `target_element_size_um` re-solves (the
`double_THGEM` sibling has a bug here — its transport cache is keyed *without* the discretisation and
is silently reused, so do not copy its key function), and offsetting the mesh by exactly one whole
pitch, which changes nothing physically, leaves the filename untouched.

`docs/manual.md` §11 has the full per-knob checklists. The short version: a **geometry** knob ends at
`GeometryKey`, a **field** knob ends at `DeriveFieldCacheName` *plus* `ComputeGeom`, `ValidateField`'s
zone table, the banner, `BuildRunFolderName` **and its mirror in the GUI**, and `check_fields` in the
verifier. The last reparameterisation touched all of those; the shorter checklist would have missed
five.

If you rename a cache key, migrate by `mv` rather than re-solving — the old filenames carry enough
information to derive the new ones, and anything you miss merely re-solves, so the failure mode is
slow rather than wrong.

---

## What is verified, and what is not

Be precise about this with the user; the README's config table already is.

- **Verified end to end, transport included:** `smoke_thgem_mesh.json`.
- **Field solved, sampled and validated:** `default_thgem_mesh.json`, `thick_mesh_perforated.json`.
- **Solved + validated, not sampled:** `micromegas_400lpi_woven.json`,
  `thgem_mesh_3000V_amp768V.json`. The neBEM solve and the five-zone validation ran; the multi-hour
  sampling pass did not. The first run of either will take that time.
- **Not tested at all: anything interactive in the GUI.** Everything was exercised headlessly
  (`QT_QPA_PLATFORM=offscreen`). Rotation, the ROOT window's own event loop, the legacy-conversion
  dialog, and the quit-with-canvas-open `closeEvent` path all need a display. `_geo_canvas` was added
  to both hard-coded canvas lists (`closeEvent`, `_save_plots_root`) but that path has never run.

The acceptance physics result, for orientation: electron transparency ε = 0.686 → 0.759 → 0.875 as
`E_amp` goes 20 → 40 → 70 kV/cm — monotonic, and bracketed by the optical transparency (0.562) below
and 1.00 above. A transparency of exactly 1.00 is the signature of the failure mode described under
*Resolving the mesh* in the README: no grid node landed inside a wire, so nothing absorbed charge and
the run looks healthy while meaning nothing.

---

## Decisions already made

These came from the user directly. Do not quietly revisit them.

- **Both mesh models ship** — `woven` (crossed `SolidWire` layers) and `perforated` (`SolidHole`
  apertures). The asymmetry that makes this affordable: a `SolidWire` is *one* neBEM primitive, while
  a `SolidHole` at `sectors = 4` is ~95 primitives ≈ 390 elements.
- **The wire cathode stays**, inherited from `double_THGEM`.
- **An incommensurate mesh pitch is auto-snapped**, and the snap is reported rather than rejected.
- **The amplification gap is set by voltage, not field** — `fields.delta_v_mesh_anode_V`. The field
  is derived and reported everywhere. `fields.e_amplification_kvcm` is retired and **hard-errors**
  with the conversion printed; the GUI converts it and says so, because refusing to open a file is
  the wrong behaviour for an editor.
- **`e_drift_kvcm` and `e_transfer_kvcm` stay fields.** The resulting schema is deliberate, not
  mixed: voltages across the two multiplying stages, fields across the two transport gaps. A
  multiplying stage is set on a supply and its gain is exponential in the voltage; a transport gap's
  job — drift velocity, diffusion, the transparency ratio — is specified by the field.
- **The Geometry tab reads a loaded run only.** It takes its numbers from the `derived` block of
  `run_config.json` and never re-derives them from the live config panel. It deliberately does **not**
  read a published `e_amplification_kvcm`: it recomputes the gap field from the potential chain, and
  publishing the number would turn that cross-check into a tautology.
- **The renderer is the existing wireframe style** (`TPolyLine3D`), not TGeo or OpenGL, with all four
  overlays: periodic cell boundary, dimension and potential labels, colour-coded mesh layers, and a
  cut-away plane.

---

## Traps, found the hard way

Physics and geometry:

- **`SolidHole` meshes a polygon, not a circle** — a 4(n−1)-gon of *circumradius* r with its first
  vertex at −45°, so `sectors = 2` is a square of half-side r/√2, not r. `InHolePolygon`
  (`src/thgem_mesh_sim.cc:1210`) reproduces that polygon exactly. Testing a plain circle instead
  would be 3 % wrong in area at `sectors = 4` and 29 % wrong at `sectors = 2`.
- **`ComponentGrid::SetMesh()` is uniform-only.** This is the binding constraint on the whole
  geometry — you cannot refine locally around the mesh wires, which is why the node counts are what
  they are.
- **Electrons born in the mesh funnel are a real population.** Ez reaches ~23 kV/cm there. An early
  version counted them in neither born-category and reported a transparency of 1.283. The crossing
  plane is `mesh.zBot`, and `evtBornTransfer` belongs in the denominator.
- **Solids sharing one `SetLabel()` become a single weighting readout group.**

Tooling and GUI:

- ROOT's 3D `TView` **ignores pad margins**, so an annotation column drawn in NDC on the same pad
  ends up *under* the cube. Reserve the space with sub-pads: the Geometry tab splits into `pad3d`
  (0 → 0.68) and `padtxt` (0.68 → 1.0), collapsing to one full-width pad when labels are off or the
  canvas is narrower than 820 px.
- `#diameter` and `#parallel` are **not** TLatex macros — they render as tofu. Use `dia.` and `||`.
- Bind `QApplication` to a module global. An unbound `QApplication([])` is garbage-collected before
  the first `QWidget` and you get *"Must construct a QApplication before a QWidget"*.
- `os._exit()` is used deliberately to dodge ROOT's atexit crashes on macOS.
- **Do not reformat the config JSONs.** They are hand-authored and compact; a `json.dumps` round-trip
  turns a one-key change into a 55-line diff. Edit them surgically.
- `git checkout <path>` restores from the **index**, not `HEAD`. If the damage is already staged you
  want `git checkout HEAD -- <path>`.

---

## Conventions

**Docs.** Question-style title, a `> **Status:**` blockquote, an ASCII stack diagram, ` ```math `
blocks for the field relations, results as tables. Match the existing voice: say what was measured
and what was not, and name the limitation rather than rounding it off.

**Commits.** Sentence-case subject that states the change, body explaining why. End with:

```
Co-Authored-By: Claude Opus 5 <noreply@anthropic.com>
```

**Reporting.** When a number in a doc is a *measurement* rather than a dialled-in setting, say so.
The validation block's `dV` column is the standing example: it reads ~−886 V where the config says
1200 V, because the amplification zone is sampled on the mesh aperture axis where the funnel pulls
the potential off `V_mesh`. That is noted in the README immediately after the block, and it needs to
stay noted.

---

## Repository situation

This project has **its own git repository**, remote `git@github.com:lmoleri/THGEM_with_mesh.git`,
and is in sync with origin.

It also sits inside the working tree of a *different* repository — `Garfield++/` is
`git@github.com:lmoleri/tgc-garfield.git`, which carries the other `projects/*` siblings. That
workspace repo excludes `projects/THGEM_mesh/` via a `.gitignore` rule, following the same pattern it
already uses for `parallel_plate`, `THGEM`, `double_THGEM` and `gas_studies`.

That rule is commit `a206329`, and it is **on `origin/main`** — nothing about this project is
pending in the workspace repo. Two consequences worth knowing. First, a `git status` run from
`Garfield++/` will never show this project's files, so check the right repository before concluding
that work is uncommitted. Second, **do not push the workspace repo without asking**: it carries
active work in `projects/tgc/` and other siblings that has nothing to do with this project.

Sibling projects worth reading for context: `../double_THGEM` is the direct parent this was ported
from (and the source of the cache-key bug noted above), `../THGEM` and `../parallel_plate` share the
same house style.
