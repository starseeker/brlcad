# Obol production-readiness matrix

Reviewed 2026-12-26. This document owns acceptance criteria and evidence status.
The [guide](obol_simplification_guide.md) owns the roadmap and
[active debt](libbobol_active_debt.md) owns implementation work. Production
readiness remains open; neither historical passes nor test counts qualify the
current checkout.

## December display qualification

The December Linux run used BRL-CAD `874932392d` and Obol `b777cc01`, both
with local changes. The Obol library changed from SHA-256 prefix
`f428e2dc262368e8` to `8d5c2c5a50ac0e49` with the auditor and global-field
ownership fixes. OSMesa was `89d20277409899ca`. The local evidence directory
is `.build/obol-qualification/20261226-stress`. Use the library identities in
its manifest to distinguish this run from a build with stock dependencies.
The September results below apply only to the revision tested then.

### Reproduce the checks

Run from the source root with a configured build tree. The performance
target requires the example databases, including FAA Generic Twin.

```sh
cmake --build build --target ged_test_obol_stress
ctest --test-dir build --no-tests=error -L bobol_stress --output-on-failure
python3 misc/tools/obol_stress.py build --seed 20261226
cmake --build build --target bobol_performance_qualification
```

The stress label runs eleven cases separately and once together. Each
process creates a private directory and checks the resolved cache location.
The replay runner also starts two processes with a shared empty cache and
the same database path. It checks a warm draw after both exit and another
after truncating the format marker. It then tries a directory obstructing
the marker, a read-only directory on POSIX and a regular file blocking
creation of the draw cache. Accounts that can override permissions skip the
read-only case. The draw must still
converge, evict and reload meshes, and leave the file and fixture intact.
Preserve the seed, trace, failing step and first diagnostic. The runner
tries shorter traces only for repeatable failures. Use the printed trace
to replay a case in the build directory.

```sh
cd build
export BRLCAD_ROOT="$PWD"
GED_STRESS_TRACE=apzrwcbsgv src/libged/tests/draw/ged_test_obol_stress incremental_redraw
src/libged/tests/draw/ged_test_obol_stress --soak
```

The replay varies camera, selection, material, wire/shaded mode and a shared
mesh edit. Both sessions finish with a fixed camera, cleared selection and
full-detail shaded geometry. The reference reopens the edited database after
invalidating its draw manifest. Compare all 240 paths, transforms, bounds,
appearance and visibility, the model-to-view matrix and exact same-renderer
pixels. Probe the original and reflected mesh at known locations for path
and depth. Cross-renderer and cross-platform images still need the visual
tolerances in the matrix below.

On Linux, the lifetime check compares descriptors and threads after closing
sessions and limits RSS growth to 64 MiB after warm-up. The eight-hour soak
repeats the complete suite in one process and records per-case time and RSS.
Run it on a quiet host. Keep the log and investigate sustained growth even
below the limit. For performance, retain all three iterations of the four
draw modes on each of the four models. Missing inputs and incomplete profiles
fail the run. Compare the timings with a matched baseline before release.

### Automation and release decision

The ordinary drawing suite includes the deterministic cases. The Obol stress
workflow builds AddressSanitizer and UndefinedBehaviorSanitizer nightly,
and ThreadSanitizer separately on Saturdays. The Saturday soak requires the
repository variable `OBOL_SOAK_RUNNER` to name a dedicated Linux runner with
the build prerequisites. A skipped soak leaves the lifetime gate open.
The scheduled Linux build exercises desktop resizing and interaction under
Xvfb and collects the full performance profiles. Preserve the CI artifacts
with the corresponding candidate manifest.

### Observed results

All 36 focused release checks passed, including every standalone stress case,
the combined run and the 16 compact and state publication shards. All eight
Moss resize cases passed under Xvfb. Seed `20261226` passed ten 24-operation
replays and the shared cache sequence. The native Obol unit suite passed.
With the rebuilt
Obol library, the Linux address and undefined behavior sanitizer build passed
the cache, source pool, source realization, LoD update, draw synchronization,
delayed endpoint close, deferred result and incremental redraw checks with
leak detection enabled.

All 48 performance iterations completed. Other checks were running during
profiling, so these timings are unsuitable as a release baseline. The final
Generic Twin interaction run under Xvfb ran separately. OSMesa passed both
modes cold and warm. System GL failed the cold shaded selection sequence
with 536 ms for erase and 493 ms for redraw against the 250 ms command
limit. The cold wireframe draw reached its ready checkpoint in 5,407 ms
against a 5,000 ms limit. Both System GL warm runs were skipped because
their cold prerequisites failed.

The cached-wire retry mismatch came from an uninitialized center in the
fixture. Its focused sweep passed all 207 allocation positions with explicit
initialization. The instrumented compact publication shard 0 passed its
functional assertions but reported 8,325,109 bytes of leaks at exit. Review
exception cleanup for font and camera creation and database traversal.
Instrumented state publication shard 0 reported 69,808 bytes of leaks,
including allocations from `cc_storage_construct_etc`. These two shards
do not establish sanitizer coverage for the other fourteen.
The combined instrumented stress process completed all eleven scenarios but
reported 1,636,672 bytes of leaks, primarily from NMG tessellation during
evaluated wireframe drawing and BREP surface trees. The RSS check alone
cannot detect this amount of retention in one round.

### Follow-up qualification

The follow-up uses Obol with SHA-256 prefix `3172af6785990c6e`. Its native
unit tests passed. Both BRL-CAD configurations load this same local Obol
library. Only BRL-CAD was built with sanitizer instrumentation. The local
evidence directory is `.build/obol-qualification/20261227-lifetime`.
Confirm the loaded library before comparing results. An unpatched dependency
build lacks the fixes to thread storage, node construction, rendering state
and string growth.

All 43 focused release checks passed, including all 16 publication shards.
Compact and state publication shard 0 both passed with leak detection after
the exception cleanup fixes. The other fourteen shards still need sanitizer
qualification. The draw synchronization, lifecycle and deferred-result
tests passed with leak detection as well.

The source pool construction test observed a transient startup thread
disappearing between snapshots. It now tracks new thread IDs through three
failed starts and a successful retry. All 25 release repetitions and the
instrumented test passed.

The mixed geometry case alone originally retained 1,032,512 bytes. It
passed with leak detection after the temporary topology, ray-tracing
resource and BREP tree ownership fixes. The geometry regressions exercise
shared edges, coplanar cuts, primitive conversion and preparing a BREP
twice on the same soltab. All seven geometry tests passed with leak
detection. The combined eleven-scenario sanitizer test passed in 82.65
seconds in isolation. Two runs alongside other work reached the 180-second
timeout, one during long-session testing and one during mesh eviction and
reload. Running the binary directly also completed all eleven scenarios
without sanitizer findings. Keep both timeout logs for load comparisons.

The draw cache now commits a manifest and its chunks together. A stream
holds a single read snapshot until the final callback. The regression
interrupts replacement after the first chunk, first by returning a provider
error and then by exiting a separate writer process without cleanup. It
verifies every old occurrence after each failure and admits a subsequent
writer. Seed `20261227` passed ten 24-operation replays and all shared,
interrupted-marker, read-only and obstructed cache cases on Linux.

All eight Moss resize checks passed under Xvfb. Generic Twin passed all
eight interactions on a quieter run before the geometry rebuild. On the
final build, System GL wireframe and OSMesa shaded passed cold and warm.
Cold System GL shaded reached full detail in 6,385 ms against the 5,000 ms
limit. On repeat it reached full detail in 3,831 ms but selection erase
and redraw took 313 and 350 ms against the 250 ms command limit. Both runs
skipped the dependent warm case. Cold OSMesa wireframe redraw took 371 ms
and skipped warm. The OSMesa wireframe repeat passed cold and warm.
Keep the failed runs when comparing future measurements. Profile the
selection commands on an idle host and a native GPU before sign-off.

### Command dispatch and allocation failure checks

The local evidence directory is
`.build/obol-qualification/20261227-commands`. The Obol SHA-256 prefixes
are `3172af6785990c6e` for the initial sweep, `d7ac57c4abf8e041` after
the render manager constructor fix and `bed5cc25464a3cb3` after the
bounding-box cache fix. The last build passed eight native Obol tests,
including concurrent rendering, System GL and OSMesa.

Profiling a slow selection command showed a queued traversal running inside
the command's nested Qt event loop. The worker had to wait for that traversal
before the next owner callback. Both canvases now defer automatic frames
during foreground work when they already have a frame of the correct size.
The outermost completion wakes the host even for a render-only request.
Exercise nested activity and eventual presentation on both backends, and
retain the 250 ms command limit and the 5,000 ms ready limit.

The selection matrix now submits the three axis ranges of a box in separate
commands. It checks the order of drag and release, selection counts, pixel
changes and the stable highlight. The Generic Twin camera round trip requires
a new history entry at the reference pose and a new recall on return. An
earlier warm OSMesa wireframe run missed the first condition with a 169 ms
render. The static history deadline was 120 ms. Keep that failure separate
from a failure to retrieve an admitted pose.

The new `rt_eval_wireframe_edges` regression checks the twelve edges of two
intersecting boxes for both methods and the default. It rejects duplicate
edges, diagonals and points outside the eight corners. A separate comparison
of all 72 move and draw records matched the previous implementation exactly.
The evaluated-points test exposed 6,656 bytes retained in 13 resource
tables after a single sampling operation. It passed with leak detection
after releasing the tables that ray-tracer destruction recreates for reuse.

Linux shared builds define `BOBOL_DLL_IMPORTS` even though the executable's
allocator intercepts allocations in libBObol. Correcting that distinction
enabled the preservation and retry assertions. The routine sampled-points
cases exercise the first allocation and both sides of the final publication.
The scheduled job also runs the full sweeps separately. To reproduce them
after building `test_bobol_compact_publication`, run

```sh
cd build/src/libBObol/tests
./test_bobol_compact_publication cached-evaluated-points
./test_bobol_compact_publication cached-action-evaluated-points
```

All 16 release publication checks passed. The separate release sweeps
covered 246 direct and 421 action-based allocation positions. Ten consecutive
runs of each of seven ThreadSanitizer tests passed, covering source
realization, pool construction and shutdown, draw cache, window host,
evaluated points and wireframe intersections. The Obol dependency was
uninstrumented, so these checks cannot exclude races inside that library.

The initial instrumented run found leaks in compact publication shards
1, 2, 4, 5 and 6. The fixes cover mesh and line buffers, evaluated wire
workers, deferred callbacks, scene and overlay nodes, and opening a window.
Each affected shard passed on rerun. All seven remaining state shards
passed. The exhaustive sampled-points paths in shards 3 and 7 exceeded
1,200 seconds each under instrumentation. The separate full sweeps above
have release coverage only. After splitting them out, shard 3 exposed
1,484 bytes retained when bounding-box cache construction or traversal
failed. Obol now publishes a cache after traversal and unwinds the state
stack on failure. Both routine shards passed with leak detection in 244
and 238 seconds. These were incremental checks across builds.

The final dependency build passed 29 release checks, including the combined
stress process in 55.17 seconds, eleven Qt, host and geometry checks, seven
ThreadSanitizer checks and nine focused address and undefined behavior
sanitizer checks with leak detection. The combined eleven-scenario stress
process also passed with leak detection in 103.32 seconds. Some checks
appear in multiple groups.

Both selection runs and all eight Moss resize cases passed under Xvfb.
On the first interaction run after the render manager change, six of eight
cases passed. Cold System GL shaded
failed the rotation pressure check after two interruptions and a 148 ms
frame. The dependent warm run was skipped. All seven executed cases met
both command and ready limits. Erase and redraw took 1.6 to 15.1 ms and
the ready checkpoint took 1.37 to 2.41 seconds. The repeat passed the
rotation check but took 6.63 seconds to reach ready in warm System GL
wireframe. The other seven cases passed.

After the bounding-box cache fix, System GL passed both modes cold and
warm, as did OSMesa shaded. Cold OSMesa wireframe reached the 30-second
idle timeout before the initial ready checkpoint. The report showed all
2,249 leaves available and no queued or in-flight work. The controller
still reported a pending submission, capacity allocation and stable
handoff, with no pending render. The warm run was skipped. Two isolated
cold and warm repeats passed, including a run with `BOBOL_LOD_TRACE_PASS`
and `BOBOL_LOD_TRACE_BUDGET` enabled. Preserve the timeout report from
`interaction33` and the successful `oswire-trace33` trace for comparison.
The cause of this stall remains open.

The full repeat in `interaction-clean33` passed all OSMesa cases and both
System GL shaded cases. Cold System GL wireframe reached ready in 8.39
seconds with three interrupted presentations. Its warm case was skipped.
Erase and redraw in the seven executed cases took 1.8 to 5.7 ms. Neither
full run qualified all eight interactions. Repeat on an idle host and
collect the capacity and presentation trace if the stall recurs.

S4 through S6 remain open. Require clean instrumented runs including
ThreadSanitizer and a complete eight-hour soak, verify power loss and
storage failure recovery, repeat the
interaction and resize cases on native GPUs and supported platforms, and
evaluate the large and mixed-model rows below. An Xvfb pass alone cannot
qualify a native driver.

## September 2026 baseline

| Gate | Status | Evidence needed to close |
|---|---|---|
| S0 reproducible stack | Demonstrated: September 19 source-built Linux candidate | Repeat affected checks when source/dependency selection changes; final packaging/platform qualification remains S5/S6 |
| S1 supported surface/ownership | Demonstrated on the September 20 checkout: finite inventory and production caller migration | Re-run contract checks when a live mutation family or public owner changes; final candidate remains S6 |
| S2 complete production workflow | Demonstrated on the September 20 Linux software-rendered checkout | Repeat the named FLOW-01 workflow when its owners change; native GPU/platform and sanitizer lifetime qualification remain S4--S6 |
| S3 remaining consolidation | Demonstrated on the September 20 checkout: three bounded seam closures and final consumer audit | Reopen only for a concrete duplicate writer, mirrored control state or split policy; final candidate remains S6 |
| S4 resources/lifetime | Open | BREP, contention, measured resource bounds and remaining lifecycle/control cases |
| S5 capability envelope | Open; known visual failures and unqualified native/client/edit rows | All required graphical, geometry, scale, interaction and platform rows |
| S6 release candidate | Open | All required evidence tied to one exact final candidate |

The base source-built Linux candidate is recorded under
`.build-main/obol-qualification/20260919-annotation-fills`; focused interaction,
legacy-fallback and immediate-GL evidence for the current binaries is under
`20260919-annotation-interaction`. The S1 owner/caller audit and focused
contract regressions are under `20260920-api-inventory`. The complete headless
and offscreen Qt production workflow is under `20260920-flow-01`. The native stack
uses Obol `a544ae3876bd` plus its captured local patch and clean OSMesa
`bfa90de454a7`; the BRL-CAD build uses the normal build-local install. The exact
source patch, headers, build settings, binaries and loader identities belong
to the candidate manifest. Rebase and preceding repair evidence live in the
[integration record](obol_main_integration.md), rather than defining additional
acceptance gates here.

Nine native suites, four focused drawing checks, 39 affected integration rows
and both library/Qt export tests pass. Both publication sweeps also pass, retaining the allocation and callback-order
assertions. A full BRL-CAD build (1,442 Ninja steps), the isolated installed-package
consumer, repository/license checks and both `annotate` rows pass after the
main integration repairs. Retained protocol-model results belong to the preceding
projection candidate; this numeric/representation change does not alter the
modeled publication protocol.

The repaired behavior includes per-source cancellation, material/update
preservation, overview-to-leaf publication, independent camera projection,
authored stroke width/color/pattern and retained unlit fill geometry. Focused
native pixels exercise fixed VBO, GLSL VBO, instanced, flat-batch and direct
software wire rendering and cover zoom, base-width changes, occurrence color
replacement and same-ID geometry replacement. A diagnostic capability override
now forces the immediate GL fallback on compatibility-profile OSMesa and
System-GL contexts; the same pixel test verifies tier-zero execution, authored
styles and replacement separately from direct software wire.
Software System GL under Xvfb is not native GPU qualification.

Fill-specific native pixels and picking pass in all four native draw modes,
including holes, authored color/replacement, mixed point/fill/stroke geometry,
display-plane projection and same-ID role replacement. Source export retains
area, fill color, semantic background masks and separately authored strokes,
including exact line masks. Mask pixels match the active solid or gradient
background across fixed and GLSL paths, model/display coordinates and selection.
Existing triangle storage, GPU buffers, the unlit point pass and the render
action's frame background own the repair; no additional scene or publication
controller was introduced.

All seven annotation comparisons initially failed the unchanged 0.99
threshold. Follow-up [image attribution](obol_main_integration.md#annotation-image-attribution)
under `20260919-annotation-framing` and `20260919-annotation-framing-1-6`
isolates the old bounds policy, former material lookup, fixed-pixel
display-plane placement and newly retained authored styling. Fitted old cameras
raise frames one through six to 0.961952--0.975646; their model-space annotation
bounds and exact-color pixels align within one pixel. Frame seven passes at
0.999907 under its independently derived old camera. New command assertions
protect representative materials, radial dimension spans, centered complete
framing and display-plane projection. With user authorization, all seven
controls now reflect the stable current render and pass at the unchanged 0.99
threshold. The drawing-image, command-only and Qt export tests pass together.
Production rendering is unchanged from the output-consumer candidate; broader
qualification is retained from the fill manifest, not rerun for these test
additions. A focused follow-up makes snap and measurement use the active
display-plane projection for live viewport traversal and makes the legacy
vlist publisher reject screen annotations instead of treating display offsets
as model units. Full editing/client parity remains open in EDIT-01 and S5. The
former load-sensitive scene-light witness is closed by the later kind-aware
semantic equality repair and deterministic unused-payload regression. S3 is
now demonstrated by the later ownership closures; S4--S6 still require
resource, quality, client and platform evidence.

FLOW-01 adds named headless and graphical workflows. The headless path uses a
real delayed mesh request, changes the camera, closes its production endpoint
with active workers, reopens and redraws, then requires a changed terminal image,
compact source state and empty service queues. The graphical path performs the
same ownership sequence through a real `QgView`; a bounded service-delayed task
isolates widget destruction from small-model planner timing. Both paths measure
Linux worker retirement. Each passed ten consecutive runs, and the combined
ordinary, delayed, stale-source and denial coverage passed after the full build.
This demonstrates S2 on software OSMesa; it is not native GPU, sanitizer,
large-model or cross-platform qualification.

The first S3/OWN-01 consolidation is recorded under
`20260920-own-01-service-work`. The LoD service now owns lock-consistent
service-wide and per-generation work snapshots, the complete transient-idle
predicate and the generation result-work predicate. The latter includes a
consumer's lease on a shared producer even when that generation owns no task.
GED and GUI production waits no longer maintain partial counter lists, and
controller/renderer readiness no longer combines separately locked generation
counters. The controller's duplicate result-pending atomic is also gone; queue
availability comes from the service snapshot, while the independent first-ready
timestamp continues to bound batching latency. Thirteen focused service,
coordinator, API, workflow and progressive rows, six broader controller/model
rows, compact-publication stress and the installed consumer pass; both
production lifecycle rows also pass ten consecutive runs. This closes one
ownership seam while the remaining S3 inventory and S4--S6 qualification
obligations remain open at that checkpoint.

The second S3/OWN-01 consolidation is recorded under
`20260920-own-01-resident-capacity`. Stable resident bytes are directly
published as one scalar by every accounting path. The service samples that
value with its mutex-owned growth reservation and resident limit, and publishes
completed growth before releasing its reservation. Renderer headroom and CPU
pressure no longer assemble capacity policy from three independent calls;
convergence and qged diagnostics use the same contract. Unit arithmetic and
actual publication, compaction, eviction/reload and shutdown transitions pass.
The publication test observes a live full-hierarchy growth reservation while
changing its limit and rejects any zero-capacity handoff gap. The thirteen
focused rows, six controller/model rows, compact-publication stress, installed
consumer and ten repetitions of each production lifecycle path pass. The
remaining S3 inventory and S4--S6 qualification obligations remain open at
that checkpoint.

The third S3/OWN-01 consolidation is recorded under
`20260920-own-01-progress-display`. Qt no longer mirrors libged's decisions
about whether LoD progress is visible, when it is terminal-ready, or which
internal phases are one display transition. The convergence snapshot now owns
one immutable classification consumed by both paths. Libged continues to own
the faceplate's text, colors and geometry; Qt continues to own publication
cadence and scheduling. A direct classification table, ten focused faceplate,
progressive and API rows, the thirteen production-focused rows, six
controller/model rows, the installed consumer and ten repetitions of each
production lifecycle path pass. No annotation pixels or control images changed.

The closing S3 audit is recorded under `20260920-own-01-s3-close`. GED's
service wait and the GUI qualification wait now consume the existing immutable
host-work level rather than rebuilding it from separate controller getters;
service worker/cache quiescence remains a separate service snapshot. The audit
classifies the remaining synchronized state as single-writer boundary transfer
or diagnostics. The affected qged build, ten focused host/API/GED/Qt rows and
ten repetitions of GED cross-run plus both production lifecycle rows pass. S3
is demonstrated for the current inventory. S4--S6 remain open.

The subsequent segment/fill color repair leaves annotation frames one through
five and seven byte-identical to the framing candidate. Frame six alone changes:
authored colors make previously black-on-black segments visible and improve its
SSIM from 0.886535 to 0.887488. Its differently framed control remained
unchanged at that focused checkpoint; this run did not qualify the
candidate-wide matrix.

The subsequent mask repair adds focused native and BRL-CAD source/export
evidence. A continued visual run is byte-identical to the post-color candidate,
so no annotation control image changes for this repair.

The subsequent output-consumer repair gives PostScript and PNG explicit
effective width, exact pattern/factor, color/alpha and annotation-fill behavior.
Semantic masks use each format's declared background. Plot maps patterns to its
five named line modes and explicitly degrades width and filled areas, which the
format cannot represent. Qt object queries retain exact parallel style vectors.
The isolated command regression and focused Qt test pass. A continued
seven-frame run has the same hashes and scores as the mask checkpoint, including
an exact frame-seven match, so that output-only repair did not warrant control
changes. The later camera diagnostic supplies the control attribution. This
closes the known output representation mapping; broader client visual parity
remains part of S5.

Prior publication repairs through CXX-SOURCE-089 remain retained regressions.
The unsealed direct-viewport-field experiment is withdrawn in favor of owning
host/stream mutations; it is not recorded as a new conformance closure.
Earlier stage percentages are retired because no stable weighted acceptance
denominator existed. Report named criteria and candidate-specific evidence.

The full [September 19 readiness snapshot](obol_20260919_readiness_history.md)
preserves historical results and counterexamples. Old `/tmp` reports and warm
caches cited there are unavailable; reconstruct them before relying on their
claims. The sole formal baseline is `tla/baselines/tlc-2.19.json`; model state
counts prove only the modeled finite protocol and do not qualify native C++.

## Common acceptance criteria

Every graphical row must show:

- correct final camera, extent, draw mode, colors/materials, lighting, and
  requested normal style across ordinary and spatial-page meshes, and retained
  scene composition;
- exact visible occurrence classification, no unexpected boxes, no empty
  frame, no invalid geometry, and coherent shaded/wire cut semantics;
- no owner-thread pending-without-witness loop, stale result, coordinator
  invariant violation, or unbounded worker/resident allocation;
- semantic selection, tree state, highlights, erase/redraw, and edit
  promotion consistent with command and widget state;
- stable-frame, first-useful-image, interaction-latency, resident/peak-memory,
  cache, and representation telemetry within the row's declared threshold;
- visually inspected checkpoint images.  APNG is required for suspected
  flicker; apitrace is required for System-GL-only corruption or state leaks.

The GUI runner may allow cold asset construction time, but a timeout, crash,
sanitizer finding, empty capture, unexplained terminal box, pending idle loop,
or a missing report fails the row.

## Required models

| Model | Primary purpose |
|---|---|
| Generic Twin | production visual baseline; tail/hull/engine, autoview, lighting |
| Lucy | spatial-page demand, close zoom, smooth refinement, compaction |
| multi-Lucy/xpush | shared-asset reuse and visibility turnover |
| Hubble | deep hierarchy, selection/tree scale, small-component importance |
| Havoc | mixed hierarchy and real-model interaction |
| NIST BREP corpus | wire/shaded BREP and adaptive tessellation behavior |
| Stanford meshes | varied manifold/non-manifold mesh behavior |
| 5k/50k/150k varied fixtures | distinct assets, mixed sizes/colors/regions/hierarchy, aggregate budgets |
| independent multi-gigabyte vehicle | real visual significance, I/O, memory, and unique-mesh behavior |

Synthetic fixtures must include mostly manifold inputs, mixed mesh sizes,
visually prominent components, color/region variation, and deep hierarchy.
Repeated-instance and distinct-asset cases are separate obligations.

The full database corpus must cover every named solid and combination,
including nested roots. Expensive volumetric and repeated aggregate cases
need declared time bounds, not silent omission. Preserve finite-output and
bare-root mesh/coverage regressions alongside these model workflows.

## Matrix

### Lower-level/shared stack

- Clean Ninja build of qged, MGED, gsh, Archer/TkObol, rtwizard, and plugins.
- `bobol_contract`, `bobol_headless`, `drawing_baseline`, libbg polygon,
  librt discovery/edit, libbu cache, installed-package consumer, public-header,
  and symbol-manifest tests.
- TLC configurations for occurrence publication, host work, bounded
  Lucy/large-scene convergence, and deferred-autoview ownership.  The latter
  proves control ownership only; real qged cold/warm camera replays remain
  required for Qt/renderer timing and image behavior.
- Shared-stack ASan/UBSan: workers active during teardown, cache corruption,
  endpoint replacement, plugin reload, edit cancellation, and rapid close.
- Native-worker TSan/LSan; do not count a container runtime limitation as a
  successful dynamic analysis run.

### qged controls and interaction

Run each applicable row in single and quad layouts, DPR 1 and fractional DPR,
before/after resize, on System GL and OSMesa.

- Camera: MGED orbit, rotate, translate, center, zoom, smooth round trip,
  autoview, aspect changes, navigation gizmo, and camera/history readback.
  Close orthographic zoom must retain its scene-depth range and never behave
  as an implicit cut; verify this at extreme Hubble zoom on both renderers.
- Selection: point and rectangle, append/toggle/subtract, tree-to-scene and
  scene-to-tree propagation, selection under erase/redraw, and Hubble latency.
- Faceplate: axes/ticks, grid, ADC, HUD progress, lighting profiles,
  framebuffer modes, raytrace overlay/underlay/interlay, snapping, and view
  settings.  The `view cutting` controller is disabled by default and is
  independent of camera clipping; qualify its visible plane affordance,
  faceplate controls, persistence, exact picking, and both renderers.
- Polygon/measurement: direct mouse creation and editing, booleans, snapping,
  persistence, cancellation, command readback, all measurement modes, labels,
  units, and resize.
- Primitive/sketch editing: actual widgets and mouse gestures, CLI/widget/
  manipulator round trips, commit/cancel/revert, invalid-input immutability,
  plugin reload, multiple views, and database mutation invalidation.

### Drawing and LoD

- Modes 0--5 on appropriate moss/rook models, with LoD auto and off.
- Generic Twin shaded/wire cold/warm and LoD auto/off; compare `ae 90 0` and
  oblique views to the main baseline for skin seams, engine, tail, underside,
  lighting, and boxes.
- Lucy cold/warm zoom in/out and rotation; check spatial page coverage,
  crack-free wings, retained history, in-motion refinement, uniform zoom-out
  quality, and resident-memory recovery.
- Hubble shaded/wire selection, resize, erase/redraw, and importance floors.
- NIST BREP shaded/wire, LoD auto/off, adaptive tessellation growth, and
  zoom-out reclamation.
- Multi-Lucy/xpush turnover; bring old and new instances into view while
  retaining shared assets and interaction responsiveness.
- 5k/50k/150k cold and certified-warm shaded/wire runs, including rotation,
  zoom, selection, exact subpath erase/redraw, and retained terminal frames.

### Discovery, performance, and visual significance

- Measure read-only discovery on cold local storage, warm page cache, and
  slower storage.  Record elapsed time, worker concurrency, I/O behavior,
  peak bytes, and tree/GED parity.
- For 50k and a real model, collect perf.  Separate discovery, compact
  planning, worker/cache, upload/preparation, and raster work from diagnostic
  JSON/image compression.
- Capture APNG for any visual cycle; compare terminal and representative active
  frames to the main baseline where available.
- Record time to overview, leaf coverage, first useful mesh, view ready, stable
  return, p50/p95/max input latency, completed-frame time/FPS, resident/peak
  memory, cache growth, and quality-floor debt.
- Evaluate visual-importance results using wheels, blades, tails, hulls, and
  fasteners.  Synthetic terminal coverage alone is not evidence of adequate
  visual quality.

## Evidence retention

For each required row record source revisions plus dirty changes, dependency
and loaded-library identities, build options, input identity, cache condition,
resource limits, command/replay, result and representative inspected images.
Distinguish native GPU, software System GL/llvmpipe and OSMesa. A missing limit
or unavailable required result leaves the row open. Declare image tolerances
and latency/memory/convergence thresholds before a qualification run; do not
choose them after observing its output.

Store current evidence under a persistent qualification directory with a
manifest. Keep a shared copy of reusable large inputs and certified warm
caches. Retain reports, scripts, meaningful images and diagnostic traces;
remove duplicate transient captures only after recording the useful evidence.
Historical paths remain historical and must not be labeled current passes.
A dependency or implementation change requires re-running affected rows.
