# Inward offset of a round-capped wing

Status: ready for execution. Specified 2026-12-07 against the fork `M0ooBot/Airfoil-Converter` main at efaf020.

## Goal

The Converter's wing offset (`wing_offset.py`, the Wing tab) makes a true offset of a wing lofted through exported
ribs. It knows nothing about the round-cap path that Wing Builder now drives: law stations in, a morph cap, one
native SolidWorks Boundary out (`tip/`, `mcp/tools_tip.py`, `swboundary.py`). This work gives that path an
**inward offset**, done the way the Wing tab offset works today, applied to every cross-section of the tip
bundle: from the same inputs as `build_tip` plus a distance d, write a second bundle for the **inner body**, and have `swboundary` build it as a **second solid in the same part** as the outer Boundary, ready for
Combine/Subtract into a shell of wall d.

Scope: wing + round cap only. Winglets are out of scope (they must not break; they need not be offset).

## Designer rulings (2026-12-07, not reopened)

1. **Inward only.** No outward offset in this work.
2. **Offset every cross-section, cap included, the way the Wing tab offset does today** (designer, 2026-12-07,
   replacing an earlier "re-cap" ruling: "less new stuff"). The bundle's wing sections and cap sections are all
   treated as ribs: each is offset by the true 3D distance d to the outer skin and trimmed where the offset surfaces
   cross. No new cap law, no second `MorphLaw`, no recorded cap-law source. Sections thinner than 2 d vanish; the
   inner body ends where its sections run out. Where a cap section's nose radius is below d its inner offset comes
   to a crease, as deep inward offsets do on the Wing tab today; record it, do not smooth it away. Whether
   SolidWorks' Boundary accepts the creased inner cap is the open question this work answers. A re-capped inner tip
   (a fresh morph cap on the inner wing) is the fallback **only if** SolidWorks refuses; it is not built now.
3. **Second solid, same part.** `swboundary` builds the outer Boundary and then the inner one in the same new part,
   no merge, two solid bodies.

## Ground rules

- **No SolidWorks calls** by any agent (no swcom/swboundary runs, no SW-Agent). SolidWorks runs are handed to the
  designer as a Windows command plus a WSL checker for what comes back.
- Converter work: worktree `~/repos/Airfoil-Converter-tipoffset`, branch `tip-offset` (off fork/main efaf020).
  Push to remote `fork` only (`git push fork tip-offset`); never push to `origin` (Trying-to-Fly), open no PR,
  merge nothing.
- Wing Builder work (test case, STEP checker): worktree `~/repos/Wing-Builder-flared-offset`, branch
  `flared-wing-offset` (off origin/flared-wing 6950b19); push to `origin flared-wing-offset`.
- Never check out a branch in `~/repos/Airfoil-Converter`, `~/repos/Airfoil-Converter-tip` or
  `~/repos/Wing-Builder`; other sessions use them.
- Commit and push each verified step; stage only your own paths; no generated file over 1 MB, no STEP/SLDPRT.
  **No Co-Authored-By or other agent attribution line** in commit messages.
- Core Converter (window, non-tip MCP tools) keeps its no-dependency rule; numpy/scipy only under `tip/` (the
  `tip` extra), as today. No OpenCascade in the Converter.
- Converter tests: `timeout 900 uv run --no-project --with pytest --with 'mcp>=2.3,<3' --with numpy --with scipy python -m pytest -m 'not slow'`.
  The full suite must stay green; **an outer bundle built with no offset must be byte-identical to today's**.
- Timeouts on every long command. Scratch under `~/scratch-wb/tip-offset/`, never `/tmp`.

## Read first

1. Converter `README.md` sections *Offset*, *Wings* (all of it, especially *How the offset is worked out*) and
   *Wing tips*.
2. `src/airfoil_converter/wing_offset.py`: `Skin`, `offset_outline`, `_solve_depth`, `_trim`, `_fill_gaps`,
   `measure_wall`. Reuse its 2D outline machinery where it fits; it is built on a rib `Loft`, so it may need an
   adapter or a law-station skin model rather than a copy.
3. `tip/build.py` (bundle build, `_check_wing_seam`), `tip/source.py` (the `recorded` source kind),
   `tip/law.py` (`MorphLaw.from_source`, the parameters it reads), `tip/layout.py`, `tip/guides.py`,
   `tip/check.py`, `tip/plan.py`, `profile.build_law` / `LawStation`, `mcp/tools_tip.py`, `swboundary.py`
   and the Boundary parts of `swcom.py`.
4. Wing Builder `runs/flared-wing/README.md` and `build.py` (the test case and how it calls the Converter);
   `r1b/MEASURE.md` and `measure.py` (how a built STEP is measured).

## What to build

### 1. Inner wing stations (Converter, `tip/offset.py` or similar)

- Input: the outer `wing-builder-law-stations` record and d (mm, > 0).
- Model the outer wing skin from its stations the way SolidWorks will draw it (sections plus guide curves through
  them). State the model and measure its agreement with the written curves; it must be within 1e-3 mm of them at
  the stations.
- For every outer station plane, the inner section is the set of points in that plane at **3D distance d** from the
  outer skin (not a flat in-plane offset; flare, sweep, taper and twist all tilt the skin out of the plane). Trim
  where the offset surfaces cross. Add stations between outer ones if the blend of two inner sections strays from
  the wall (as `wing_offset` refines), keeping the outer seam-side spacing.
- **Trailing edge.** A blunt outer TE of thickness t: for d large enough the inner upper and lower meet in a sharp
  crossing (a sharp inner TE, wedge wider than the outer). If the inner TE would stay blunt with a strip narrower
  than 0.6 % of the inner attachment chord (the SolidWorks rule from the flared wing, README *Why 0.6 mm*), refuse
  and name the smallest d that gives a sharp inner TE. A sharp outer TE always gives a sharp inner TE.
- **Root.** An open root stays in the same plane (the inner wing ends where the wing does, as `wing_offset` does
  for an open end).
- Emit the inner stations as a `wing-builder-law-stations`-shaped record so the existing tip machinery
  (`build_law`, layout, checks, plan) consumes it unchanged.

### 2. Inner cap: the cap sections offset the same way

- The cap sections of the outer bundle (from `layout`/`cap_station`, the same ones the outer Boundary uses) are
  offset exactly like the wing sections in step 1, against the same skin model, which now includes the cap. Model the
  cap skin from the cap law the outer bundle is built from (it is analytic), not from the written polylines alone.
- Cap sections thinner than 2 d (no inner section left) are dropped. Add sections between the last surviving one and
  the end if the inner body's end needs them to be followed (as `wing_offset` refines), within its section cap.
- **Inner tip point**: the outermost point of the inner body along the span (where its sections shrink to nothing,
  where the upper and lower offsets meet). All inner guides end on it, as the outer guides end on the outer tip point,
  so the existing tip-point recipe (guides' common end vertex) applies unchanged. Say how it is found and how far it
  is from the outer surface.
- Inner guides at the same chord fractions as the outer ones, through every inner section, ending on the inner tip
  point. Where an inward offset has trimmed a section's nose or tail, cut and place the guide points as the Wing tab
  offset does (*How the offset is worked out*: sections cut at their foremost point, halves where creased).
- **Readings, not new rules**: wall over wing and cap between sections (model surfaces, both directions), with min,
  max, 1st/99th percentile and where the extremes sit; every crease (station, side, turn angle); where sections were
  dropped; the inner tip's distance to the outer skin. **Refuse** only if the inner body touches or crosses the outer.
  Wall at every written inner section point must be d within 0.005 mm (≥ d inside a trim zone); between sections,
  report.
- If the cap cannot be offset this way at all (e.g. the inner sections cannot be cut consistently for the guides),
  stop and report what breaks and where, with numbers. Do not switch to the re-cap fallback on your own.

### 3. Inner bundle

- A complete bundle of today's format in its own folder, built by the same code path as the outer one, with every
  curve and feature name prefixed `inner_` (no collisions with the outer bundle in one part): curves, the
  Boundary (`inner_tip_boundary`), the tip sketch. Add an `offset-report.json` (format
  `airfoil-converter-tip-offset-report`, version 1) with d, the wall readings, creases, dropped sections, the inner tip point,
  flags and refusals, plus the outer bundle's manifest SHA-256 so the two cannot be mismatched. List it in the
  manifest; extend `swboundary`'s inventory check to accept it.
- Python API: `tip.build` gains the option (e.g. `inward_offset_mm`) or a sibling function; MCP: `build_tip` gains
  an optional `offset` object `{"inward_mm": d, "folder": ...}` (folder default `<folder>-inner`) and
  `plan_tip` may report the inner layout. A refused offset writes nothing for the inner bundle and says why.

### 4. SolidWorks executor (`swboundary`)

- `python -m airfoil_converter.swboundary <bundle> --inner <inner-bundle> --out <dir> [--pid N]`: validate both
  bundles (hashes, the inner's recorded outer manifest hash), build the outer Boundary exactly as today, then import
  the inner curves, tie the inner tip point, and insert the inner Boundary in the **same part** (no merge).
  Afterwards: exactly two solid bodies, both fault-free, error code 0, each Boundary's read-back counts as planned.
  Export one STEP with both bodies, save, then force-rebuild and re-check the census (the recipe order in the
  Converter README stays as it is). The receipt records both Boundaries.
- Without `--inner`, behaviour and receipt are unchanged. Extend the fake-COM tests (`tests/test_swboundary.py`,
  `tests/test_swcom.py`) to cover the two-body path, an inner refusal (the outer stays, the receipt says the inner
  was refused), and mismatched bundles.

### 5. Tests and the test case

- Converter unit tests: a synthetic straight, untapered, unswept wing with a round cap where the inner wing section
  is the plain 2D offset (check against that analytically), plus a tapered/swept/flared synthetic one; TE refusal
  and the sharp-inner path; seam jets; cap wall gates; bundle names and inventory; MCP `build_tip` with `offset`.
- Wing Builder, branch `flared-wing-offset`: a runner `runs/flared-wing/offset/build_offset.py` that rebuilds r1b's
  outer bundle from the committed inputs (`wing-stations.json`, `cap-law-source.json`, `tip-settings.json`) against
  the pinned Converter commit of this branch (same `git archive` + blob check as `build.py`) and writes outer +
  inner bundles to `C:\Users\M0obo\Documents\ConverterTip\flared-wing-offset\<d>\` for **d = 0.8 and 1.2 mm**;
  a preview (both bodies, cut views at root, mid span, seam, mid cap) and the Windows command; a WSL checker
  `check_offset.py` (OCC env from `build.py`) that reads the returned STEP, confirms two solids, and measures the
  wall between them over wing and cap against the model readings; a short `RUN.md` for the designer.

## Acceptance (offline, before the hand-off)

- Full Converter suite green; outer bundle byte-identical with and without the offset.
- Flared r1b at d = 0.8 and 1.2: inner bundles ready; wall d ± 0.005 mm at every inner section point in the
  model (wing and cap); between-section wall, creases and dropped sections reported; seam checks pass; preview images looked at (the inner body visibly inside, no pinch, no crossing).
- Each step reviewed by a fresh subagent given the code and this spec (not your conclusions) before building on it.

## Not in this plan

Outward offset; the re-capped inner tip (fallback, only if SolidWorks refuses the offset cap); winglet offsets; the Wing tab window; changes to Wing Builder's wing law or cap law; merging
anything; SolidWorks runs.

## Progress

Log each step below with commit hashes and the numbers it produced.

### Steps 1-3 (builder, 2026-12-07)

Commit ad491e5 (code, tests, README *Inner offset*). Re-cap code was never written; the cap sections are offset like
the wing's (ruling 2 as revised in 49cd843).

- `tip/offset.py`: the outer skin model (wing: written sections plus a natural cubic through every point index
  along the span, chord-length, i.e. dense guides; cap: `MorphLaw.evaluate`; blunt strip: straight lines), the
  in-plane offset (each skin point moved d along its 3D normal, its foot slid along the span until the moved point
  lies in the plane), trimming (the offset polyline split at every self and mutual crossing, pieces kept only where
  the global distance to the skin is at least d, chained), the inner tip (bisection along the cap span for the last
  plane still holding an inner section) and end sections down to 1.5 mm chord. Model agreement: exact at the
  stations by construction; windowed section splines within 1.3e-10 mm of the full ones; wing model vs cap law
  in the first cap gap about 2e-4 mm.
- `tip/inner.py`: records → `build_law` (same fractions as the outer) → sections cut at their foremost point into
  `_upper`/`_lower` halves joined as `_sNN_joined`; guides end on `inner_tip_point`; plan with prefix
  `inner_`; written-curve checks; wall readings; `offset-report.json`.
- `build.build_tip_offset` → (outer files, inner files, refusal); outer bytes identical to `build_tip` (test, and
  the r1b manifest of a plain `build_tip` run before the refactor). MCP `build_tip` takes
  `offset: {"inward_mm", "folder"}`; `swboundary` inventory accepts `offset-report.json` (its recipe still expects
  `tip_point`/`tip_boundary`: step 4).
- Tests: `tests/test_tip_offset.py`, 15 tests; full suite 1111 passed, 6 deselected (520 s under load; the
  offset file alone about 4 min, most of it one straight-wing build).

Flared r1b (inputs rebuilt from Wing-Builder-flared-offset `runs/flared-wing`; bundles in
`~/scratch-wb/tip-offset/r1b-<d>/`; outer manifest 300c0d75…, differs from the as-built 0341541f… in cap curve last
digits, numpy 2.5.5 / scipy 1.18.1 here):

| | d = 0.8 | d = 1.2 |
| --- | --- | --- |
| Inner TE | sharp (turn 169.3–179.0°) | sharp (169.1–179.0°) |
| Sections | 63: 34 wing, 26 cap, 3 end | 60: 34 wing, 24 cap, 2 end |
| Dropped | cap stations 61–64 (< 2 d), 1 end section (guide row 7.7e-3 mm from tip) | cap 59–64, 2 end sections |
| Nose creases | wing s20–s34 32.8–58.1°; cap 42–178.9° (two corners 1–9 µm apart on cap s35–s52) | every section, wing 38.1–109.7°, cap/end 109.7–178.9° |
| Inner tip | s = 20.8868 mm, 0.80000002 mm from outer | s = 20.0974 mm, 1.20000002 mm from outer |
| Wall at written points | 0.79986–0.80008 (p1/p99 0.7999984/0.8000003); outside trim zones ±1.0e-4 | 1.19964–1.20009 (p1/p99 1.1999996/1.2000002); outside trim zones ±1.2e-5 |
| Between sections (inner model) | 0.79981–0.80034, p1/p99 0.79993/0.80010, extremes at the end sections' noses | 1.19962–1.20048, p1/p99 1.19991/1.20018 |
| From outer wing / cap | min 0.79682 (nose, stations 23–24) / 0.79773 (cap nose, s 8.9) | min 1.19498 (nose, stations 5–6) / 1.19975 |
| Seam (wall at s34, s35) | 1.8e-5 | 6.6e-6 |
| Flags | creased_nose, double_nose_crease | creased_nose |

Open: SolidWorks acceptance of creased profiles (up to 110° on the d = 1.2 wing) and of the closing inner end (guides
converge on the tip within 0.01–0.25 mm of span from 3–17 mm chords); the inner guides keep 1 % although the Wing
tab starts offset guides at 2 %; blunt inner trailing edges are refused, never built.
