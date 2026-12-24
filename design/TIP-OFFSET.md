# Inward offset of a round-capped wing

**Superseded for the inner tip (2026-12-21):** an inner body now ends in its own round cap, not in the offset of the outer
cap. See [INNER-BODIES.md](INNER-BODIES.md). The rest is kept as the record.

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

### Review fixes (builder, 2026-12-07)

Commit 0d83f83 answers the review of ad491e5..a99344b (code, tests, README *Inner offset*).

1. **Blunt trailing edge.** A blunt outer edge's strip is offset too (a third branch in the trimmed polyline), so
   small offsets give a blunt inner strip instead of no section. A blunt inner body is built when its strip at the
   cap attachment is at least 0.6 % of the inner attachment chord (three-curve profiles: halves and the strip line;
   sections stop where the strip narrows under 0.011 mm, as the outer cap's do); narrower is refused, naming the
   smallest offset that closes the edge, found by bisection on the real 3D offset (`offset.te_is_sharp`) at the
   three sections the in-plane estimate rates hardest. r1b: d = 0.05 refused (strip 0.5077 mm, 0.535 % of
   94.90 mm), d = 0.25 refused (0.1369 mm, 0.145 %), both naming 0.3238 mm (solved at outer station 33); d = 0.35
   builds sharp (TE turn 148.2–171.4°, 64 sections); 0.8 and 1.2 sharp.
2. **Drawn wall.** Sections are no longer re-sampled by `build_law` (it rounded creases over: 1.19437 at
   d = 1.2). Each is written from its own offset points in halves cut at the nose crease nearest its foremost point
   (within 0.25 mm), or uncreased at the foremost point with points of the outline's curve crowded round it, with a
   point at every guide's chord fraction, thinned to 0.01 mm. The gates measure the natural cubic through every
   written half (4 samples a span), every guide (8 a span), the drawn model between sections (each half its own
   surface; 8 rows between guide points, 48 round the nose) and the outer skin to that model. Records still go to
   `stations.json` (plane and outline per section), not through `build_law`.
3. **Gates refuse.** A failing gate (drawn wall outside d ± 0.005 mm, thicker allowed within 0.25 mm of a
   trimming corner; guides, between-sections and from-outer under d − 0.005 mm; touching; written-curve checks)
   refuses the bundle with the reading in the message; no bundle says ready unless all pass.
4. **Tangent pairs.** The inner body closes on a ridge: its last sections shrink along their own chord, nose end
   aft and tail end forward, so guides from the two ends meet at the tip from opposite sides; guides near the tip's
   own chord fraction arrive across the ridge from the two skins. Chosen: (le, te) gated, (upper 1 %, upper 95 %)
   gated, (upper and lower nearest the tip's fraction) measured only. r1b: 0.018° and 0.019° off opposite at 0.8,
   0.023° and 0.025° at 1.2; the measured pair 135–136° off (not meant to be opposite).
5. **MCP.** The inner folder may not be, lie in, or contain the outer one (refused before anything is written; an
   offset now needs an explicit folder). On any inner failure the result says the outer bundle was published; a
   refused offset removes the files of an inner bundle an earlier build left (those still matching its manifest)
   and the manifest. `build_tip_offset` turns other ValueErrors on the inner path into a refusal. `swboundary`
   loads an inner bundle (prefix `inner_` on the tip point and Boundary, three-curve joins); its executor is
   unchanged (step 4).
6. **Closing end.** Past the last section each guide runs on through the closing body's own sections (chords 2/3,
   1/3, then halving of the last section's), at its chord fraction, until the next row would land within 0.012 mm
   of the inner tip, as `guides.guide_approach` does for the outer; sections with a guide point within 0.012 mm of
   the tip or 0.01 mm of the section before's are dropped. Last segments before: up to 2.27 mm, 82–89.6° off the
   span (d = 1.2); after: 0.016–0.080 mm (0.8) and 0.016–0.094 mm (1.2), 41.5–90° off the span; approach rows
   through closing sections down to 0.16 / 0.19 mm chord.
7. **Refinement.** A section is added halfway between two whose drawn blend strays more than 0.02 d off the wall
   or under d − 0.005 mm (6 passes, gaps over 1 mm). r1b 0.8: two added (wing gaps 18–19 and 20–21, worst 0.0055
   and 0.0053 mm off); 1.2: none.
8. **Creases and checks.** Crease records carry the side (upper, lower, or upper/lower where the two skins'
   offsets cross); corners under 1° are not listed as creases. The law-free gates of `check.py` run on the inner
   bundle (counts and joins, guide tip rows, guide rows on their sections, successive steps, profile planarity,
   strip width when blunt); the law-based ones (written/drawn sections and guides against the law, last station on
   law, guide end tangent, cross-tip pairs and arrival angle to law targets, last approach move, LE side changes)
   have no inner law and are listed as not applicable in the report.
9. **Versions.** `offset-report.json` records Python, NumPy and SciPy. The r1b builds below ran with Python 3.13.15,
   NumPy 2.4.6 and SciPy 1.18.0 (Wing Builder's lock): the outer manifest is then 0341541f…, the as-built r1b's.

Also: the wing model's agreement with the written outer sections is measured and reported (2.2e-4 mm on r1b,
limit 1e-3). Tests: `tests/test_tip_offset.py`, 21 (one, the full blunt build, marked slow, with a quick
section-level counterpart); `-m 'not slow'` suite 1116 passed, 7 deselected, 577–610 s with r1b builds or the review's
analyse.py running beside it (unloaded about 7 minutes).

Flared r1b after the fixes (bundles in `~/scratch-wb/tip-offset/r1b-<d>/`):

| | d = 0.8 | d = 1.2 |
| --- | --- | --- |
| Sections | 65: 36 wing (2 added), 26 cap, 3 end | 60: 34 wing, 24 cap, 2 end |
| Dropped | cap 61–64 (< 2 d); 1 end (guide 0.0077 mm from tip) | cap 59–64; 2 end |
| Cuts | 45 at a crease, 20 at the foremost point | 60 at a crease |
| Creases | wing s21–s36 32.8–58.1° (lower); cap 42.4–173.1° (lower, upper/lower) | every section; wing 38.1–109.7°, cap/end 109.7–178.9° |
| Inner tip | s = 20.88683 mm, 0.80000002 mm from outer | s = 20.09743 mm, 1.20000002 mm from outer |
| Drawn sections | 0.799378–0.801886 (outside trim zones ±2.9e-4) | 1.199801–1.200391 (±1.3e-5) |
| Drawn guides | 0.798031–0.804046 | 1.199860–1.200120 |
| Between sections | 0.797822–0.813766 | 1.199718–1.200484 |
| From outer, min | wing 0.799506, cap 0.799373 | wing 1.199819, cap 1.199877 |
| Last section | end, chord 3.84 mm | end, chord 4.51 mm |
| Reviewer's analyse.py, drawn splines min | 0.799337 | 1.199793 |

### Second review fixes and step 4 (builder, 2026-12-07)

1. **Distinct trailing-edge guides (A1).** A blunt inner body's `te_upper` and `te_lower` guides take approach
   rows at the strip's two corners only while the strip is at least MIN_STEP (0.01 mm) wide; once it has closed
   they run on just forward of the edge, each on its own skin, to the tip. New gate: the least distance between
   rows of two different guides (the tip row apart) must be at least 1e-7 mm (`guide_separation` in the report).
   r1b: 6.5e-7 mm (0.8, upper_01/lower_01 at the nose cut) and 1.35e-6 mm (1.2); the outer bundle's own
   te_upper/te_lower meet in their last four rows, so this is a gate the inner holds and the outer does not.
2. **Tangent pairs from the geometry, end-corrected and checked (A2).** Rule, for any inner body: the closing
   sections are lenses that shrink along their own chord line onto the tip, symmetric about their middle. Gated:
   (le, te) (te_upper when blunt), the two ends of that line; and an upper and a lower guide that are point
   reflections of each other through the tip (the pair with the least |f_upper + f_lower − 2 f*|, both at least
   0.1 of the chord from the tip, f* the tip's fraction on the last section; ties to the pair further out).
   Measured only: the upper and lower guides arriving nearest the tip's chord position, which cross the ridge
   from the two skins. Each gated pair gets the outer guides' end correction (`guides.end_correction`, move at most
   5e-4 mm), and a gated pair more than `swcom.GUIDE_TANGENT_LIMIT_DEG` (0.1°) off opposite on the written guides
   refuses the bundle. r1b 0.8: le/te 0.0122° → 0.0000°, upper_10/lower_95 0.0145° → 0.0000°, moves 2e-6 mm;
   1.2: 0.0210°/0.0242° → 0.0000°, moves 5e-6 mm. (The first try paired upper guides from the two ends: both arrive
   tilted up, so they are not opposite: 6.2° on the synthetic blunt wing, end moves of 0.006–0.031 mm on r1b.)
3. **Guide arrival (A3).** The fixed-fraction end sections are gone. The last 1 mm before the inner tip is left
   to approach rows on the closing body's own sections (chords about 0.8 of the one before, down to 0.12 /
   0.19 mm), and each guide keeps its place relative to the tip in proportion: at fraction f, the tip at f* on the
   last section and f' on a closing one, it takes f' f / f* nose-side and f' + (1 − f')(f − f*)/(1 − f*)
   tail-side. A fixed fraction swung the guides near the tip's chord position past the tip and back as the
   sections' middles drifted onto it. Reading and gate: the largest turn between successive segments with a vertex
   within 1 mm of the tip, at most max(10°, the outer bundle's own largest). A guide whose last row still turns
   more than that into the tip drops trailing approach rows (none on r1b). Before → after, largest turn near the
   tip: 0.8 34.13° (lower_52p5) → 6.55° (lower_50); 1.2 20.9° (lower_52p5) → 10.94° (lower_52p5); the outer
   guides reach 15.4° (flared_lower_50). Last segments 0.014–0.060 mm (0.8) and 0.012–0.094 mm (1.2). The le, te
   and 1–2 % guides still arrive 89.99° off the span with turns under 0.09°: they run along the closing ridge in
   the tip's tangent plane, as the outer's arrive square to the span by construction.
4. **The cut follows the outer nose (found while fixing A7).** Sections were cut at a nose crease within 0.25 mm of
   the foremost point, else at the foremost point; where a lower-side crease was born 0.094 mm from the foremost
   point (r1b 0.8, x = −320) the leading-edge guide jumped, the blend strayed 0.0055 mm thin and 0.0126 mm thick,
   and refinement made it worse. Now the cut is where the outline passes from the upper skin's offset to the
   lower's: the offset of the outer section's nose while it survives the trimming, else the crease where the
   trimmed upper and lower offsets meet. One becomes the other exactly when a crease swallows the offset nose, so
   the guide never jumps; a crease on one skin stays inside its half. r1b now needs no refinement at all.
5. **Any inner failure keeps the outer (A4).** `build_tip_offset` turns any exception on the inner path into a
   refusal naming its type; tested with a broken `build_inner`.
6. **Stale inner removal (A5)** keeps a file that no longer matches the manifest and every file a project record
   names (the same `_project_targets` rule `_publish_tip` uses; if the project owns any feature, all curves stay
   and only the manifest goes). Tested with an edited and a project-owned inner curve, and with an inner bundle
   whose publication fails.
7. **Plane miss gated (A6).** An offset point whose foot did not converge into its plane by 1e-6 mm refuses the
   section; such points are also left out of the tip search's lens.
8. **Refinement and thick walls (A7).** A section is added between two whose blend strays more than 0.005 mm,
   thick or thin (12 passes, gaps over 1 mm); between-section and drawn-guide readings fail beyond d ± 0.005 mm.
9. **Nits (A8).** STRIP_MIN_FRACTION's comment, the unused `te`, and an outer folder of "." (or the root) now
   needs offset.folder.
10. **Step 4: `swboundary --inner`.** `load_pair` validates both bundles; the inner must carry an offset report
   naming this outer manifest, ready, with no refusals, and no feature name may be in both; an inner bundle given
   alone, a mismatched one, or an output folder inside either bundle is refused before SolidWorks. The outer
   Boundary is built as before, then the inner curves (from their own verified snapshot), tip point (tied to the
   inner guides' common end), tangent reading and Boundary (no merge) go into the same part, with the read-back
   checked and exactly two fault-free solids and no sheets required. One STEP, save, forced rebuild and census
   follow as before; the receipt gains `inner` (manifest, outcome, ops, snapshot). If the inner Boundary is
   refused without changing the part's bodies, the outer is exported and saved alone, the receipt says why and
   the command exits 3; if it changed the bodies and still failed, nothing is exported (exit 1). Without
   `--inner` nothing changes. Fake-COM tests: two-body path and order, inner refusal (CLI exit 3), an inner that
   faults after insertion, mismatched / refused / standalone / self-paired bundles, a three-curve join on an outer
   bundle (test_swboundary.py); two Boundaries in one part with read-back and census (test_swcom.py).

Tests: `tests/test_tip_offset.py` 28 (the full blunt build still marked slow, 7.7 min; it passed, te_upper and
te_lower apart), `test_swboundary.py` 18, `test_swcom.py` 97. `-m 'not slow'` suite: 1129 passed, 7 deselected,
616 s with the slow blunt build running beside it.

Flared r1b now (Python 3.13.15, NumPy 2.4.6, SciPy 1.18.0; outer manifest 0341541f…, the as-built one):

| | d = 0.8 | d = 1.2 |
| --- | --- | --- |
| Sections | 57: 34 wing, 23 cap, none added | 55: 34 wing, 21 cap, none added |
| Dropped | cap 61–64 (< 2 d), 58–60 (last mm) | cap 59–64 (< 2 d), 56–58 (last mm) |
| Cuts | 34 at the offset nose, 23 at an upper/lower crease | 11 / 44 |
| Approach | 26 closing sections, chord 30.0 to 0.12 mm | 24, 30.0 to 0.19 mm |
| Inner tip | s = 20.88683 mm, 0.80000002 mm from outer, f* 0.525 | s = 20.09743 mm, 1.20000002 mm, f* 0.515 |
| Drawn sections | 0.798469–0.801886 | 1.198489–1.201060 |
| Drawn guides | 0.799821–0.800114 | 1.199593–1.200105 |
| Between sections | 0.798551–0.802969 | 1.198409–1.203517 |
| From outer, min | wing 0.798542, cap 0.799319 | wing 1.198267, cap 1.199550 |
| Largest turn, last mm | 6.55° (outer 15.4°) | 10.94° (outer 15.4°) |
| Gated pairs | le/te, upper_10/lower_95: 0.0000° | le/te, upper_7p5/lower_95: 0.0000° |

### Final review fixes (builder, 2026-12-07)

No geometry change: the r1b bundles are byte-identical (outer 0341541f…, inner 0.8 b74981a3…, 1.2 600c1f89…).

1. **Inner failures in `swboundary --inner`.** Anything raised in the inner phase (a SolidWorks refusal, a failed
   check, a raw COM error from `InsertCurveFile`) is recorded on the inner's rows and `inner.outcome`, never on
   the outer's. Every Boundary feature the inner phase added (`boundary_features` before and after) is then
   **deleted**, not suppressed: a suppressed failed feature would stay in the saved part with its error and come
   back on an unsuppress, while deleting leaves the outer's part plus the inner curves and tip sketch, which make
   no body; `inner.deleted_features` lists them. If the bodies and Boundary features are then the outer's alone,
   the outer is exported, saved and force-rebuilt as before and the command exits 3; otherwise nothing is
   exported. Fake-COM tests: a feature added with error code 41, a faulty inner body, a raw COM error while
   importing inner curves, a failure whose deletion leaves the bodies changed, and (test_swcom) a second Boundary
   selected through `_boundary_selection` by its `inner_` names.
2. **Nits.** Staged inner curve bytes are re-checked after each import, as the outer's are; the faulty-body
   message names the faulty bodies; the arrival limit is written as max(10°, the outer guides' largest turn).

The Wing Builder STEP check (`runs/flared-wing/offset/check_offset.py`) was reworked in the same round: ON counts
as inside, the exact least skin gap and both wall directions are gated in a ±0.012 mm band outside the trim zones,
and the wall is compared with the model's readings.

### Follow-ups for after the designer's run at b1ef60d (review 4; no code change now)

The designer runs `swboundary --inner` at b1ef60d, so these wait:

- **Compare feature names, not rows.** `_remove_inner_features` and the "outer's alone again" test compare whole
  `boundary_features()` rows (`name|type|code[|warn]`); a change in the outer feature's error or warning flag after
  the inner phase would read as a foreign feature or a changed part. Compare names (and types) only, and report
  the outer's code separately.
- **Messages.** The inner refusal text is embedded in sentences that add their own period, giving "..": strip a
  trailing period before embedding. When the run fails after the outer STEP was already exported (a failed save
  or rebuild), `main` prints "Boundary build failed" and exits 1 without saying the STEP exists; say which
  artifacts were written and that they are not verified.
