# Inner bodies: handoff, 2026-12-22 (evening)

The designer paused this work here for a fresh agent. Read [INNER-BODIES.md](../INNER-BODIES.md) first; it is the spec.
This note only says where things stand.

## Branches

- Converter: `inner-bodies` on the `fork` remote (M0ooBot/Airfoil-Converter), reviewed up to 0921244. After that only
  `step_check` counts at four more places toward the other skin (ebefad3). Wing Builder's pin (`CONVERTER_COMMIT`) is now ebefad3.
  Push to `fork` only, never `origin`. Merge nothing and open no PR without the designer.
- Wing Builder: `inner-bodies` on `origin` (M0ooBot/Wing-Builder), head 484446b, which moved the pin.
- No Co-Authored-By or other attribution lines in commits or PRs (designer's rule).

## Where each step stands

| Step | State |
|---|---|
| 0. S3F spike | Done. Six real bodies built in SolidWorks 2026 and checked: 1.40, 1.50, 1.65, 2.50, 2.60, 2.65 mm. They are in FW-v1's `cad/assembly/v0 Manufacture/Offset Wings` (the designer uses the 1.40/1.50 and 2.50/2.60 pairs, clearance 0.1 mm). Checker reports: `spike/step-check-140-150-165.json`, `spike/step-check-250-260-265.json`. |
| 1. One skin model | Done and reviewed (outer_file.py, row_skin.py, offset.py). All later fix rounds, of every step, up to 0921244 were reviewed on 2026-12-22, with no blockers in the closing review. The full suite at 0921244 gave 1519 passed, 2 skipped. |
| 2. Closing cap, pairs, rounding | Built and reviewed (closing.py, rounding.py, bodies.py). The default start moves inboard until the guides use a built row ratio (0.60 or 0.65, no rows dropped), split pairs, refusal names and reasons, re-measure after the cap. The default starts were settled on 2026-12-22 for S3F 1.40/1.50 and 2.50/2.60, flared 0.8/1.2 and Wing B 0.8/1.5: no pair split, all guides at a built ratio (table in the spec's step 2 notes). A start moved more than 10 mm and more than the cap's reach is flagged with a note. |
| 3. Bundles, executor, MCP | Built and reviewed (inner_bundle.py, law_wing.py, step_check.py, swboundary, MCP offset options, general build-inner.cs; old closed-tip code removed). The four review fixes of aa39fcb are tested (2026-12-22): MCP type checks, a root off the centre plane in step_check (`parse_outer_sections(root_anywhere=True)`), `why_no_deepest`, UNC path refusal in build-inner.cs. The record key `root_past_centre_plane_mm` became `root_past_its_plane_mm`. |
| 4a. Wing Builder exporter | Done and reviewed (src/planeopt/outer_sections.py). The shared example fixture is byte-identical in both repos (SHA-256 7493be6b...). |
| 4b. Wing Builder tool | Done: src/planeopt/inner_bodies.py (Converter pinned by commit, wall report, command, `--from-set`), inner_bodies_preview.py (the two pictures), tests against a fake Converter, README and skill. Run end to end at 0921244, whose generator source is the same as the pinned ebefad3's, on S3F (1.4, 1.5, 2.5, 2.6), flared (0.8, 1.2) and Wing B (0.8, 1.5): exit 0, and all 1,216 curve files byte-identical to the sets the SolidWorks parts were built from. The full suite with the pin at ebefad3 gave 1537 passed, 42 skipped; the slow test that runs the real pinned Converter ran and passed. |
| 5. Acceptance | The general code's bundles were built in SolidWorks on 2026-12-22: S3F 1.40, 1.50, 2.50 and 2.60, flared 0.8 and 1.2, Wing B 0.8 and 1.5. Each is one solid without faults, and all eight pass `step_check`. Parts and STEPs: `C:\Users\M0obo\Documents\ConverterTip\inner-bodies\general-554e1c4-parts`. The 0.8 mm flared body has no thin spot at its tip any more, the 1.2 mm one that SolidWorks refused on 2026-12-07 builds, and a 4 mm S3F body is refused by name (deepest 3.62 mm) while 1.5 mm still builds. The spec's 1.65 and 2.65 mm were not built with the general code: the designer uses the 0.1 mm pairs 1.40/1.50 and 2.50/2.60 instead, and the spike has built and checked 1.65 and 2.65. Left: the one test build below. |

## SolidWorks

- The designer allowed SolidWorks use for the eight builds, then **paused** all of it again on the evening of 2026-12-22. Ask before using it again.
- `build-inner.cs` was changed after those builds (1d340a2, a skin cut at every section is accepted) and has **not been run since**. One test build with it is what is left to do, once the designer allows SolidWorks again.
- Build route that works (SW-Agent only, never raw COM): `sw_run_snippet` with the general `design/inner-bodies/build-inner.cs`, effects edits-open-document, newDocument part, writeContract agent-v1, recoveryPolicy agent-managed, `params.bundle` = the bundle folder's **Windows** path. Then save with `Kit.Docs.FirstSaveOpenPart(title, path)` into an empty folder after activating the part, export with `Kit.Docs.Export`, and close only our own saved parts.
- Bundle copies ready to build: `C:\Users\M0obo\Documents\ConverterTip\inner-bodies\general-554e1c4\{s3f,flared,wing-b}`, written at 554e1c4 (WSL copy `~/scratch-wb/inner-sets-554e1c4`). The older `general` folder there, written at 2c0bb8c, turned out byte-identical, so 58f0e6b and ea4be02 change nothing in these eight bodies.
- Check each STEP with `python -m airfoil_converter.tip.step_check <set> inNNN=<STEP> ... --out report.json`.

## Designer rulings in this work

- 2026-12-20: errors under 0.01 mm do not matter, because the printer cannot print them. Never rebuild a part or hold work up for one. Real faults (crossing skins, slits, wrong settings) count at any size.
- Built wall limit 0.006 mm, planned 0.005 mm (rule 1).
- The other rulings are in the spec.

## Known limits (in the spec)

Slid nose points accepted, up to about 0.04 mm off; swept kinks can over-read the wall by about 0.06 mm (the STEP check measures separately); blunt inner trailing edges refused (a NACA 0012 edge stays blunt to about 0.57 x its thickness in depth); trailing edges as round as a nose refused; the place check can miss a one-point rotation above about 620 cosine-spaced points; E340's skin overlap would be refused above about a 300 mm chord.

## Known issues

- A depth named in a refusal ("deepest", "sharp from", "works") can itself be refused on some wings.
- "The offset runs out before that edge is sharp" can be false on a thin blunt tip.
- The growing steps of the search for a cap start can skip a good start.
- The foot search can still over-read at a nose joint with negative curvature.
- `edge_blunt` looks only as far as the end of the lowest possible cap.
- `step_check` counts three faces as planned without comparing edges and vertices.
- `step_check` fails a pair of ridges when the way across the groove starts in one ridge's own material: only air all the way is excused.
- Near the tip a crossed sliver up to about 0.2 mm long and 0.007-0.014 mm wide can go unseen by `step_check` when no sample's line meets it (4 of 8 tries on S3F 2.60), so "narrower than the sample spacing" in the spec means its width.
- A periodic face is never settled, so any negative reading on one fails.
- The note on a moved cap start can name the same station twice where stations are over 10 mm apart.
- An absurdly large whole number raises a raw OverflowError in `tools_tip`.
- A few USA 35B depths near 2.975 mm at 130 mm chord are refused.

## How the work was run

- One coordinator wrote the spec and briefs, Opus subagents built, and a fresh subagent reviewed every change before the next step. At most 3 agents at once.
- Heavy runs (over a minute or over 1 GB) are serial under `flock ~/scratch-wb/heavy.lock systemd-run --user --scope -p MemoryMax=6G <cmd>` (a second lock, heavy2.lock, allows one more capped job). Running out of memory takes down the whole WSL machine.
- Python: `uv run --no-project --python 3.12.13 --with numpy==2.4.6 --with scipy==1.18.0 [--with cadquery-ocp==7.9.3.1.1] [--with pytest] [--with mcp] python ...`. Full suite about 40-50 minutes.
- Scratch lives in `~/scratch-wb`, never /tmp. Review scripts worth reusing: `inner-review7-work/bf.py` (fast brute-force wall), `inner-review8-work` (gap search), `inner-review13-work` (step 2 wall and pairs).
- FW-v1 is read only except the Offset Wings folder.

## Suggested next steps

1. With the designer's go-ahead for SolidWorks, and not before: one test build with the changed `build-inner.cs`.
2. The designer's word on merging both branches.
