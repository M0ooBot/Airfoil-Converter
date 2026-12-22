# Inner bodies: handoff, 2026-12-22

The designer paused this work here for a fresh agent. Read [INNER-BODIES.md](../INNER-BODIES.md) first; it is the spec.
This note only says where things stand.

## Branches

- Converter: `inner-bodies` on the `fork` remote (M0ooBot/Airfoil-Converter), head aa39fcb when this note was written.
  Push to `fork` only, never `origin`. Merge nothing and open no PR without the designer.
- Wing Builder: `inner-bodies` on `origin` (M0ooBot/Wing-Builder), head aac5c3c.
- No Co-Authored-By or other attribution lines in commits or PRs (designer's rule).

## Where each step stands

| Step | State |
|---|---|
| 0. S3F spike | Done. Six real bodies built in SolidWorks 2026 and checked: 1.40, 1.50, 1.65, 2.50, 2.60, 2.65 mm. They are in FW-v1's `cad/assembly/v0 Manufacture/Offset Wings` (the designer uses the 1.40/1.50 and 2.50/2.60 pairs, clearance 0.1 mm). Checker reports: `spike/step-check-140-150-165.json`, `spike/step-check-250-260-265.json`. |
| 1. One skin model | Done and reviewed (outer_file.py, row_skin.py, offset.py). Last fixes 58f0e6b (crossing between stations, near-clear pieces) are **not yet reviewed**. |
| 2. Closing cap, pairs, rounding | Built and reviewed once (closing.py, rounding.py, bodies.py). The fix round ea4be02 is **not yet reviewed**: default start now moves inboard until the guides use a built row ratio (0.60 or 0.65, no rows dropped), split pairs, refusal names and reasons, re-measure after the cap. The default starts for the S3F pairs, flared and Wing B were never finished (commands in `~/scratch-wb/inner-step2/q12.sh`); the defaults table in the spec's step 2 notes is stale. |
| 3. Bundles, executor, MCP | Built and reviewed (inner_bundle.py, law_wing.py, step_check.py, swboundary, MCP offset options, general build-inner.cs; old closed-tip code removed). The four review fixes are in **WIP commit aa39fcb, untested**: MCP type checks, root plane off the centre plane in step_check (`parse_outer_sections(root_anywhere=True)`), `why_no_deepest`, UNC path refusal in build-inner.cs. Run test_tip_offset, test_tip_inner_bundle, test_inner_body_checks, test_mcp_tip and test_swboundary (about 20 min); if they pass, recommit without the WIP label, then review. The record key `root_past_centre_plane_mm` became `root_past_its_plane_mm`. |
| 4a. Wing Builder exporter | Done and reviewed (src/planeopt/outer_sections.py). The shared example fixture is byte-identical in both repos (SHA-256 7493be6b...). |
| 4b. Wing Builder tool | **WIP commit aac5c3c, never run**: src/planeopt/inner_bodies.py (Converter pin by commit via git archive, export, subprocess call, wall report, CLI, --from-set). Missing: inner_bodies_preview.draw_previews (side and front pictures), tests (fast ones need a fake converter; one real run marked slow), README and skill entry, the S3F, flared and too-deep runs. Scratch and reference pictures: `~/scratch-wb/wb-step4b`. |
| 5. Acceptance | Not started. No SolidWorks build of the general code yet. |

## SolidWorks

- The designer allowed SolidWorks use for this work, then asked to **pause** it on 2026-12-22. Ask before using it again.
- One build was cancelled part way: an untitled **Part1** of ours may still be open in SolidWorks (not dirty). Close it without saving once the designer says SolidWorks is free.
- Build route that works (SW-Agent only, never raw COM): `sw_run_snippet` with the general `design/inner-bodies/build-inner.cs`, effects edits-open-document, newDocument part, writeContract agent-v1, recoveryPolicy agent-managed, `params.bundle` = the bundle folder's **Windows** path. Then save with `Kit.Docs.FirstSaveOpenPart(title, path)` into an empty folder after activating the part, export with `Kit.Docs.Export`, and close only our own saved parts.
- Bundle copies ready to build: `C:\Users\M0obo\Documents\ConverterTip\inner-bodies\general\{s3f,flared,wing-b}`. They were written at 2c0bb8c, before 58f0e6b and ea4be02, so regenerate them from the current head first (`~/scratch-wb/inner-step3-out` has the old ones and the commands in the step 3 README).
- Check each STEP with `python -m airfoil_converter.tip.step_check <set> inNNN=<STEP> ... --out report.json`.

## Designer rulings in this work

- 2026-12-20: errors under 0.01 mm do not matter, because the printer cannot print them. Never rebuild a part or hold work up for one. Real faults (crossing skins, slits, wrong settings) count at any size.
- Built wall limit 0.006 mm, planned 0.005 mm (rule 1).
- The other rulings are in the spec.

## Known limits (in the spec)

Slid nose points accepted, up to about 0.04 mm off; swept kinks can over-read the wall by about 0.06 mm (the STEP check measures separately); blunt inner trailing edges refused (a NACA 0012 edge stays blunt to about 0.57 x its thickness in depth); trailing edges as round as a nose refused; the place check can miss a one-point rotation above about 620 cosine-spaced points; E340's skin overlap would be refused above about a 300 mm chord.

## How the work was run

- One coordinator wrote the spec and briefs, Opus subagents built, and a fresh subagent reviewed every change before the next step. At most 3 agents at once.
- Heavy runs (over a minute or over 1 GB) are serial under `flock ~/scratch-wb/heavy.lock systemd-run --user --scope -p MemoryMax=6G <cmd>` (a second lock, heavy2.lock, allows one more capped job). Running out of memory takes down the whole WSL machine.
- Python: `uv run --no-project --python 3.12.13 --with numpy==2.4.6 --with scipy==1.18.0 [--with cadquery-ocp==7.9.3.1.1] [--with pytest] [--with mcp] python ...`. Full suite about 40-50 minutes.
- Scratch lives in `~/scratch-wb`, never /tmp. Review scripts worth reusing: `inner-review7-work/bf.py` (fast brute-force wall), `inner-review8-work` (gap search), `inner-review13-work` (step 2 wall and pairs).
- FW-v1 is read only except the Offset Wings folder.

## Suggested next steps

1. Test and finish aa39fcb (step 3 fixes).
2. One fresh review of 58f0e6b + ea4be02 + aa39fcb together; finish the default-start runs and update the spec table.
3. With the designer's go-ahead for SolidWorks: regenerate the general sets and build S3F (1.40/1.50, 2.50/2.60), flared 0.8/1.2 and Wing B 0.8/1.5, then step_check them.
4. Finish step 4b (previews, tests, S3F and flared runs), then review.
5. Step 5 acceptance as the spec's table says.
