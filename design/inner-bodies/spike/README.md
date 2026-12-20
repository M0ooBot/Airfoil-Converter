# Step 0: S3F inner bodies, to see whether SolidWorks builds them

A try-out for [INNER-BODIES.md](../../INNER-BODIES.md), step 0. `build_spike.py` writes one body as a bundle that can be
built alone in a new part: S3F's starboard half from the centreline, offset inward by the true 3D distance, ended in the
round closing cap. Nothing here calls SolidWorks except `build-inner.cs` and `diagnose-inner.cs`, which run through
SW-Agent. The FW-v1 repo is only read.

## Bodies and settings (`spike.json`)

| Body | Depth | Cap sections | Guide row ratio |
|---|---|---|---|
| `in250c` | 2.5 mm | 1 | 0.60 |
| `in265c` | 2.65 mm | 1 | 0.60 |
| `in150b` | 1.5 mm | 3 | 0.65 |
| `in165b` | 1.65 mm | 3 | 0.65 |

- **`cap_sections_up_to`**, for all bodies or one: cap sections are written up to this fraction of the reach. Above it
  the guides alone shape the cap, with a row at each of nine heights all the same. The default and recommended setting is
  0.15, **one cap section**. What SolidWorks made of the others, always beside all 36 guides:
  - 2.5 mm: nine, eight, seven or five refused. Three built, but the saved copy did not reopen as the same solid, on two
    separate builds. One builds, saves and reopens the same, and fits better at the crest (0.0068 against 0.029 mm).
  - 2.65 mm: nine, three or two refused, one builds. Three also built without the two 1 % guides, but 0.065 mm off at the
    crest.
  - 1.5 and 1.65 mm: built with three, and keep that setting (0.34) so their bundles can be made again as they were.
- **`guide_row_ratio`**: past the ninth height each guide row stands at this times the s before it, s = sqrt(1 - h / R).
  At 0.60 the thicker 1.5 and 1.65 mm caps turned a guide more near the tip than the outer S3F guides do.
- **`fw_v1_sha256`**: the FW-v1 files the pinned cap starts and reaches were worked out on. Any other file is refused.

Creased noses build as they are, so the body with a rounded nose (`in250r`) was dropped.

## What SolidWorks built (2026-12-20)

Read from the final STEPs by `check_step.py`, in mm. All four bodies and both pairs pass.

| | 1.50 | 1.65 | 2.50 | 2.65 |
|---|---|---|---|---|
| Wall minus depth below the cap | -0.0045 / +0.0029 | -0.0046 / +0.0031 | -0.0052 / +0.0036 | -0.0049 / +0.0035 |
| Wall minus depth in the cap | 0.000 / +0.357 | 0.000 / +0.265 | 0.000 / +0.245 | 0.000 / +0.160 |
| Cap off its intended shape, up to the last 2 mm | 0.0006 | 0.0005 | 0.0004 | 0.0006 |
| Cap off its intended shape, last 2 mm under the tip | 0.0094 | 0.0030 | 0.0027 | 0.0021 |
| Furthest check point off the body | 0.0046 | 0.0049 | 0.0062 | 0.0068 |

| Pair | Gap below the caps | Least gap in the caps | Full report |
|---|---|---|---|
| 1.50 / 1.65 | 0.1489 to 0.1511 | 0.1500 | [step-check-150-165.json](step-check-150-165.json) |
| 2.50 / 2.65 | 0.1467 to 0.1522 | 0.1500 | [step-check-250-265.json](step-check-250-265.json) |

Each is one valid solid with three faces: upper skin, lower skin and the flat root. The walls are against the outer surface
through the stations of the S3F SolidWorks master. The older segmented S3F STEP differs from that surface by up to about
0.04 mm in the bend, so walls read against it will differ by as much.

## Commands

    python design/inner-bodies/spike/build_spike.py <FW-v1 repo> in250c --out <new folder>
    python design/inner-bodies/spike/check_gap.py <bundle> <bundle>
    python design/inner-bodies/spike/check_step.py <FW-v1 repo> --bundles <folder of bundles> \
        in250c=<STEP> in265c=<STEP> --pair in250c in265c --out <report.json>

They need numpy and scipy, and `check_step.py` also cadquery-ocp (checked with Python 3.12, NumPy 2.4.6, SciPy 1.18.0,
cadquery-ocp 7.9.3.1.1). A bundle takes about two and a half minutes, as does a gap check; two STEPs and their gap take
about four. Run them under a memory limit.

- **`build_spike.py`** writes the bundle in one move, and `<bundle>-checks.json` beside it: 3,881 to 4,201 points that
  should lie on the finished body, between the written sections and guides. They come from fresh true offset sections and
  the closing-cap rule, not from the written curves. `build-inner.cs` and `check_step.py` measure them. A bundle that
  fails a gate is still written, marked refused, and `swboundary` will not take it.
- **`check_gap.py`** reads the joint gap between two bundles. Below the caps it must be the depths' difference within
  0.010 mm, which each body's own 0.005 mm wall limit allows; in the caps at least that difference less 0.001 mm. Read:
  0.1467 to 0.1522 mm for 2.5 / 2.65, least in the bend, and 0.1489 to 0.1508 mm for 1.5 / 1.65. In the caps never under
  0.1499 mm.
- **`check_step.py`** reads what SolidWorks built. Its limits, all in mm:
  - the planned number of faces, one of them flat (the root, at x = 0), and one valid solid, right side out;
  - wall at most **0.006** under the depth anywhere and over it below the cap: the 0.005 the written curves are held to,
    and 0.001 for SolidWorks following them between and along the curves. The four bodies need 0.0002 of that;
  - in the cap every sample, not only the check points, within 0.020 of the intended cap, 0.150 in the last 2 mm under the
    tip, where no section holds the skin. The wall has no upper limit there, so this is what stops a dent. The intended cap
    is made afresh from true offset sections and the closing rule;
  - check points within the same two limits of the body;
  - pair gap as in `check_gap.py`. No extra measuring tolerance was needed.

  It samples the skin so that none of it lies further from a measured point than about 3.1 mm on the wing, 1.8 mm from the
  wing-to-fin run up, 0.7 mm along the nose and tail, 0.25 mm in the cap and 0.12 mm at the crest. A defect narrower than
  that can go unseen unless it changes the faces. A bundle is refused when its hashes do not match, its report does not
  pass, or its check points are not the file pinned in that report (in `spike.json` for the four bodies here, which are
  older than the pin).

`tests/test_inner_body_checks.py` holds both checkers to synthetic bodies and inputs, at least one for every limit above.
Each limit was switched off or made ten times looser in turn (49 changes), and a test failed every time. The tests that need a
solid are skipped without cadquery-ocp. The intended cap itself needs the FW-v1 files, so no test covers it; it was checked
on real bodies with dents 0.05 to 0.3 mm deep put in their caps, which all failed.

## Choices worth knowing

- **Guides.** S3F's own chord fractions, except that 47.5 and 50 % became 45 and 55 %. The cap closes at 50 %, and its
  crest is only about 0.01 mm round, so a guide there would turn square into the tip in its last 0.01 mm.
- **The tip.** Two pairs of guides are brought exactly in line there: leading with trailing edge, and upper 5 % with
  lower 95 %. Their last point moves under 0.0001 mm for it.
- **Creased nose.** Where a crease first forms it lies just below the leading-edge cut, so a few centre sections carry a
  corner inside their lower curve.
- **Wall.** Read on the natural cubic through every written curve, between the sections, and past the last section
  between the guides, against the outer skin. At least the depth less 0.005 mm everywhere, and no more than 0.005 mm over
  it below the cap. Sections are added where the blend between two strays further.
