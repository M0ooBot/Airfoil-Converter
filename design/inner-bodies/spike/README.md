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

Read from the exported STEPs by `check_step.py`, in mm. All four bodies and both pairs pass.

| | 1.50 | 1.65 | 2.50 | 2.65 |
|---|---|---|---|---|
| Wall minus depth below the cap | -0.0044 / +0.0026 | -0.0046 / +0.0026 | -0.0051 / +0.0033 | -0.0048 / +0.0029 |
| Wall minus depth in the cap | 0.000 / +0.357 | 0.000 / +0.265 | 0.000 / +0.245 | 0.000 / +0.160 |
| Furthest check point off the body | 0.0046 | 0.0049 | 0.0062 | 0.0068 |

| Pair | Gap below the caps | Least gap in the caps | Full report |
|---|---|---|---|
| 1.50 / 1.65 | 0.1489 to 0.1511 | 0.1500 | [step-check-150-165.json](step-check-150-165.json) |
| 2.50 / 2.65 | 0.1467 to 0.1519 | 0.1500 | [step-check-250-265.json](step-check-250-265.json) |

Each is one valid solid with three faces. The 2.50 body is the build with one cap section. Its report calls it `in250b`,
the bundle it was checked against; depth, cap, tip and edge lines are the same as `in250c`'s.

## Commands

    python design/inner-bodies/spike/build_spike.py <FW-v1 repo> in250c --out <new folder>
    python design/inner-bodies/spike/check_gap.py <bundle> <bundle>
    python design/inner-bodies/spike/check_step.py <FW-v1 repo> --bundles <folder of bundles> \
        in250c=<STEP> in265c=<STEP> --pair in250c in265c --out <report.json>

They need numpy and scipy, and `check_step.py` also cadquery-ocp (checked with Python 3.12, NumPy 2.4.6, SciPy 1.18.0,
cadquery-ocp 7.9.3.1.1). A bundle takes about two and a half minutes, as does a gap check; two STEPs and their gap take
two to five. Run them under a memory limit.

- **`build_spike.py`** writes the bundle in one move, and `<bundle>-checks.json` beside it: 3,881 to 4,201 points that
  should lie on the finished body, between the written sections and guides. They come from fresh true offset sections and
  the closing-cap rule, not from the written curves. `build-inner.cs` and `check_step.py` measure them. A bundle that
  fails a gate is still written, marked refused, and `swboundary` will not take it.
- **`check_gap.py`** reads the joint gap between two bundles. Below the caps it must be the depths' difference within
  0.010 mm. Read: 0.1467 to 0.1522 mm for 2.5 / 2.65, least in the bend, and 0.1489 to 0.1508 mm for 1.5 / 1.65. In the
  caps it is never under 0.1499 mm.
- **`check_step.py`** reads what SolidWorks built: one valid solid, the wall to S3F's own outer surface, and the gap.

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
