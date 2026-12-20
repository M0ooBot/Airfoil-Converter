# Step 0: one S3F inner body, to see whether SolidWorks builds it

A try-out for [INNER-BODIES.md](../../INNER-BODIES.md), step 0. `build_spike.py` writes one body as a bundle that
`swboundary` builds alone in a new part: S3F's starboard half from the centreline, offset inward by the true 3D
distance, ended in the round closing cap. It calls no SolidWorks and only reads the FW-v1 repo.

    python design/inner-bodies/spike/build_spike.py <FW-v1 repo> in250 --out <new folder>

It needs numpy and scipy (checked with Python 3.12, NumPy 2.4.6, SciPy 1.18.0) and takes about a minute and a half.
Bodies: `in250` (2.5 mm), `in150`, `in165`, `in265`; their cap starts and reaches are pinned in `spike.json`.
A bundle that fails a gate is still written, marked refused, and `swboundary` will not take it.

To build one:

    python -m airfoil_converter.swboundary <bundle> --out <new folder>

or `build-inner.cs` through SW-Agent, with `<bundle>-checks.json` as its `checks`: about 3,000 points that should lie on the
finished body, between the written sections and guides. They come from fresh true offset sections and the closing-cap
rule, not from the written curves.

## What it reads from FW-v1

- `cad/master/s3f/curve-plan.json`: which stations the S3F master was built from.
- `designs/flying-wing-1/studies/s3f/sections.json` and `caprings.json`: those stations, and the outer cap.
- `cad/master/s3f/curves/boundary_guide_*`: the outer guides, whose turn near the tip is the limit for the inner ones.

## Choices worth knowing

- **Guides.** S3F's own chord fractions, except that 47.5 and 50 % became 45 and 55 %. The cap closes at 50 %, and
  its crest is only about 0.01 mm round, so a guide there would turn square into the tip in its last 0.01 mm.
- **The tip.** Two pairs of guides are brought exactly in line there: leading with trailing edge, and upper 5 % with
  lower 95 %. Their last point moves under 0.0001 mm for it.
- **Spacing near the tip.** Nine cap sections about 1 mm of height apart, the last 1.2 mm below the tip. The flared wing's
  1.2 mm body was refused by SolidWorks until its crowded closing sections were left out. Past the last section the guides
  take about nine rows each, no closer than the outer S3F guides' own 0.011 mm.
- **Creased nose.** Left as it is. Where a crease first forms it lies just below the leading-edge cut, so a few centre
  sections carry a corner inside their lower curve.
- **Wall.** Read on the natural cubic through every written curve, and on the model between sections, against the outer
  skin. At least the depth less 0.005 mm everywhere, and no more than 0.005 mm over it below the cap. Sections are
  added where the blend between two strays further. What SolidWorks makes between curves is for its own run to show.
