# Step 0: one S3F inner body, to see whether SolidWorks builds it

A try-out for [INNER-BODIES.md](../../INNER-BODIES.md), step 0. `build_spike.py` writes one body as a bundle that
`swboundary` builds alone in a new part: S3F's starboard half from the centreline, offset inward by the true 3D
distance, ended in the round closing cap. It calls no SolidWorks and only reads the FW-v1 repo.

    python design/inner-bodies/spike/build_spike.py <FW-v1 repo> in250b --out <new folder>

It needs numpy and scipy (checked with Python 3.12, NumPy 2.4.6, SciPy 1.18.0) and takes about a minute and a half.
Bodies: `in250b` (2.5 mm), `in265b`, `in150b`, `in165b`. Their cap starts and reaches are pinned in `spike.json`, with the
two settings described below. The first recipe (`in250`, `in265`, nine cap sections) is in the history at 82bc20e.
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
- **`cap_sections_up_to`** (0.34 of the reach). Cap sections are written only up to here, three of them; above it the
  guides alone shape the cap. SolidWorks refused `in250` with five or more of nine cap sections beside all 36 guides. It
  built the body with none, one or three, and with all nine beside only the two edge guides. Every guide still has a row
  at each of the nine heights. With no section to check the wall there, the guide rows and the drawn guides are gated.
- **`guide_row_ratio`** (0.6; 0.65 for the two thinner walls). Past the ninth height each guide row stands at this times
  the s before it, s = sqrt(1 - h / R). At 0.6 the thicker 1.5 and 1.65 mm caps turned a guide more near the tip than the
  outer S3F guides do (28.1 and 27.2 degrees against 26.1).
- **Creased nose.** Left as it is. Where a crease first forms it lies just below the leading-edge cut, so a few centre
  sections carry a corner inside their lower curve.
- **Wall.** Read on the natural cubic through every written curve, and on the model between sections, against the outer
  skin. At least the depth less 0.005 mm everywhere, and no more than 0.005 mm over it below the cap. Sections are
  added where the blend between two strays further. What SolidWorks makes between curves is for its own run to show.
