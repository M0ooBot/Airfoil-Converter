# Inner bodies: true offsets of any Wing Builder wing, ended in a round closing cap

Status: **approved 2026-12-20. Step 0 is done: all four S3F bodies are built in SolidWorks 2026 and pass their checks
([results](inner-bodies/spike/README.md)). Steps 1-5, the general feature, are being built.** Branch `inner-bodies` (off
`tip-offset` c0e2362). Replaces the cap ruling of 2026-12-07 in `TIP-OFFSET.md` for all wings.
Paused 2026-12-22 for a fresh agent: see [the handoff](inner-bodies/HANDOFF.md).

## Goal

From any Wing Builder wing (with or without a winglet) and a list of depths, make one SolidWorks solid per depth: the
wing offset inward by the true 3D distance, ended in a smooth round cap. The designer cuts print joints and hollows
from these bodies by hand. First target: FW-v1 **S3F** at **1.5, 1.65, 2.5 and 2.65 mm** (two joint pairs, 0.15 mm
clearance each).

## Designer rulings (2026-12-20)

1. Bodies run the whole wing, centreline to winglet. The designer cuts them.
2. The inner body follows the true offset, then ends in its own round cap. The outer cap's sections are no longer
   offset to a point. This applies to every wing.
3. Depths may end at different heights.
4. If a creased inner nose causes trouble it may be rounded slightly, both bodies of a pair the same way, the wall only
   ever getting thicker.
5. It is a general Wing Builder feature. S3F is a test case, not a special path.

## Rules

1. **Wall.** Below the cap the distance to the outer skin is d within 0.005 mm as planned and 0.006 mm as built, read from
   the STEP. In the cap it is at least d less the same limit. Designer, 2026-12-20: errors under 0.01 mm do not matter,
   because the printer cannot print them. Never rebuild a part for one.
2. **Closing cap.** At each plane above the start plane, take the true offset section there and shrink it inside itself
   by k = sqrt(1 - (h / R)^3), h the height above the start along the winglet, R the reach. It starts with zero slope and
   curvature change and ends round. It closes at 50 % chord. Symmetric sections scale about that point. Cambered ones
   must be checked for containment, and shrink along the camber line and in thickness separately where plain scaling
   leaves the true section. (A fresh Wing Builder morph cap was tried and cuts 0.0004-0.27 mm into the wall on S3F.)
3. **Where the cap goes.** Start above the top print seam given by the caller, where the body is at least 1.0 mm thick;
   reach 0.35 of the chord there; end at least 0.3 mm below the height where the true offset runs out; side-view outline
   radius at least 5 mm; and its guides drawn at row ratio 0.60 or 0.65 with no rows dropped (rule 7), the layouts
   SolidWorks has built. Default is the furthest start that meets all five. Only when no start meets the fifth does it fall
   back to the furthest that meets the first four, with ratio 0.70 or rows dropped, flagged as never built. The caller may
   pin a start.
4. **Pairs.** The caller may name depth pairs. A pair shares its start plane, and the deeper body's reach is shortened
   until the gap between the caps is at least the pair's clearance less 0.001 mm.
5. **Nose rounding** is off by default. When asked for, one radius applies to both bodies of a pair. Report the extra wall
   and how far the nose moves aft, by region.
6. **Refusals are per depth**: say why, and name the deepest offset that works. The other depths still build.
7. **What gets written** (learned in step 0, the reasons are in the spike README). Upper and lower halves joined at the nose,
   creased noses left as they are. One cap section, at 0.15 of the reach or less; guide rows alone shape the rest of the cap.
   No guide within 2.5 % of the chord fraction the cap closes at. Guide rows near the tip spaced by the ratio 0.60, or 0.65 where
   0.60 turns a guide past its limit, chosen by measuring. Two pairs of guides exactly in line at the tip.

## What the probe measured on S3F (model only, no SolidWorks)

| Depth | 1.5 | 1.65 | 2.5 | 2.65 |
|---|---|---|---|---|
| True offset runs out at height y (mm) | 93.7 | 92.4 | 75.8 | 72.5 |
| Cap start y / reach (mm), pinned for S3F | 80.0 / 9.76 | 80.0 / 8.59 | 60.2 / 10.38 | 60.2 / 8.82 |
| Cap end y (mm) | 89.6 | 88.5 | 70.4 | 68.8 |
| Wall minus depth in the cap, min / max (mm) | 0.000 / 0.357 | 0.000 / 0.265 | 0.000 / 0.245 | 0.000 / 0.160 |
| Thickness at 0 / 50 / 90 % of the reach (mm) | 1.62 / 1.10 / 0.42 | 1.32 / 0.87 / 0.31 | 1.34 / 0.86 / 0.30 | 1.04 / 0.64 / 0.20 |
| Nose creased for good from | wing_s066 | wing_s063 | wing_s045 | wing_s042 |

Top print seam: fin_s036, y 35.4. Below the caps the wall between stations is within -6.3 / +5.6 um of d except
fin_s042-s044 at 2.65 (+28 um, above its cap start). Pair gaps 0.1497-0.1503 mm away from nose and tail; the sharp
trailing edges leave 1.4-2.2 mm chordwise. No sections cross. A 0.2 mm nose radius adds at most 0.05 mm of wall
mid-panel and 0.12-0.18 mm from the bend end up.

![Side view](inner-bodies/s3f-winglet-side.png)
![Front view](inner-bodies/s3f-winglet-front.png)

Probe scripts and data: `~/scratch-wb/winglet-offset-probe` (WSL). Copy what the tests need into the repo; do not depend
on that folder.

## What to build

### Step 0. SolidWorks go / no-go: done, go

All four S3F bodies built without rounding. What it taught is rule 7. The code in `inner-bodies/spike/` is the proven
reference: steps 1-3 move its working parts into `src` and must give the same S3F bodies. Keep the spike as the record.

### The file between the two repos: `wing-outer-sections` version 1

Wing Builder writes it, the Converter reads it. Both sides are built against this text, with one small shared example
committed in both repos as a test fixture (byte-identical).

    {"format": "wing-outer-sections", "version": 1, "units": "mm",
     "name": "S3F",
     "source": {"generator": "...", "files": {"<path>": "<sha256>"}},
     "axes": {"outboard": [x,y,z], "up": [x,y,z], "aft": [x,y,z]},
     "nose_index": 240,
     "sections": [{"name": "wing_s000", "kind": "wing", "points": [[x,y,z], ...]}, ...],
     "tip_point": [x,y,z] or null}

- Starboard half, root first, in the aircraft's own origin and axes. `axes` are unit vectors along the coordinate axes.
- `kind` is `wing`, `winglet` (bend included) or `cap`, in that order; `winglet` and `cap` may be absent. The first
  section lies in the centre plane.
- Every section has the same number of points, upper trailing edge to nose to lower trailing edge, and point n means the same
  place on the profile in each. `points[nose_index]` is the leading edge. Each section is planar within 1e-6 mm.
- A blunt trailing edge is the gap between the first and last point; a sharp one repeats the point exactly.
- `tip_point` is where the outer cap closes, if it closes on a point.
- Full double precision, no rounding. The reader refuses an unknown version, non-finite numbers, crossing or repeated
  sections, and uneven point counts, naming the section. It also refuses, naming the section: a nose_index that is not
  the section's most forward point, points that do not run upper trailing edge, nose, lower trailing edge (each half
  moving steadily along the chord), points that are not at the same place along the chord as on the first section, a section
  that crosses itself, axes that are not right-handed (outboard = up x aft) or whose aft runs forward along the first
  section, and a tip_point that does not lie beyond the last section. The first two allow 1e-3 of the chord. The place
  along the chord allows 0.005, because an airfoil that changes along the span moves its points (S1221 to USA 35B by
  0.0038). The exporter allows the same. A section turned round by one point shifts 0.0065 on 481 points, more on fewer.
  With more than about 620 cosine-spaced points, or 800 evenly spaced ones, it shifts under 0.005 and is not caught.
  The upper and lower skins may overlap by up to 0.005 mm, as resampling a sharp trailing edge can leave them. A section
  that crosses itself, its trailing-edge segment included, is laid flat and every point before the nose is moved 0.005 mm
  to the upper side, square to the line from the nose to the middle of the trailing edge. It is refused if it still
  crosses, so a skin that loops over itself is refused at any size. The exporter does the same.

### Step 1. One skin model for every wing (Converter, `tip/offset.py`)

- Input is a list of outer sections root to tip, the cap's sections included, as one row surface. No `MorphLaw` is
  needed, so wings whose cap was moved after the law (S3F) work.
- Evaluate only the rows needed (done, 7cf9ddc).
- The foot search stalling where station spacing jumps is fixed (d6953e9).
- A section that has run out ends the body; it is no longer a refusal (`sharp_offset`, `inner_geometry`). `find_tip`'s search along
  the cap span becomes a run-out search along the stations.
- Add stations where the wall between them leaves 0.005 mm. Do not widen the limit.

Known limits, left as they are:

- The reader accepts a section whose points are slid 2 to 3 places round the nose. The body can then be up to 0.04 mm off
  with no warning. No known generator writes such a file.
- At a swept kink along the span the distance search can read up to about 0.06 mm too much wall, because it looks for the
  second foot on one row only. Wing Builder's bends are smooth, so no current wing has one. The check of the built STEP
  measures separately and would show it.
- Where a section has a waist too thin for the offset, only the main part of the offset is built. The body carries a note
  naming the section and the depth (`InnerBody.notes`), for step 3 to show.

### Step 2. Closing cap, pairs and rounding (Converter)

Rules 2-6. The guides end on the cap's tip point with opposite guides in line there, as the outer recipe needs. Remove
the old closed-tip code (`_approach`, `_lens` and friends) once nothing uses it.

Built in `tip/closing.py` (the cap, its start, pairs), `tip/rounding.py` (noses) and `tip/bodies.py` (one body per depth,
its guides, measurements and refusals). `bodies.build(wing, depths, pairs, top_seam, starts, reaches, nose_radius)` returns
the bodies in memory; files are step 3's. The old closed-tip code stays until step 3, because today's `--inner` uses it.

How the rules were read where they left room:

- **Turn limit.** A `wing-outer-sections` file does not carry the outer guides' last rows, so their own turn cannot be
  measured. The limit is 26.11 deg, what S3F's outer guides turn, which SolidWorks builds. The caller can give another.
- **Row ratio.** 0.60, then 0.65. Where both turn a guide past the limit, 0.70 is tried, which SolidWorks has not built
  (`guide_row_ratio_built_before` is false). Where that fails too, the guide's last rows are dropped, as the spike does.
  By rule 3 a default start only comes to this when no start allows 0.60 or 0.65 without dropped rows.
- **Guides drawn as built (rule 3's fifth condition).** From the furthest start that meets the first four, the start is
  moved inboard 0.25 mm at a time, 16 times, then twice as far each time, but by no more than 8 mm or a fifth of the way
  moved so far, down to the seam or to 0.5 mm short of the root (a section has to fit below the start), until the guides of
  every cap in it can be drawn at 0.60 or 0.65 with none dropped; then narrowed to 0.01 mm. If none can, the first start
  stays and `cap.guides_as_built` is false. `cap.start_moved_in_mm` says how far it was moved. Past 10 mm and past the cap's
  own reach the body also gets the flag `cap_start_moved_far_in` and a note with the distance and the reason: on the FW wing
  at 1.0 mm the start moves about 93 mm, from fin_s015 to fin_s001.
- **Pairs.** The clearance is the difference of the depths. The shared start is the furthest that works with the deeper
  cap already shortened. The plan uses half of the 0.001 mm; if the drawn caps still lose it, the reach is cut by 1 % and
  the body made again, four times at most, and `cap.guides_as_built` is worked out again for the shorter cap. Depths joined by several pairs all share one start. When they cannot share one (a pinned start or
  reach that does not fit, a deeper body that runs out, caps that cannot keep the clearance), each body is made on its own
  as if asked for alone, the pair is listed as split, and each body carries a note saying so.
- **Pins.** A pinned start or reach is taken as long as there are offset sections up to the cap's end. Whatever else it
  misses is listed in the body's `cap.misses`.
- **A blunt inner trailing edge** anywhere up to the cap's end is refused, before the guides are laid out: the cap recipe is
  proven for a sharp one only. The refusal names the depth from which the edge is sharp all along, or says that the offset
  runs out first. The other body of its pair is made as if asked for alone. An offset closes a blunt edge only at a depth of about 0.57 times the edge's thickness on
  NACA 0012 (more where the skins meet it at a wider angle), so a 1.5 mm edge refuses 0.8 mm, and the FW locked-nose wing,
  whose sections round fin_s028 close last, refuses offsets under 0.42 mm.
- **No top seam given** means the cap may start anywhere on the wing.
- **The deepest offset that works** is looked for at the lowest place a cap may start (at the pinned start, if any) where the
  wing's stations get no thicker and no longer from there to the tip. Elsewhere, a wing thickest mid-span say, the whole
  search for a start is made at each depth tried. A nose radius that does not fit is the reason given, not a lack of room.
  No depth with a blunt trailing edge is named. Where a station refuses a depth and builds again a little deeper, that deeper
  one is named if its cap has room, or else the deepest under the one asked for that has room and builds at that station.
- **A cap that bends the wall below it.** The stations below the cap are chosen before the cap exists; where adding its
  section moves the wall of a gap below past 0.005 mm, a station is added in that gap and the body measured again, twice
  at most.
- **Nose rounding** of 0.2 mm on S3F 1.50 / 1.65 adds at most 0.03 mm of wall on the wing, 0.17 on the winglet and 0.19 in
  the cap; the nose moves aft up to 0.04, 0.97 and 2.16 mm. The shared start moves down to 78.64.
  (Measured before the start also had to keep to guides drawn as built; not run again.)

What the defaults choose (2026-12-22, sets written at 554e1c4; S3F with its top seam at fin_s036, the other two with none), in
mm. Start is the height of the leading edge there, for the flared wing the distance outboard. With the spike's pinned starts
and reaches the six S3F bodies match the spike's written sections, tip points and guide rows in the cap to 1e-8 mm.

| Wing, depth | Start | Reach | End below run-out | Thick at start | Least outline radius | Wall minus depth in the cap | Row ratio | Guides off the cap |
|---|---|---|---|---|---|---|---|---|
| S3F 1.40 (pair) | 80.14 | 10.29 | 4.12 | 1.81 | 6.28 | 0.000 / 0.423 | 0.65 | 0.005 |
| S3F 1.50 (pair) | 80.14 | 9.71 | 4.05 | 1.61 | 5.98 | 0.000 / 0.353 | 0.65 | 0.004 |
| S3F 2.50 (pair) | 61.85 | 9.72 | 4.49 | 1.20 | 7.25 | 0.000 / 0.200 | 0.60 | 0.004 |
| S3F 2.60 (pair) | 61.85 | 8.68, from 8.86 | 3.24 | 1.00 | 6.03 | 0.000 / 0.144 | 0.60 | 0.004 |
| Flared 0.8 | 437.19 out | 31.54 | 0.41 | 7.73 | 5.16 | -0.001 / 2.210 | 0.65 | 0.019 |
| Flared 1.2 | 438.09 out | 29.82 | 0.42 | 6.93 | 5.20 | 0.000 / 1.909 | 0.65 | 0.015 |
| Wing B 0.8 | 103.56 | 16.30 | 1.12 | 3.88 | 5.00 | -0.001 / 1.077 | 0.65 | 0.010 |
| Wing B 1.5 | 102.39 | 13.37 | 3.60 | 2.55 | 5.00 | 0.000 / 0.818 | 0.60 | 0.006 |

- **No pair split and no depth was refused.** Least gap in the caps as drawn: 0.1000 (1.40 / 1.50) and 0.0995 (2.50 / 2.60),
  for a clearance of 0.1.
- **No start fell back to guides SolidWorks has never built.** All eight have `cap.guides_as_built` true, at ratio 0.60 or
  0.65 with no rows dropped. To get there the start moved inboard 1.94 mm for the 1.40 / 1.50 pair, 0.01 for flared 0.8 and
  0.02 for flared 1.2. The other four needed no move.
- **Below the caps** the planned wall is within -0.0050 / +0.0042 mm of the depth on S3F, -0.0021 / +0.0019 on the flared wing
  and -0.0024 / +0.0028 on Wing B.
- **Not run again:** S3F 1.65 and 2.65 at the default starts. At 4 mm S3F is refused, naming 3.62 (2026-12-21).
- **Dropped rows**, where a cap falls back to them, cut the inside of the guide's last bend, so the cap is a little smaller
  there and the wall thicker: up to 0.05 mm on an earlier 1.40 body.
- **The flared wing's long caps** keep the nine row heights, now 3 mm apart, and its guides run up to 0.02 mm off the
  intended cap between them. The wall holds.

### Step 3. Bundles and executor (Converter)

- One bundle per depth in today's format, names prefixed by depth (`in150_`, `in265_`), each with its offset report. One
  parent manifest ties the depths, pairs and the outer input's hash together.
- `swboundary` builds each depth in its own new part, as S3F was, so a refused or badly saved body cannot cost the others.
  Today's `--inner` beside an outer body keeps working. It never opens or edits an existing part.
- The spike's SolidWorks build and STEP checks become general: they take any of these bundles, not only S3F's.
- MCP `build_tip`'s `offset` takes a list of depths, optional pairs, top seam, pinned starts and nose radius. Same options
  in Python. An outer bundle built without offsets stays byte-identical.

Built in `tip/inner_bundle.py` (the bundles, the parent manifest and the command), `tip/law_wing.py` (a law-built wing's
outer sections, for `build_tip`), `tip/step_check.py` (the STEP checks for any set) and `inner-bodies/build-inner.cs` (the
SolidWorks build of any bundle through SW-Agent). The README's "Inner offset" section says how to use them. How the step
was read where it left room:

- **Two kinds of inner bundle.** One old-style depth is named `inner_` and goes beside the outer body in its part. A list of
  depths, even of one, is a set of `in150_` bundles, each built alone. Both end in the new cap.
- **A blunt inner trailing edge** beside an outer body is now refused, as in a set. The old closed tip took one; SolidWorks
  never built it, and rule 2 is for every wing. The old closed-tip code is gone.
- **MCP** offsets the wing `build_tip` was given as law stations. A `wing-outer-sections` file, which is how S3F comes, goes
  through Python or the command line.
- **The outer file is copied** into the set, so the STEP checks need nothing else.
- **A skin cut at its sections.** SolidWorks returned the flared 1.2 body as 63 faces, 124 edges and 63 vertices, not 3 / 4 /
  3: one smooth skin cut across at each of its 31 sections (the faces' normals turn by at most 0.0003 deg there). Such a body
  is accepted if it has exactly those counts. `build-inner.cs` and `swboundary` count and say which of the two it is;
  `step_check` also finds one seam along each half of each section and fails any that turns by more than 0.05 deg, read at
  12 places between every two knots of the faces along it.
- **Ridges beside the tip.** On S3F SolidWorks leaves a ridge about 0.01 mm high on each skin 0.03 to 0.2 mm aft of the tip,
  with an open groove between them. From one ridge the other skin reads as crossed. `step_check` therefore counts the exact
  faces along the line between them (0 in air, 1 in material, -1 or 2 where the skins have passed each other), and excuses
  a reading only where it finds nothing but air at nine places on the way: 1, 2, 10, 30, 50, 70, 90, 98 and 99 % of it, the
  ones near its ends for a thin crossed sliver right beside a sample. A count that cannot be settled fails. The cuts are found on the
  faces' Bezier patches, dropped only where their control points are clear of the line (`tip/line_cuts.py`); OpenCascade's
  own cutter, used before, misses cuts on faces with fine local shape and excused real crossings 0.005 to 0.02 mm deep and
  0.15 to 0.35 mm wide. Tried on those, on wide crossings down to 0.002 mm, and on 60 crossings 0.001 to 0.02 mm deep put
  into each of the S3F 1.50, flared 0.8 and flared 1.2 bodies near the tip: none is excused. A crossing whose width is
  less than the sample spacing (0.1 mm in the last millimetre, 0.2 mm in the rest of the cap) can still go unseen, even
  a longer one, when no sample's line meets it: near the tip, slivers up to about 0.2 mm long and 0.007-0.014 mm wide did in
  4 of 8 tries on S3F 2.60. The ridges are listed as `facing_ridges` in the report.
- **The foot search along an edge.** `offset._newton_foot` stopped short where the nearest point lies on an edge of a skin, so
  `step_check` read the intended cap beside its nose joint up to several times too thick. It now goes on along the edge.
- **A law-built wing's cap** is 23 or more rings of its law, closer toward the tip, at the profile parameters of the last
  wing section's points. On the flared wing and Wing B they stand within 0.003 mm of the exporter's files.
- **One change to step 2's checks.** Past the last section a round inner nose is now carried on in the model the checks read,
  as a rounded one already was. Drawn from the 36 guide points alone it was up to 0.07 mm off, and a plain NACA 0014 wing
  offset 1 mm was refused for it. No curve changes. A trailing edge as round as a nose is still drawn from the guides
  alone, so a wing with one is refused; no real wing here has one.
- **Which wings the round-trailing-edge refusal hits.** Sections whose thickness runs like sqrt(1 - x) to the tail, so that
  the edge is as round as a nose: round-edged flat-plate fins, say. Past the last section the checks draw the cap from the
  guide points alone, and between the 95 % guides and the edge that misses such a tail by up to 0.09 mm; the wall below
  the cap then reads off and the body is refused. Airfoils with a wedge or blunt edge are not hit.
- **A wing that starts outboard of the centre plane**, as a law-station wing can, is offset all the same, but its
  `outer-sections.json` breaks the format's rule that the first section lies in the centre plane. The STEP check reads it
  anyway and takes the root plane from that first section. The flared wing and Wing B, Wing Builder's law-station wings,
  both start on the centre plane (their files from law_wing and from the exporter both pass the reader).
- **Check points** sit halfway between written sections, or at two planes where the sections lean more than 1 deg from each
  other, and at heights between the cap's rows.

### Step 4. Wing Builder side

- An exporter writing a `wing-outer-sections` file for any candidate: law-station wings (Wing B, flared) and flying-wing candidates
  (`sections.json` wing + fin_right, plus cap rings), centreline at the root.
- A Wing Builder tool that takes a candidate, depths and the top seam, calls the Converter and returns the bundles, the
  wall report and the two preview pictures.
- S3F itself is read from the FW-v1 repo, read only. The bodies share its origin and axes, starboard half.

### Step 5. Acceptance

| Case | Depths | Must show |
|---|---|---|
| S3F | 1.5 / 1.65 / 2.5 / 2.65 | all rules; pair gaps 0.15 mm below the caps; previews match the pictures above |
| Flared wing r1b, no winglet | 0.8 / 1.2 | the 35 um thin spot at the 0.8 tip is gone; 1.2, refused by SolidWorks on 12-07, is tried again |
| Wing B winglet | 0.8 / 1.5 | bend wall within limits under 6 GB |
| A depth too large for its wing | - | refusal names the deepest offset; other depths still build |

Then the designer's SolidWorks runs, checked from the returned STEP: one solid per depth, no faults, measured wall and
pair gaps against the model.

## Ground rules

- No SolidWorks calls in steps 1-4. The step 5 builds go through SW-Agent, by one agent, once the designer says SolidWorks is
  free.
- Converter work in worktree `~/repos/Airfoil-Converter-inner`, branch `inner-bodies`, pushed to `fork` only. Wing Builder
  work on a new branch off main in its own worktree. Merge nothing without the designer.
- FW-v1 is read only: the designer keeps its masters open in SolidWorks.
- Each step is built by one subagent and reviewed by a fresh one before the next. Commit and push each verified step, no
  agent attribution lines.
- One heavy process at a time on the whole machine, under
  `flock ~/scratch-wb/heavy.lock systemd-run --user --scope -p MemoryMax=6G`; scratch under `~/scratch-wb`.

## Not in scope

Outward offsets, cutting the joints, internal ribs or lattice, spar and servo pockets, the Converter's Wing tab.
