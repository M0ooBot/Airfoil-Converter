# Inner bodies: true offsets of any Wing Builder wing, ended in a round closing cap

Status: **draft, waiting for the designer's approval. Build nothing before it.** Written 2026-12-20 on branch
`inner-bodies` (off `tip-offset` c0e2362). Replaces the cap ruling of 2026-12-07 in `TIP-OFFSET.md` for all wings.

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

1. **Wall.** Below the cap the distance to the outer skin is d within 0.005 mm. In the cap it is at least d - 0.005 mm.
2. **Closing cap.** At each plane above the start plane, take the true offset section there and shrink it inside itself
   by k = sqrt(1 - (h / R)^3), h the height above the start along the winglet, R the reach. It starts with zero slope and
   curvature change and ends round. It closes at 50 % chord. Symmetric sections scale about that point. Cambered ones
   must be checked for containment, and shrink along the camber line and in thickness separately where plain scaling
   leaves the true section. (A fresh Wing Builder morph cap was tried and cuts 0.0004-0.27 mm into the wall on S3F.)
3. **Where the cap goes.** Start above the top print seam given by the caller, where the body is at least 1.0 mm thick;
   reach 0.35 of the chord there; end at least 0.3 mm below the height where the true offset runs out; side-view outline
   radius at least 5 mm. Default is the furthest start that meets all four. The caller may pin a start.
4. **Pairs.** The caller may name depth pairs. A pair shares its start plane, and the deeper body's reach is shortened
   until the gap between the caps is at least the pair's clearance less 0.001 mm.
5. **Nose rounding** is off by default. When asked for, one radius applies to both bodies of a pair. Report the extra wall
   and how far the nose moves aft, by region.
6. **Refusals are per depth**: say why, and name the deepest offset that works. The other depths still build.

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

### Step 0. SolidWorks go / no-go (first, before the feature)

S3F at 2.5 mm only, the hardest case: creased nose from the centre section on, and a thin winglet. From the probe's
sections, write two bundles, without rounding and with a 0.2 mm nose radius, plus a Windows runner that builds each in
its own new part and records error codes, body count, faults and a STEP. The designer runs it once. Both refused: stop
and report. Only the rounded one builds: rounding becomes the default for creased noses (tell the designer).

### Step 1. One skin model for every wing (Converter, `tip/offset.py`)

- Input is a list of outer sections root to tip, the cap's sections included, as one row surface. No `MorphLaw` is
  needed, so wings whose cap was moved after the law (S3F) work.
- Evaluate only the rows needed (`rows_at` then index, offset.py:133): the Wing B run passed 6 GB; the index-first form
  matched on 3,000 points and ran about 10 times faster.
- Fix `_newton_foot` (offset.py:370) stalling where station spacing jumps: it reads +0.078 mm at S3F wing_s087, where the
  wall is exactly 1.500. Regression test with that point.
- A section that has run out ends the body; it is no longer a refusal (offset.py:1034, :1078). `find_tip`'s search along
  the cap span becomes a run-out search along the stations.
- Add stations where the wall between them leaves 0.005 mm. Do not widen the limit.

### Step 2. Closing cap, pairs and rounding (Converter)

Rules 2-6. The guides end on the cap's tip point with opposite guides in line there, as the outer recipe needs. Remove
the old closed-tip code (`_approach`, `_lens` and friends) once nothing uses it.

### Step 3. Bundles and executor (Converter)

- One bundle per depth in today's format, names prefixed by depth (`in150_`, `in265_`), each with its offset report. One
  parent manifest ties the depths, pairs and the outer input's hash together.
- `swboundary` builds any number of inner bodies in one new part, with the outer body if an outer bundle is given. A
  refused body is removed and the rest are kept, exported and saved. It never opens or edits an existing part.
- MCP `build_tip`'s `offset` takes a list of depths, optional pairs, top seam, pinned starts and nose radius. Same options
  in Python. An outer bundle built without offsets stays byte-identical.

### Step 4. Wing Builder side

- An exporter writing the section list for any candidate: law-station wings (Wing B, flared) and flying-wing candidates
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

- No SolidWorks calls by any agent. SolidWorks runs are a Windows command for the designer.
- Converter work in worktree `~/repos/Airfoil-Converter-inner`, branch `inner-bodies`, pushed to `fork` only. Wing Builder
  work on a new branch off main in its own worktree. Merge nothing without the designer.
- FW-v1 is read only: the designer keeps its masters open in SolidWorks.
- Each step is built by one subagent and reviewed by a fresh one before the next. Commit and push each verified step, no
  agent attribution lines.
- One heavy process at a time under `systemd-run --user --scope -p MemoryMax=6G`; scratch under `~/scratch-wb`.

## Not in scope

Outward offsets, cutting the joints, internal ribs or lattice, spar and servo pockets, the Converter's Wing tab.
