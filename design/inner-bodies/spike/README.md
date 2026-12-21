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
| `in140` | 1.4 mm | 1 | 0.65 |
| `in260` | 2.6 mm | 1 | 0.60 |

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

Read from the final STEPs by `check_step.py` at db8dc63, in mm. All six bodies pass alone, and all four pairs pass.

| | 1.40 | 1.50 | 1.65 | 2.50 | 2.60 | 2.65 |
|---|---|---|---|---|---|---|
| Wall minus depth below the cap | -0.0044 / +0.0030 | -0.0045 / +0.0029 | -0.0046 / +0.0031 | -0.0052 / +0.0036 | -0.0050 / +0.0037 | -0.0049 / +0.0035 |
| Wall minus depth in the cap | 0.000 / +0.428 | 0.000 / +0.357 | 0.000 / +0.265 | 0.000 / +0.245 | 0.000 / +0.189 | 0.000 / +0.160 |
| Cap off its intended shape (signed, + outside), up to the last 2 mm | -0.0003 / +0.0002 | -0.0004 / +0.0006 | -0.0004 / +0.0005 | -0.0004 / +0.0002 | -0.0006 / +0.0004 | -0.0005 / +0.0006 |
| The same, last 2 mm under the tip | -0.0044 / +0.0058 | -0.0038 / +0.0094 | -0.0030 / +0.0028 | -0.0026 / +0.0027 | -0.0016 / +0.0030 | -0.0014 / +0.0021 |
| Cap skins apart, least share of the intended thickness | 0.89 | 0.95 | 0.97 | 0.97 | 0.95 | 0.97 |
| Furthest check point off the body | 0.0048 | 0.0046 | 0.0049 | 0.0062 | 0.0066 | 0.0068 |
| Largest edge and vertex tolerance | 5.2e-7 | 2.9e-7 | 1e-7 | 1e-7 | 1e-7 | 1e-7 |

The skins cross nowhere. The least share is read where the intended thickness is 0.02 mm or more; for 1.40 it is 0.024
of 0.027 mm, about 0.1 mm under the tip.

| Pair | Gap below the caps | Least gap in the caps | Full report |
|---|---|---|---|
| 1.40 / 1.50 | 0.0980 to 0.1066 | 0.1000 | [step-check-140-150-165.json](step-check-140-150-165.json) |
| 1.50 / 1.65 | 0.1489 to 0.1511 | 0.1500 | same |
| 2.50 / 2.60 | 0.0967 to 0.1022 | 0.1000 | [step-check-250-260-265.json](step-check-250-260-265.json) |
| 2.50 / 2.65 | 0.1467 to 0.1522 | 0.1500 | same |

Each is one valid solid with three faces: upper skin, lower skin and the flat root. The walls are against the outer surface
through the stations of the S3F SolidWorks master. The older segmented S3F STEP differs from that surface by up to about
0.04 mm in the bend, so walls read against it will differ by as much.

**The wall limit.** Spec rule 1 says the wall below the cap is the depth within 0.005 mm. `check_step.py` allows 0.006
(0.005 for the written curves and 0.001 for SolidWorks following them). The 2.50 body reads -0.0052 in the panel: it
passes here and is over the spec's number. Which holds is for the designer to decide.

**1.40 / 1.50 on the creased nose.** One point of 79,728, at [-90.32, 0.01, -90.03], first read 0.1101 mm, 0.0101 over
the limit. That reading was the gap search stopping short: from the rounded point, 0.0002 mm off the 1.50 body, the 1.40
body is 0.1002 mm away, and OpenCascade reads the point 0.0101 mm less than the search did. The checker now reads again by
OpenCascade every point the search puts over the limit below the caps. A crease does not widen the gap by itself: for two
true offsets of one skin, a point of the deeper one at depth d2 lies on a line of length d2 to its nearest skin point, and
that line meets the shallower offset at depth d1, so the gap is exactly d2 - d1 there, creased or not. What can widen it is
each body's own wall error, up to 0.006 mm each, and the 0.010 mm limit does not allow for both at once.

## Commands

    python design/inner-bodies/spike/build_spike.py <FW-v1 repo> in250c --out <new folder>
    python design/inner-bodies/spike/check_gap.py <bundle> <bundle>
    python design/inner-bodies/spike/check_step.py <FW-v1 repo> --bundles <folder of bundles> \
        in250c=<STEP> in265c=<STEP> --pair in250c in265c --out <report.json>
    python design/inner-bodies/spike/mutate_checks.py --work <new folder>

They need numpy and scipy, and `check_step.py` also cadquery-ocp (checked with Python 3.12, NumPy 2.4.6, SciPy 1.18.0,
cadquery-ocp 7.9.3.1.1). A bundle takes about two and a half minutes, as does a gap check; three STEPs and two pairs took 20
to 23 minutes and 1.4 GB. Run them under a memory limit.

- **`build_spike.py`** writes the bundle in one move, and `<bundle>-checks.json` beside it: 3,881 to 4,201 points that
  should lie on the finished body, between the written sections and guides. They come from fresh true offset sections and
  the closing-cap rule, not from the written curves. `build-inner.cs` and `check_step.py` measure them. A bundle that
  fails a gate is still written, marked refused, and `swboundary` will not take it.
- **`check_gap.py`** reads the joint gap between two bundles. Below the caps it must be the depths' difference within
  0.010 mm, which each body's own 0.005 mm wall limit allows; in the caps at least that difference less 0.001 mm. Read:
  0.1467 to 0.1522 mm for 2.5 / 2.65, least in the bend, and 0.1489 to 0.1508 mm for 1.5 / 1.65. In the caps never under
  0.1499 mm.
- **`check_step.py`** reads what SolidWorks built. Its limits, all in mm:
  - the planned number of faces, one of them flat (the root, at x = 0 within 0.001), and one valid solid, right side out;
  - no edge or vertex tolerance over **1e-5**, which could hide a slit OpenCascade calls valid. The real STEPs read 1e-7
    to 5.2e-7;
  - wall at most **0.006** under the depth anywhere and over it below the cap: the 0.005 the written curves are held to,
    and 0.001 for SolidWorks following them between and along the curves. Spec rule 1 says 0.005 (see above);
  - in the cap every sample, not only the check points, within 0.020 of the intended cap, and **0.030** in the last 2 mm
    under the tip, where no section holds the skin (was 0.150). Each face is one skin of the intended cap, the one its
    samples lie nearest by their median, and its samples are measured to that skin only, signed. The real bodies need
    up to 0.0094 there; 0.030 is about three times that. The wall has no upper limit in the cap, so this is what stops a
    dent. The intended cap is made afresh from true offset sections and the closing rule;
  - in the cap the two skins never cross, and where the intended cap is 0.02 or more thick they keep at least **0.5** of
    that apart. Under 0.02, at the shared edges and the tip, the skins meet and samples read 0 apart, so only a crossing
    is judged there. The real bodies keep 0.89 or more;
  - check points within 0.020 of the body, 0.030 in the last 2 mm;
  - pair gap as in `check_gap.py`. Points the search reads over the limit below the caps are read again by OpenCascade.

  It samples the skin so that none of it lies further from a measured point than about 3.1 mm on the wing, 1.8 mm from the
  wing-to-fin run up, 0.7 mm along the nose and tail, 0.25 mm in the cap and 0.12 mm at the crest. A defect narrower than
  that can go unseen unless it changes the faces. A bundle is refused when its hashes do not match, its report does not
  pass, its depth, cap settings, start height or tip differ from what `spike.json` gives the body, or its check points
  are not the file pinned in `spike.json` (the four older bodies) and in its report (in140, in260). The step-check report
  records each bundle's manifest and check-point hashes, and the hashes of `spike.json` and `check_step.py`.

`tests/test_inner_body_checks.py` holds both checkers to synthetic bodies and inputs: capsules (one round end, three faces)
and a wafer, a thin closing end with upper and lower skins, 0.18 mm thick 1 mm under its top, on which the reviewer's case
is tested (both skins dented 0.14 mm toward each other there, so that they cross). The tests that need a solid are skipped
without cadquery-ocp. How the intended cap measures is tested on the wafer; building it from the wing needs the FW-v1 files,
and no test covers that part.

`mutate_checks.py` made each change below in turn on a copy of the repo and ran the test file: all 71 at 76a4d5d, and
`EDGE_BAND_MM 0` once more after its test gained the edge-band reading. "Yes" names the first test that failed. 70 of the
71 changes are caught.

| Change | A test failed |
|---|---|
| WALL_MM x10 | yes: `test_the_wall_limit_holds_both_ways` |
| FOLLOW_MM x10 | yes: `test_the_wall_limit_holds_both_ways` |
| GAP_MM x10 | yes: `test_a_gap_too_wide_below_the_caps_fails` |
| CAP_GAP_MM x10 | yes: `test_a_small_loss_of_gap_in_the_caps_alone_fails` |
| SHAPE_MM x10 | yes: `test_the_cap_keeps_its_intended_shape[0.025-0.0-True]` |
| CREST_SHAPE_MM x10 | yes: `test_the_cap_keeps_its_intended_shape[0.0-0.035-True]` |
| CREST_HEIGHT_MM x10 | yes: `test_a_narrow_dent_between_the_check_points_fails` |
| CREST_HEIGHT_MM 2 -> 4 | yes: `test_the_looser_shape_limit_holds_in_the_last_2_mm_only` |
| THIN_FRACTION / 10 | yes: `test_cap_skins_too_close_fail` |
| THIN_FROM_MM x10 | yes: `test_cap_skins_too_close_fail` |
| TOLERANCE_MM x10 | yes: `test_a_tolerance_that_could_hide_a_slit_fails[edge]` |
| END_MM x10 | yes: `test_a_root_end_short_of_the_centreline_fails` |
| ROOT_MM x10 | yes: `test_a_root_off_the_centreline_fails[0.003]` |
| SEARCH_MM x10 | yes: `test_a_search_that_reads_more_than_opencascade_fails` |
| CREST_MM 0 (no crest cells) | yes: `test_the_skin_is_sampled_as_finely_as_the_readme_says` |
| EDGE_BAND_MM 0 | yes: `test_the_skin_is_sampled_as_finely_as_the_readme_says`, after that test gained its edge-band reading (the first run missed it) |
| CELLS_MM x10 | yes: `test_the_skin_is_sampled_as_finely_as_the_readme_says` |
| CELLS_MM x20 | yes: `test_the_skin_is_sampled_as_finely_as_the_readme_says` |
| one solid: off | yes: `test_two_solids_fail` |
| valid: off | yes: `test_an_open_solid_fails_as_invalid` |
| tolerances: off | yes: `test_a_tolerance_that_could_hide_a_slit_fails[edge]` |
| edge tolerance: off | yes: `test_a_tolerance_that_could_hide_a_slit_fails[edge]` |
| vertex tolerance: off | yes: `test_a_tolerance_that_could_hide_a_slit_fails[vertex]` |
| right side out: off | yes: `test_an_inside_out_solid_fails` |
| planned faces: off | yes: `test_a_notch_fails_by_its_faces_and_its_shape` |
| one flat face, the root: off | yes: `test_a_notch_fails_by_its_faces_and_its_shape` |
| wall under the depth: off | yes: `test_the_wall_limit_holds_both_ways` |
| wall under the depth: below the cap only | yes: `test_the_wall_limit_holds_both_ways` |
| wall over the depth below the cap: off | yes: `test_a_notch_fails_by_its_faces_and_its_shape` |
| top end: off | yes: `test_a_body_that_stops_short_fails` |
| root end: off | yes: `test_a_root_end_short_of_the_centreline_fails` |
| cap samples off the intended cap: off | yes: `test_a_caved_cap_fails_though_its_faces_and_ends_are_right` |
| cap samples to the nearer skin, unsigned (as before) | yes: `test_a_narrow_dent_between_the_check_points_fails` |
| IntendedCap.off returns zeros | yes: `test_the_intended_cap_is_measured_signed_to_each_skin` |
| IntendedCap.off unsigned | yes: `test_the_intended_cap_is_measured_signed_to_each_skin` |
| check points off the body: off | yes: `test_a_notch_fails_by_its_faces_and_its_shape` |
| no cap: off | yes: `test_a_body_without_check_points_or_without_a_cap_fails` |
| no check points: off | yes: `test_a_body_without_check_points_or_without_a_cap_fails` |
| a skin with no face: off | yes: `test_a_cap_with_one_skin_twice_fails` |
| skins cross: off | yes: `test_a_cap_with_its_skins_crossed_fails` |
| skins too close: off | yes: `test_cap_skins_too_close_fail` |
| skins apart unsigned | yes: `test_a_cap_with_its_skins_crossed_fails` |
| pair gap below the caps: off | yes: `test_a_gap_too_wide_below_the_caps_fails` |
| pair gap in the caps: off | yes: `test_a_small_loss_of_gap_in_the_caps_alone_fails` |
| pair: every point in the caps | yes: `test_a_gap_too_wide_below_the_caps_fails` |
| pair: high readings not read again | yes: `test_a_gap_read_too_wide_by_a_search_that_stops_short_is_read_again` |
| pair touching: off | yes: `test_a_touching_pair_fails` |
| pair search against OpenCascade: off | yes: `test_a_search_that_reads_more_than_opencascade_fails` |
| bundle from other FW-v1 files: off | yes: `test_a_bundle_that_does_not_match_or_pass_is_refused` |
| bundle not in spike.json: off | yes: `test_a_bundle_that_does_not_match_or_pass_is_refused` |
| bundle against spike.json: off | yes: `test_a_bundle_that_does_not_match_or_pass_is_refused` |
| bundle start height: off | yes: `test_a_bundle_that_does_not_match_or_pass_is_refused` |
| bundle tip: off | yes: `test_a_bundle_that_does_not_match_or_pass_is_refused` |
| check points pinned by the report first (as before) | yes: `test_a_bundle_that_does_not_match_or_pass_is_refused` |
| check points not pinned: off | yes: `test_check_points_must_be_the_pinned_file` |
| check points not the pinned file: off | yes: `test_check_points_must_be_the_pinned_file` |
| check points count: off | yes: `test_check_points_must_be_the_pinned_file` |
| check points repeated or not numbers: off | yes: `test_check_points_must_be_the_pinned_file` |
| check_step main() always 0 | yes: `test_the_step_check_exits_with_its_verdict[False]` |
| GAP_LIMIT_MM x10 | yes: `test_the_gap_limits_between_bundles` |
| check_gap CAP_GAP_MM x10 | yes: `test_the_gap_in_the_caps_may_fall_short_by_a_micrometre_only` |
| SAME_EDGE_MM x10 | NO |
| SAME_EDGE_MM off | yes: `test_the_gap_between_bundles_is_signed_and_judged` |
| SEEDS one | yes: `test_the_gap_between_bundles_is_signed_and_judged` |
| gap below the caps: off | yes: `test_the_gap_between_bundles_is_signed_and_judged` |
| gap in the caps: off | yes: `test_the_gap_in_the_caps_may_fall_short_by_a_micrometre_only` |
| gap: every point in the caps (judge) | yes: `test_the_gap_in_the_caps_may_fall_short_by_a_micrometre_only` |
| gap: every point in the caps (regions) | yes: `test_the_gap_between_bundles_is_judged_below_the_caps_up_to_their_start` |
| gap: every sample in the caps (samples) | yes: `test_the_gap_between_bundles_is_judged_below_the_caps_up_to_their_start` |
| gap sign: every point inside | yes: `test_the_gap_between_bundles_is_signed_and_judged` |
| check_gap main() always 0 | yes: `test_the_gap_check_exits_with_its_verdict[False]` |

`SAME_EDGE_MM` ten times looser is not caught: it only makes more points near the nose and tail count as on the shared
edge, where a point is inside only if it is inside both skins, and no test body has a point whose reading that changes.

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
