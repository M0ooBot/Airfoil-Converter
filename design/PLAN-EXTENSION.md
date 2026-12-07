# Plan: the Converter as an SW-Agent extension, starting with the spar cut

**Status: draft, 2026-12-07. No code and no SolidWorks run yet.** This file is the build plan. The
companion spec is SW-Agent's [SPEC/09-extensions.md](https://github.com/M0ooBot/SW-Agent/blob/main/SPEC/09-extensions.md),
which names the Airfoil Converter as its second extension after Gear Generator. Gear Generator's
[PLAN-MCP.md](https://github.com/M0ooBot/SW-Gear-Generater/blob/mcp/docs/PLAN-MCP.md) is the precedent this
plan follows: Python plans and judges, C# builds and reads back.

## Decisions (the user's, 2026-12-07)

| # | Decision |
|---|---|
| D1 | **All SolidWorks COM goes through SW-Agent.** The Converter stops owning a COM connection, and `swcom` is retired once nothing uses it. |
| D2 | **The window stays, for designing without SolidWorks writes.** It keeps every section, wing, offset and tip tool and writes curve files and records. It no longer inserts, reloads, lofts or knits in SolidWorks. |
| D3 | **The spar cut is the first extension feature.** The rest of the SolidWorks layer is ported after it, in phases. |
| D4 | **Spars come from Wing-Builder only.** The Converter does not place or search for spars; it cuts what Wing-Builder's `phase0_spar` verified. |
| D5 | **Round spars first.** Square spars come later, and they need a roll angle (below). The record format reserves the field now. |
| D6 | **The Converter does not split the wing for printing.** That is left to other software or done by hand. Wing-Builder's `cut_plane_x_mm` is carried through the record but not acted on. |
| D7 | **Every sketch the spar cut makes is fully defined**, driven by dimensions, not left blue and not held by Fix. The job checks this and fails if it is not. |

## 1. What Wing-Builder hands over

Wing-Builder's `src/planeopt/spar.py` already writes everything the cut needs into `result.json`, in its
frame ("CAD xyz, mm. Span grows along −X, up +Y, aft −Z", root face at X = 0):

- `tool_start_mm`: where the bore starts, set back outside the root face so it opens cleanly;
- `axis_root_mm`: where the axis crosses the root face;
- `axis_direction`, `axis_channel_end_mm`: the direction and the blind end;
- `channel_diameter_mm` (6.4 for 6 mm stock with 0.2 mm radial allowance) and `stock_diameter_mm`;
- `input_sha256` of the wing STEP the fit was verified against, and `geometry_pass`.

**Wing-Builder change (small, first):** wrap that as a versioned record, `wing-builder-spar` version 1:

```json
{
  "format": "wing-builder-spar", "version": 1,
  "frame": { "...": "the same frame block the tip handoff uses: matrix, origin_mm" },
  "source": { "wing_step": "...", "wing_step_sha256": "...", "result": "result.json", "result_sha256": "..." },
  "shape": "round",
  "stock_mm": 6.0, "radial_allowance_mm": 0.2, "channel_mm": 6.4,
  "tool_start_mm": [x, y, z], "axis_root_mm": [x, y, z], "channel_end_mm": [x, y, z],
  "end": "flat",
  "roll": null,
  "geometry_pass": true
}
```

- `end`: the longest-spar run swapped in a rounded end (`runs/wing-b-spar/longest-spar/search_longest.py`).
  Version 1 of the cut supports `flat` only and refuses anything else by name.
- `roll`: for a square spar, a unit vector square to the axis that one pair of faces is normal to. A
  square spar can lie at any roll about its axis, and the 1 mm wall is measured from its corners at that roll, so the
  roll is part of the fit and the hole must match it. `null` for round. Wing-Builder's search is round-only today
  (`RADIUS = 3.2` is hard-coded), so square needs work there before it needs work here.
- A record with `geometry_pass: false` is refused.

## 2. The cut in SolidWorks

### 2.1 What gets built

Everything goes into one tree folder, **Spar**, after the wing body it cuts. Every number is a global variable in the
Equation Manager, so moving the spar later means changing the globals and rebuilding, nothing else.

| # | Feature | How it is fully defined |
|---|---|---|
| 1 | **Globals** `Spar_X0, Spar_Y0, Spar_Z0` (tool start), `Spar_X1, Spar_Y1, Spar_Z1` (channel end), `Spar_D` (channel diameter) | In part coordinates, mm, from the record put through its frame. |
| 2 | **`Spar Axis`**: a 3D sketch holding one line from the tool start to the channel end | Each end point carries three distance dimensions, one to each of the Front, Top and Right planes, each linked to its global. A coordinate that is exactly 0 gets a coincident-with-plane relation instead. That fixes both points in space with six dimensions: the sketch is fully defined and black. |
| 3 | **`Spar Plane`**: a reference plane perpendicular to the axis line, through its start point | Defined by its two references (perpendicular to the line, coincident with the point). A reference plane has no blue/black state; it moves with the line. |
| 4 | **`Spar Profile`**: a sketch on `Spar Plane` with one circle | Its centre is coincident with the axis line's start point; its diameter is dimensioned and linked to `Spar_D`. Fully defined. |
| 5 | **`Spar Cut`**: a cut-extrude of the profile along the axis, to the channel end | End condition **Up To Vertex** at the axis line's end point, so no length number exists to drift. The fallback, if Up To Vertex will not take a 3D sketch point, is **Blind** with its depth linked to an equation `sqr((X1-X0)^2 + (Y1-Y0)^2 + (Z1-Z0)^2)`. The cut's **feature scope is the wing body alone**, so an offset inner wing or a surface body in the same part is never touched. |

So the answer to "a sketch and an extruded cut?" is yes, with two supporting features: the 3D sketch gives the axis
a fully defined home, and the plane square to it lets the profile be a true circle. A circle sketched on the root
face instead and extruded at an angle would give an elliptical bore.

**Why not just extrude from the root face?** The axis is oblique to the root face (`joint_obliquity_deg` in the
record), so a circle on that face would cut an elliptic cylinder. A circle on a plane square to the axis cuts a
true cylinder, which is what Wing-Builder verified and what its bore check expects.

**Why the cut references nothing on the wing.** The axis, plane and profile hang off the part's origin planes only.
When the wing's curves are reloaded and the loft rebuilds, the spar cut rebuilds after it and stays where the globals
put it. It never loses a face reference, because it never had one.

### 2.2 What the job checks before it reports success

In C#, inside the job; Python judges the readings it returns.

1. **Both sketches are fully defined**: `Spar Axis` and `Spar Profile` read fully constrained
   ([macro DB sketches/10](https://github.com/M0ooBot/SW-Macro-Database/blob/main/entries/sketches/10-is-the-sketch-fully-defined.md)).
   Under- or over-defined fails the job (D7).
2. **The axis is where the record says.** The line's two end points, read back in model space, match the globals
   within 1e-4 mm.
3. **The volume removed is the volume of the bore.** Measured before and after the cut
   ([reading/10](https://github.com/M0ooBot/SW-Macro-Database/blob/main/entries/reading/10-mass-properties-as-an-oracle.md)).
   It has an exact expected value: a cylinder cut by the oblique root face and ended square to its axis holds
   π r² × |channel end − axis root| on the wing's side of the root face, because the wedge cut off on one side of the
   axis is the wedge added on the other. This holds for a solid wing that fills the bore's whole length, which
   Wing-Builder's containment check establishes; a wing already hollowed out needs its expectation from the part
   instead. A cut that went the wrong way removes nothing (GOTCHAS §32) and fails here.
4. **The bore is a cylinder of the right size on the right axis.** Its cylindrical face's `CylinderParams` read
   radius `Spar_D`/2 and an axis on the record's line, within 1e-4 mm and 1e-6 rad.
5. **One solid body remains**, and the other bodies' volumes are unchanged.

A failing check leaves the part as SW-Agent's recovery policy leaves it (agent-managed cleanup of what the change
created), and the report says which check failed and by how much.

## 3. How the pieces talk

```
Wing-Builder ──spar record──▶ Converter front end (Python MCP server, shipped as an exe)
                                  │ spar.py: read, check frame + hash, transform to part frame, plan the job
                                  │ runExtensionJob(extension "airfoil-converter", entry "spar-cut", job JSON)
                                  ▼
                              SW-Agent bridge ──gate: preflight → checkpoint → approve → act → verify──▶ worker
                                                                                   │ C# library entry SparCut
                                                                                   ▼
                                                                              SolidWorks
```

- **Python (`src/airfoil_converter/spar.py`, no CAD dependency):** read and validate the record; check its frame
  against the frame the wing was built in and the STEP hash against the wing; transform to part coordinates; refuse
  `end != "flat"`, `shape != "round"`, `geometry_pass == false`; compute the expected volume and
  cylinder; build the job JSON; judge the readings that come back. Unit-tested on any machine.
- **C# (`extension/worker/`, entry `SparCut` implementing `IExtensionJob`):** make the globals,
  sketches, plane and cut; run §2.2's reads; return raw numbers. Metres and radians only at the SolidWorks call, as
  `swcom` does today. Every member it calls is proven in C# on 2024 SP5 and 2026 before the entry depends on
  it (Gear Generator's rule: a finding proves a call only in the language it was measured in).
- **MCP tools:** `spar_plan` (read-only: what would be cut, the expected volume, every refusal) and `spar_cut`
  (effects `edits-open-document`; routes to the job). Names fit SPEC/09's 32-character, prefixed limit.
- **Window:** a read-only **Spar** panel on the Wing tab shows a loaded record against the wing (axis, diameter, frame
  and hash match). It does not cut (D2).

## 4. Running the spar cut beside a wing built the old way

Until the rest of the SolidWorks layer is ported, the wing in the part may have been lofted by `swcom` or by an
agent through SW-Agent, and the spar cut through SW-Agent. Since D2, the window no longer writes, and since
2026-11-25 the MCP tools already leave lofting to SW-Agent. So two COM writers should never act at once in practice.
These are what could still go wrong, each with what handles it:

| Risk | Handling |
|---|---|
| **The wing is re-lofted after the spar is cut.** A deleted and re-made loft, or the cap-and-knit fallback, puts a new body after `Spar Cut` in the tree, and that body is not cut. | The spar record stored in the sidecar names the body feature that was cut. `spar_plan` and the Spar panel compare that with the current tree and say "re-cut needed" if the body is newer than the cut. Moving the Spar folder to the end of the tree is part of the re-cut. |
| **The cut hits the wrong body.** A part can hold the wing, an offset inner wing and surface bodies. | Feature scope set to the named wing body; check 5 confirms the others are unchanged. |
| **The spar runs into the tip.** The rounded tip Boundary is built in its own part (`swboundary`). | Refuse if the channel end lies beyond the wing body's tip face (Wing-Builder already fails a fit whose channel reaches the tip face). |
| **The gate's live-edit preflight refuses the part.** The agent-v1 live edit takes a visible, writable part with no external references that no open document references. Whether Curve Through XYZ Points features count as external file references is not known. | Probe P6 below. If they do, SPEC/11's `backup.checkpoint-external-references` rule applies and the safety mode decides (refuse, ask, or warn). |
| **The frame does not match.** The wing in the part was built from ribs the user placed by hand, not from Wing-Builder's frame. | The record's frame and STEP hash must match the wing's record; otherwise refuse with both named. Check 2 and check 4 measure the result regardless. |
| **The window and the worker both talking to SolidWorks.** | After D2 the window only reads, and its reads go through SW-Agent's service pipe as ungranted read-only queries (SPEC/09 X1 item 4), from phase L3 on. Until then its link pump only polls. |

None of these blocks doing the spar cut first.

## 5. Phase 0: probes on Windows, before any library code

Through today's `sw_run_snippet` (C#, `newDocument: "part"`) on SolidWorks 2024 SP5 and 2026. Each result is written
back to SW-Macro-Database.

| # | Question | Pass |
|---|---|---|
| P1 | A 3D sketch point dimensioned to the Front, Top and Right planes with `AddDimension2` (value dialog off through SW-Agent's journaled toggle) | Six dimensions, sketch reads fully defined, points where asked |
| P2 | Those dimensions linked to globals; a global changed and rebuilt | The points move; the sketch stays fully defined; the point stays on the side it was drawn (dimensions are unsigned) |
| P3 | `InsertRefPlane(2, 0, 4, 0, 0, 0)` with a **3D** sketch line and its end point (verified so far with a 2D line only) | Plane square to the line through the point, follows P2's change |
| P4 | A circle on that plane, centre coincident with the 3D sketch point, diameter dimensioned and linked | Fully defined |
| P5 | `FeatureCut4` Up To Vertex on the 3D sketch end point; then Blind with a depth equation; feature scope to one body of two | Volume removed equals the exact expectation; the other body unchanged; which direction flag was needed |
| P6 | `ListExternalFileReferences` and the live-edit preflight on a saved Converter wing part with curve features | What the gate says, recorded |
| P7 | `CylinderParams` on the bore of an oblique cut | Radius and axis read to 1e-4 mm |

If P1 or P2 fails, the fallback for the axis is the same line fixed by construction lines along X, Y and Z from the
origin, each dimensioned; if P3 fails, a plane built from the two angles of the axis. Fix relations are not a fallback
(D7).

## 6. Build order

| Step | Where | Delivers | Runs on |
|---|---|---|---|
| S0 | Wing-Builder | `wing-builder-spar` v1 written by `phase0_spar` beside `result.json`; tests | Mac |
| S1 | Converter | `spar.py`, sidecar entry, `spar_plan`, the window's read-only Spar panel; tests | Mac |
| S2 | Windows | Phase 0 probes P1–P7; macro DB entries | Windows |
| S3 | Converter | C# library entry `SparCut`, loaded as a development copy; `spar_cut` routed through it | Windows |
| S4 | Windows | Acceptance: the approved Wing B spar (`runs/wing-b-spar/approved-250mm-20mm`) cut into a Converter-built Wing B, every §2.2 check passing on both revisions; the part's STEP put through Wing-Builder's own bore check | Windows |
| S5 | Converter | Re-cut and move: change the globals, rebuild, re-check | Windows |
| S6 | Converter | Packaging as an SW-Agent extension (manifest, `tools.json`, the front end as an exe, the worker library) | Windows |

Each step gets a review by a subagent other than its author, as SW-Agent's AGENTS.md requires.

## 7. After the spar: retiring `swcom`

Ported in this order, each to its own C# entry with its own probes and acceptance, each removing that path's
`swcom` use as it lands:

| Phase | Ports | Notes |
|---|---|---|
| L1 | Curve insert, reload in place, rename, folders, composite curves (`swlink`) | The reload-in-place promise (a loft follows an edit) has to hold through the gate |
| L2 | Loft with guides, and the cap-and-knit fallback (`swloft`) | Also the place to settle the open question of how guides are chosen instead of dropped one by one |
| L3 | Selection reads for the window's picking (`pick`), as ungranted read-only queries | The window then needs SW-Agent running to pick from the model |
| L4 | The rounded-tip Boundary (`swboundary`) | |
| L5 | Remove `swcom.py`, the window's write paths and their tests | Done when nothing imports it |

About 3,900 lines of Python COM today: `swcom` 2,399, `swlink` 599, `swloft` 498, `swboundary` 409.

## 8. Open questions

1. Whether the Converter's extension is allowed to edit a part that holds curve features at all (P6 decides).
2. Whether Wing-Builder's rounded channel end is wanted in the Converter, or the flat end is always used for CAD.
3. Where the C# lives: in this repository under `extension/` (proposed), or a separate repository.
