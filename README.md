# Airfoil Converter

Converts airfoil-plotter CSV exports into SolidWorks *Curve Through XYZ Points*
files (`.sldcrv` or `.txt`), with plane placement, leading-edge offset, optional
chord rescale, and a constant-distance surface offset.

With SolidWorks 2026 or newer open, it puts those curves straight into the part
and keeps them there: change a setting, press **Export** again, and the same
feature refreshes in place, so a loft built on it rebuilds without a single
reference being re-picked. See *Driving SolidWorks* below.

A **Wing** tab lofts exported ribs into a wing along two edge curves, and can
offset the whole wing — sections and edges together. See *Wings* below.

It also reads curve files back in, so a section you already have — one this app
wrote, or one exported from SolidWorks — can be re-placed, rescaled, pitched, or
offset without going back to the CSV.

No runtime dependencies — just Python 3.9+ with tkinter (bundled with the
standard Windows Python installer).

## Running

Double-click `main.py`, or from a terminal:

```
python main.py
```

Prebuilt Windows executables are attached to the
[Releases](https://github.com/Trying-to-Fly/Airfoil-Converter/releases) page —
download and double-click, no Python needed.

## Using it

1. **Browse** to an airfoil-plotter CSV (see `sd7037-il.csv` for the expected
   format), or to a curve file (see *Curve files as input* below).
2. Choose what to export: the airfoil surface, the camber line, or both.
3. Pick how to handle the trailing edge:
   - **Auto-close** (the default) — make the last point exactly equal the first,
     giving a closed curve.
   - **Leave open** — remove the repeated final point; one open curve, left open
     at the trailing edge.
   - **Split upper/lower** — two files, each running leading edge to trailing edge.
   - **Close with TE line** — the surface as one open curve, plus a second file
     holding just the two trailing-edge points, which imports as a straight line
     closing the gap. For a blunt trailing edge (see *Trailing edge* below).
4. Optionally enter a **TE thickness** to blunt the trailing edge (see *Trailing
   edge* below). `0` keeps the section's own trailing edge, and its full chord;
   tick **Keep chord after the cut** to get both the blunt edge and the chord.
5. Optionally enter a **target chord** to rescale (blank keeps the source's chord).
6. Optionally enter an **offset** and pick *Inward* or *Outward* (see *Offset* below).
7. Choose the **plane**: a main plane (XY / XZ / YZ), a plane through 3 points,
   a plane through 2 points constrained perpendicular or parallel to a main
   plane, a plane **normal to a line** — through `P1`, perpendicular to the
   line `P1 -> P2` — or, for a loaded curve, **As loaded**, its own plane. With
   the part open you can click the plane in SolidWorks instead of typing it; see
   *Picking the plane out of the model* below.
8. Point the airfoil where you want it (see *Orientation* below).
9. Choose the **reference point** — how far along the chord, from the nose,
   the section is placed by: `0` is the leading edge, `25` the quarter chord —
   and set where it lands, by typing it or by clicking a sketch point in
   SolidWorks. The angle of attack turns the section about this point, so it
   stays exactly where you put it at any angle; a wing designed around a
   straight quarter-chord line is placed by typing points on that line. It
   defaults to the origin for main planes, to `P1` for custom planes, and to
   wherever keeps a loaded curve where it was drawn, until you type in it
   yourself. A fresh form starts at `25`; an export remembered from before this
   setting existed reads as `0`, so reopening an old part moves nothing.
10. **Export.** Output goes next to the source file by default.

## Curve files as input

The **Browse** dialog takes a *Curve Through XYZ Points* file — `.sldcrv` or
`.txt`, one `X Y Z` point per line in millimetres — as well as a CSV. Feed it
one this app wrote, or one exported from SolidWorks. The format is worked out
from the file's contents, not its extension, so a plotter CSV saved as `.txt`
still reads as a CSV.

A curve already stands somewhere in space, so the app reads it back onto the
plane it was drawn on: the longest span across the curve is taken as the chord,
the blunter of its two ends as the leading edge. The plane picker gains an **As
loaded** option, chosen by default, which keeps the curve exactly where it is —
so *load a rib, offset it 2 mm inward, export* gives you the inner wall in the
same plane, in the same place, with nothing else moved. Pick a different plane
instead and the curve is re-placed like a CSV would be; **target chord**,
**angle of attack** and the flips all still apply.

Two things to know:

- **The chord is read off the points, not from a header.** A curve carries no
  metadata, so it comes back to within the point spacing at the nose — a 175 mm
  section may report 174.964 mm. Rescaling to a target chord measures from that.
- **A curve must be flat and must close.** A section that strays off its own
  plane is refused, and so is half a surface: *Split upper/lower* output encloses
  no area, so there is no wall to walk around. Offset the whole loop, and split
  it afterwards if you need the halves.

## UIUC coordinate files

**Browse** also opens the `.dat` files of the UIUC Airfoil Coordinates
Database, downloaded as they are: a title line, then one `x y` pair per line in
fractions of the chord. Both layouts in use read — *Selig*, one contour from the
upper trailing edge round the nose to the lower, and *Lednicer*, a row of point
counts and then each surface from the nose to the tail — and either comes in the
plotter CSV's order, the upper surface first, whichever way round the file runs. The count row is kept aside, never
read as a point, and the nose the two surfaces share is given once.

The title names the section. The chord is measured from the origin, where a
UIUC file puts the leading edge, to the tail, so a section in fractions has a
chord of exactly 1 and a **target chord** of 200 scales every point by 200,
trailing-edge ends included. A section in fractions has no size of its own, so
it will not export until a target chord is set. The file carries no camber
line, so that box is greyed out. As with curves, the format is read from the contents: a `.dat`
saved as `.txt` still reads.

## Trailing edge

A drawn airfoil ends in a point of no thickness. A built one cannot, so **TE
thickness** cuts the section back to a trailing edge you can actually make.

The cut is a *vertical* line — a line of constant chordwise station — placed
where the section stands exactly that thick. The curve comes back with its two
ends one directly above the other, so a single straight line closes the section
in CAD. *Close with TE line* writes that line as its own two-point curve file,
`..._airfoil_te.sldcrv`, which imports as a genuine straight segment; *Auto-close*
instead shuts the loop inside the spline, which bulges slightly across a blunt
gap; in *Leave open* you draw the line yourself, and in *Split upper/lower* the
two halves end level with each other.

**By default the chord ends at the cut.** What the cut takes off is not made up
elsewhere, so a 175 mm airfoil given a 1.5 mm trailing edge comes out about
166 mm long, nose to cut — the airfoil is simply shorter. Set the thickness to
`0`, the default, to keep the section's own trailing edge and its full chord.

**Keep chord after the cut** gets you both. The section is grown back about the
leading edge until it spans its original chord again, and the cut is made a
little further aft to allow for that growth, so the finished section carries the
full chord *and* a trailing edge exactly as thick as you asked: a 275 mm section
cut to a 0.8 mm trailing edge stays 275 mm long with a 0.8 mm gap, instead of the
267 mm it would come out at otherwise. Growing it is a true scaling, not a
chordwise stretch, so the profile is unchanged — but everything grows with it:
that 275 mm SD7037 comes back about 2.8 % thicker, since that is what it takes to
make up the 7 mm the cut removed. The chord it returns to is the one the points
actually span, which for a curve read back in is the chord it reports, not the
nominal one.

The thickness is in millimetres **of the finished part**, so it is applied after
any target-chord rescale, and after any offset — the cut lands on the curve that
actually gets exported. A trailing edge thicker than the section itself is
refused, and a section that already ends blunter than you asked for is left
alone: it has nothing to give up.

## Offset

**Offset** does what SolidWorks *Offset Entities* does to a closed contour: it
walks the surface at a fixed perpendicular distance, so the wall between the
original section and the offset one is the same thickness everywhere. Use it for
a skin, a wall, or a rib pocket.

This is *not* a rescale, and the offset curve is generally **not the same
airfoil**. Holding a constant distance is what matters, and where the two
disagree, distance wins:

- **A sharp trailing edge cannot survive an inward offset.** Where the section
  is thinner than twice the offset, the offset upper and lower surfaces run into
  each other, so the curve is trimmed back to where they cross. An inward offset
  therefore ends in a new, blunter trailing edge, some way forward of the old
  one — the more you offset, the further forward. The same happens at the nose
  once the offset exceeds the leading-edge radius.
- **An outward offset rounds a sharp trailing edge**, to an arc of the offset
  radius, because that is what a true offset of a corner is.
- Offset **too far inward** and the section runs out entirely; the app says so
  rather than writing a curve.

The distance is in millimetres **of the finished part** — it is applied after any
target-chord rescale, so a 2 mm offset is 2 mm of wall whatever the chord. Only
the airfoil surface is offset; the camber line is written unchanged. The offset
appears in the filename (`sd7037-il_airfoil_in2mm.sldcrv`), so a set of walls
does not overwrite itself.

To get a *smaller but identical* profile instead, leave the offset blank and use
**target chord** — that scales the section, thickness and all.

## Orientation

On a **main plane**, two dropdowns place the airfoil outright:

- **Chord runs along** — the signed axis from the trailing edge toward the
  leading edge. Pick the axis the *nose* points along; the body then extends the
  opposite way. On YZ, `+Z` points the nose at +Z and puts the trailing edge at −Z.
- **Up direction** — which way the airfoil's thickness and camber face. Only the
  remaining in-plane axis is offered, and changing the chord axis re-offers it.

On a **3-point or 2-point plane** the chord is fixed by `P1 -> P2`, and on an
**As loaded** plane it is fixed by the curve itself, so those dropdowns are
disabled. Instead, **Flip up direction** mirrors which side of the chord counts
as up.

On a **normal-to-line plane** the line fixes only the plane, not the airfoil's
directions on it, so they follow a convention: seen from `P2`, looking back
along the line at the plane, the chord runs toward global +X (or toward +Y when
the line itself runs along X) and up completes that view. A line along +Z
therefore reproduces the XY plane's frame exactly. Swapping `P1` and `P2` turns
the plane over — same plane, opposite up — and **Flip up direction**, the
in-plane rotation and the angle of attack all apply as usual.

**Rotate in plane** turns the section by `0°`, `90°`, `180°` or `270°` about the
leading-edge point, and works in every mode. A turn goes the way a positive
angle of attack goes — the trailing edge swings toward the *down* side first — so
`90°` stands the section on its tail, with the nose still at the leading-edge
point, and `270°` stands it on its back. `180°` swaps nose with tail *and* top
with bottom, so the shape is unchanged and a cambered section ends up cambered
the other way; it is not a nose-to-tail mirror. The turns are exact: `90°` swaps
and negates the plane's two axes rather than taking a sine of anything, so an
airfoil on a main plane stays exactly on its axes.

**Angle of attack** pitches the section within its plane, about its
**reference point**, and applies in every mode. Positive is nose-up: the
trailing edge swings toward the *down* side of whatever you chose as up, and
with a reference behind the nose the nose rises with it — or drops, for
washout. It is applied last, so it measures against the final orientation —
after any flip or in-plane rotation. Blank or `0` leaves the section unpitched.

Coordinates are written as three tab-separated columns per line, six decimals,
with `mm` on every value. The suffix is what makes the document's own unit
setting irrelevant: SolidWorks holds curve points in metres whatever the file
says, so a 175 mm chord arrives as 175 mm in an inch document too.

> **Trailing edge note:** a *Curve Through XYZ Points* is always an open spline,
> so *Leave open* leaves a visible gap at the trailing edge — it removes the
> point that closed the loop. *Auto-close* is the default and gives a closed
> section; use *Split upper/lower* if your SolidWorks version rejects the
> coincident first/last points of a closed curve as self-intersecting, and
> *Close with TE line* when the trailing edge is blunt and the gap should be
> closed by a straight line rather than by the spline.

## Driving SolidWorks

With a part open in SolidWorks 2026 or newer, the **curves flyout** down the
right-hand side lists the curves in that part and what the app knows about each.
It is opened and closed from **Curves** in the window's SolidWorks bar, and the
window grows and shrinks sideways with it, so the form itself never moves.
Press **Export** and the curves go straight in: any that are not there yet are
imported and named, and any that are there have their points replaced. While
that happens the rollback bar is parked just after the record's own curves and
moved to the end of the tree afterwards — SolidWorks charges for everything standing
below a curve every time one is committed, which on a 397-feature part was the
difference between 29 seconds for a wing and a quarter of an hour. The
document is rebuilt once, at the end, and only what changed.

The point of replacing rather than re-importing is that the feature keeps its
identity. Loft two ribs together, change a chord, press Export, and the loft
rebuilds. Nothing is re-picked.

**It needs `pywin32`.** Without it the app behaves exactly as it did before and
the panel says so. The prebuilt executable already has it.

```
pip install pywin32
```

To see what the app can see, without opening the app:

```
python -m airfoil_converter.swcom
```

That prints every SolidWorks it can reach, its version, the open documents and
their curve features. It is the first thing to run when the panel says something
unexpected. Add `--selection` and it describes whatever is clicked in SolidWorks
instead, which is the first thing to run when a pick refuses something.

### Picking the plane out of the model

The coordinates are already in the part, so they need not be typed twice. Press
**Pick from SolidWorks** under the plane settings and click, in SolidWorks:

1. **A plane** — a reference plane, or any flat face. This is the plane the
   section is placed on.
2. **A line** — a straight edge, or a sketch line. The chord runs along it.
   Press **Skip** to leave the chord to the normal-to-line convention.
3. **The reference point** — a sketch point, or a corner: the leading edge
   with the reference at `0`, the quarter chord at `25`. Press **Skip** to
   leave the reference point where it is.

The form then switches to **3 points** and fills `P1`, `P2` and `P3` in for
you: `P1` is the point you picked, `P2` further along the line, `P3` one chord
length to the up side. Nothing new is stored — a picked plane is an ordinary
3-point plane, so the settings save, reload and export exactly as a typed one
does.

Skipping the line leaves nothing to fix the chord *on* the plane, so the form
falls back to **Normal to line**, whose convention is described under
*Orientation* above.

There is a second **Pick** button beside the reference point, for moving a
section without touching its plane.

Two things worth knowing:

- **The chord runs nose to tail, and a line has two ends.** With the reference
  in the front half of the chord (`0` to `50`) the end nearer the point you
  picked becomes the nose; with it in the back half, the end further from it.
  Skip the point and the line
  keeps its own direction, which is a coin toss — press **Flip up direction**,
  or swap `P1` and `P2` by hand, if the section comes out backwards.
- **Up follows SolidWorks, not the app's own main planes.** A picked plane is
  oriented the way a sketch on that plane is, which on some planes is the
  opposite of the `XY` / `XZ` / `YZ` convention. **Flip up direction** is the
  cure and stays live in 3-point mode.

Picking only reads the selection in SolidWorks; it never changes it. A click
counts when the selection changes, so whatever was already selected when the
pick started is ignored, and to use the same thing twice, click empty space in
between. (Earlier builds cleared the selection after each read, and doing that
while a sketch was open crashed SolidWorks.) For the same reason, **Export**
refuses to run while a sketch is open for editing: joining curves and filing
them in folders both select features. **Cancel** leaves every field exactly as
it was, and a pick nobody finishes gives up after a minute and a half.

### Names

A curve's name comes from the source file and what the curve *is*, never from
the settings that shaped it: `sd7037-il_airfoil`, `sd7037-il_airfoil_te`,
`sd7037-il_camber`. That is deliberate. A name carrying the offset would change
the moment you changed the offset, and the next export would insert a *second*
curve while your loft went on pointing at the first.

Several ribs cut from one aerofoil get a number: `sd7037-il_airfoil`,
`sd7037-il_airfoil_2`, and so on. The number is handed out once, when the record
is created, and never moves afterwards. Press **New curve** to start a fresh one
while keeping every field, which is how the next rib along gets made.

### The blunt trailing edge comes back as one curve

*Close with TE line* deliberately writes two curves: the surface, left open, and
the straight line closing the gap. It has to. A *Curve Through XYZ Points* is one
spline through all its points, so folding the two trailing-edge corners into the
surface curve would make the spline run smoothly through them, rounding both
corners and bowing the flat face outward.

A loft wants one thing to pick, though, so after the two curves are in the part
the app joins them with a **Composite Curve**, named `..._airfoil_joined`. That
joins them rather than refitting them, so the corners stay sharp. Loft the joined
curve, not either half.

It is made once. A composite is derived from its inputs, so every later export
just reloads the two curves underneath and the joined one follows. The camber is
never part of it and stays its own curve, and *Auto-close* and *Split
upper/lower* have nothing to join, so nothing is made for them.

Joining creates a feature, so the **Insert new curves into the open part**
checkbox governs it too.

### The curves go in folders

Four curves per rib, loose in the tree, is four rows that say nothing about
belonging together. So each export's curves go in a folder named after the
export, and those folders go in one folder of their own:

```
Airfoil Curves
    n0012_150mm
        n0012_150mm_airfoil
        n0012_150mm_airfoil_te
        n0012_150mm_camber
        n0012_150mm_airfoil_joined
    n0012_150mm_2
        ...
```

A folder is a row in the tree and not geometry, so nothing a loft points at
moves when one is made. Rename a folder in SolidWorks and the name sticks: the
app finds a folder by what it holds, not by what it is called.

The arrangement is rebuilt rather than patched, because SolidWorks gives no way
to add a feature to a folder that already exists — `MoveToFolder` answers False
whatever it is offered. What it does allow is wrapping a selection in a new
folder, and deleting a folder without disturbing anything it held. So a folder
whose contents are already right is left alone entirely, and one whose contents
have changed is deleted and made again around the full set.

**Track** folders what it takes over, so an older part comes out arranged the
same way.

### What it remembers

SolidWorks stores points and nothing else. The chord, the plane, the angle of
attack, the trailing edge, the source file: none of that survives into the part,
and none of it can be read back out. So the app keeps it beside the part, in
`<part>.airfoils.json`. Click a curve in the panel and its settings come back to
the form.

A part that has never been saved has nowhere to keep that file yet, so its
settings are held in the app until it does. The panel says so, and so does the
status line after an export. Save the part and the file is written there and
then, with everything made before the save still in it — the records are carried
across rather than dropped at the one moment it would hurt most.

### Taking over curves nothing remembers

Curves in the part that no record claims are listed under **In the part, not
tracked**. They turn up when the record was lost, or when curves were made
against a part that was never saved by an older version of the app.

**Track** takes them over. Their names are all that is left of them, and a name
carries the stem, what the curve is and its number — enough to group them back
into the exports that made them and to update those same features again, rather
than making a second set beside them. The settings are gone for good: they lived
only in the record. So an adopted record says `adopted` where the others show a
leading edge, and its card says outright that nothing was remembered. Open it,
set the form up as you want it, and Export takes it over from there.

Curves this app did not name are left alone.

### Making a second rib

**New curve** stops editing the rib you were editing and starts one that does
not exist yet. Because it changes nothing on the form — that is the point of it,
the second rib is the first one moved along the span — the new curve is listed
at the top of the flyout straight away, selected, with `not exported yet` under
it. That row is the answer to "am I about to update this rib or make another
one".

Its **Name** is editable in the card below the list, and it is the name Export
carries into SolidWorks: type `rib_tip` and the features come out
`rib_tip_airfoil`, `rib_tip_camber`. Left alone it follows the source file, as
it always did. A rib that has been exported keeps the name it was made with —
the field greys out — because renaming it would leave its old curves behind in
the part.

### Things it will not do

- **It never deletes a feature.** A wrong delete destroys work; a wrong insert
  only clutters. Change the trailing-edge mode from *Close with TE line* to
  *Auto-close* and the app warns that the `_te` curve is now unused, then leaves
  it in the tree for you to remove.
- **An inserted curve is only a curve.** Adding it to a loft or a surface is
  still yours to do, and the status line says so each time.
- **It follows the active document only.** Curves go into the part in front of
  you, and nowhere else.

### The files stay live

The exported `.sldcrv` files are no longer output you can throw away. A refresh
re-reads them by path, so moving or deleting them breaks the link. Keep them
where they land.

## Wings

The **Wing** tab lofts ribs you have already exported into a wing, and can
offset the whole wing at once: its sections, its leading edge and its trailing
edge together, so the result is a true offset of the wing and not just of each
rib.

1. Export every rib on the **Airfoil** tab first. The wing reads each rib's
   settings from the part's record, so the part must be saved.
2. On the **Wing** tab, select the ribs the wing is lofted through.
3. Give each edge a **curve file**, or make it a **straight line** from the root
   rib to the tip rib.
4. Say whether each **end** is open or closed (see below).
5. Pick how the **thickness** runs between ribs (see *Shape between ribs*).
6. Leave **Offset** blank and **Export**: the wing's own sections, its edge
   curves and its surface guides go into the part beside the ribs. Loft the
   sections, root to tip, with all of the rest as guide curves.
7. Press **Make offset copy**, enter a distance, pick *Inward* or *Outward*, and
   **Export** again: the offset wing's sections, its edges and its surface
   guides go in beside it. Loft them the same way.

**Check** works the wing out without exporting anything and says what it found,
including the wall thickness it expects. Loft the curves yourself afterwards;
the status line lists what to pick.

### Shape between ribs

A loft through two ribs and two edge curves makes up its own mind about the
shape in between — and it is not the airfoil scaled to the chord. Measured on a
real one, SolidWorks blends the two profiles *in millimetres*, straight from
root to tip, and only stretches them along the chord to meet the edges; on a
1000 mm wing tapering 275 to 136.5 mm along a curved leading edge that left the
middle 3 mm thinner than the airfoil scaled would be. An offset worked out for
one shape and lofted in the other runs into its own skin.

So the app decides the shape, and holds both lofts to it with **surface
guides**: curves along the upper and lower surface at 1, 2, 3.5, 5, 7.5, 10,
15, 20, 25, 30, 40, 50, 60, 75, 90 and 95 % of the chord, named
`wing_upper_01`, `wing_upper_3p5` … `wing_lower_95`. SolidWorks sags between
guides — up to 0.15 mm with them 10 to 25 % apart — and this spacing holds a
real loft to 0.05 mm over 99 % of the skin. An offset wing's guides start at
2 %: nearer an inward offset's nose SolidWorks will not loft through them.

Every wing goes in as **sections and guides together**: sections where its
shape is planned to change — at least every 140 mm, and more wherever an
edge's sweep turns — and guides that meet every section at a point of its own,
at the same place on each. For the wing itself that point is one of the
numbered points every section of the model is drawn with; for an offset wing,
whose sections are its own outlines, each section is given a point at every
guide's chord fraction. A guide that only landed on each section's nearest
point zigzagged between sections close together, and SolidWorks would not loft
two of them. Measured from STEP on a 1 m wing offset 1.35 mm, lofted this way
99.9 % of the inner skin is within 0.05 mm of the intended wall, against 91 %
for root-and-tip lofts; both lofts stay within 0.005 mm of the model over 99 %
of their skin.

A rib is modelled as SolidWorks draws it: a Curve Through XYZ Points is a
natural cubic spline through the points, spaced by the distance between them,
and straight lines between the same points cut up to 0.18 mm inside it at the
nose. An offset wing's profile that comes to a corner — an inward offset deeper
than the nose radius — would loop a spline round it, so every section of an
offset wing is written in two halves meeting at its foremost point
(`wing_inner_s01_upper`, `…_lower`), corner or not: a loft will not join
profiles cut into different numbers of pieces. The wing's own sections have a
round nose, and go in as its ribs do, one curve round it: cut there, each half
of a spline ends with no curvature, and a round nose drawn that way comes out a
wedge. The joined curve is still the one to pick.

**Loft** on the Wing tab builds the chosen wing's loft in the open part —
`wing_loft`, `wing_inner_loft` — through every profile and guide it exported;
tick *Loft in SolidWorks after export* to have it done after each export. A
loft already there is left alone, since it follows its curves; delete it to
loft again. Where SolidWorks will not make the solid, the surface loft is
made, flat caps put across its two ends, and the three knitted into a solid;
where even that will not close, the surface loft is left and the status line
says so. Each passes through a point
of every profile the loft is given, so the loft accepts it. **Thickness** says
which shape they hold:

- **Blended root to tip** — what a loft through the ribs makes on its own. The
  default, so a wing already lofted that way keeps its look.
- **Airfoil scaled to chord** — the same airfoil, in proportion, all along the
  span.

Loft the outer wing *and* the offset wing with their surface guides. Without
them the lofts take their own shape between sections, and the wall between is
not the one worked out.

### What a wing needs

- **Ribs at distinct stations along the span.** They need not be parallel: a
  vertical root beside outer ribs square to the dihedral is fine, and so is
  twist. Two ribs may lean on each other by up to 30°, as long as neither
  reaches through the other's plane. Between two ribs the wing's stations turn
  smoothly from one rib's plane to the next, and the offset is measured in 3D
  against those planes, so a leaning rib is offset as truly as a square one.
- **Edges that pass through every rib**, within 0.1 mm — a loft will not take a
  guide curve that misses a profile. A straight edge only works if the ribs in
  between line up on it; a curved leading edge needs a curve file.
- **Ribs that finish their trailing edge alike.** An offset wing follows them.
  With *Close with TE line*, the trailing-edge curve may cross the straight line
  anywhere along it. *Split upper/lower*, and *Leave open* with a blunt trailing
  edge, cannot make a wing: neither leaves a point for the edge to run through.

The root is the end nearer the part's origin; tick *The root is the end further
from the origin* if yours is the other way round.

### Open and closed ends

- **Open**: the skin carries on past this end — a centreline the wing is
  mirrored about, or a joint. The offset wing ends where the wing does.
- **Closed**: the wing ends in a flat face, and that face is skin too. An
  inward offset moves the end in by the offset; an outward one moves it out and
  rounds the edge with three extra sections.

A half wing mirrored at the centreline is open at the root and closed at the tip,
which is the default.

### How the offset is worked out

A flat offset of each rib is only a true offset where the skin runs straight
along the span. Where the wing is swept, tapered or raised, the skin leans out
of the rib's plane and a flat offset leaves the wall thinner than asked — at a
tip whose leading edge hooks back, down to nothing. So:

- Where the edges sweep less than 20°, each point is offset further in the
  rib's plane by exactly what the lean of the skin there needs.
- Where they sweep harder, each point is solved against the true 3D distance to
  the skin around it, and trimmed wherever another stretch of skin comes closer.

The offset shape does not change in a straight line along the span, so **the
offset wing is worked out through sections of its own**: at least every 140 mm,
more wherever an edge's sweep turns, and more again wherever the blend between
two of them would stray off the wall — a few times as many as the wing has
ribs, crowded toward a hooked tip. Its edge curves and surface guides are drawn
through all of them, and every section is exported, numbered root to tip:
`wing_inner_s01`, `wing_inner_s02`, ….

A first export gets a few more sections than the wall needs, and a later
change of offset keeps the number the loft already has, so the edit reloads
the same curves and the loft follows it. Only if the new offset cannot be
held to the wall with that many does the number change; then the app asks
first, because the loft needs its profiles picked again, and sections no
longer made are left in the part, unused.

An inward offset deeper than the airfoil's nose radius folds the nose into a
crease, and on a tapered wing that crease grows along the span: on one 1 m
wing offset 1.35 mm it went from none at the root to over 100° at 750–985 mm
and back to 30° at the tip. Each section is cut at its foremost point, where
the leading-edge curve meets it, so the seam between the loft's upper and
lower faces runs along that curve, and the crease lies just beside the cut,
inside one half; a loft through all the sections follows it through their
points. They used to be cut at the crease itself, but near a closed tip,
where the leading edge sweeps into it, which side of the nose turns hardest
changes from one section to the next: the seam jumped by up to 0.9 mm and
back, the leading-edge curve ran beside it rather than along it, and
SolidWorks refused the solid loft at 0.5–1.25 mm on the wing it was found on.
A loft through root and tip alone only meets
it through the leading-edge guide: SolidWorks cut across it, held the wall to
±0.05 mm over about three quarters of the surface against all of it with every
section, and at 1.30–1.40 mm grew a sliver face along the tip that kept the
loft from ever being a solid.

With *Close with TE line*, each exported section also gets its straight line
and a joined curve, `wing_inner_s01_joined`; loft those.

### A blunt trailing edge

A trailing edge closed by a line is a face, so the wing gets an edge curve
along each corner, `wing_te_upper` and `wing_te_lower`, instead of one down the
middle. A straight-line trailing edge runs corner to corner. A trailing-edge
curve file only says where the trailing edge runs along the span: it has to
meet each rib's trailing-edge line, or that line carried on up to 1 mm past a
corner, and the two corner curves follow it through each rib's own corners.

**How close it gets.** The app checks the wall between the two wings as it
models them. For a 1000 mm half wing whose leading edge hooks back to 84° at the
tip, it comes out within about 3% of the offset inward (2.5 mm: 2.45–2.52 mm),
and within 7% outward, where the last millimetre or so at the tip's nose runs a
little thick. That is only as true as the lofts follow their guides, so measure
the real wall on the lofts in SolidWorks — a section view and **Measure** —
before you rely on it.

The wing's curves go in folders like the ribs', gathered under **Wing Curves**.

## Wing tips

The tip tools extend a wing's existing stations with a rounded cap and
write the section curves, guides that meet at the tip, and a plan for a
single solid Boundary in SolidWorks.

Install the optional `tip` extra with the MCP server, then start the server
with `--tips`. The tip tools use NumPy and SciPy. The window and the usual MCP
tools keep their existing installation requirements.

```
python -m pip install -e ".[mcp,tip]"
```

For a Windows MCP server, use the Windows workspace path.

```
airfoil-converter-mcp --workspace C:\work\wing --tips
```

For a WSL MCP server, use the WSL path to the same exchange directory.

```
airfoil-converter-mcp --workspace /mnt/c/work/wing --tips
```

Both tools accept each input record as an inline JSON object or a JSON file
path in the workspace or a configured read root.

- `plan_tip` takes `law_source` (a version 1 `cap-law-source` record) and
  `settings` (an object with `reach_mm` and optional overrides). It returns
  the cap layout and guide fractions without writing files.
- `build_tip` takes those same inputs, a `name`, and `wing_stations` (a
  version 1 `wing-builder-law-stations` record in millimetres, ending at the
  cap attachment and in the same frame as the law source). Give it a
  `folder` in the workspace to hold the bundle. An optional `project` is
  read for feature ownership and supplies the default folder when given.
  Otherwise the default is the workspace. Retries can replace earlier
  verified output from the same bundle. Use `overwrite: true` to replace
  edited or unmanaged files.

For example, call `build_tip` with the two input records already in the
workspace.

```json
{
  "name": "tip",
  "wing_stations": "wing-stations.json",
  "law_source": "cap-law-source.json",
  "settings": {"reach_mm": 11.37},
  "folder": "tip-bundle"
}
```

Keep the curve files with `boundary-plan.json`, `tip-point.json`,
`stations.json`, `tip-report.json`, and `SHA256SUMS.json`. The plan names
the ordered Boundary profiles, guides and blunt-section joins. The report
covers the written curves and their seam, with any flags and notes. The
native build and its receipt come from a separate command.

On Windows, with SolidWorks 2026 or newer already running, install the
`live` extra in the Python environment that runs the executor. Give it the
bundle directory and a separate new or empty output directory.

```
python -m pip install -e ".[live]"
python -m airfoil_converter.swboundary C:\work\wing\tip-bundle --out C:\work\wing\tip-result
```

The command attaches to the running SolidWorks session and creates a new
part. With multiple sessions, pass `--pid` with the intended SolidWorks
process ID. It validates the bundle hashes, writes `boundary.json`, exports
`boundary.STEP` and saves `boundary.SLDPRT` before checking that the part
survives a forced rebuild. A missing common guide-end vertex stops the build
at the tip sketch. A SolidWorks refusal stops the build and is recorded in
the receipt.

To build an inner (offset) bundle with its outer one, give the inner bundle
with `--inner`:

```
python -m airfoil_converter.swboundary C:\work\wing\tip-bundle --inner C:\work\wing\tip-bundle-inner --out C:\work\wing\tip-result
```

Both bundles are validated first; the inner one must name the outer one's
manifest in its `offset-report.json` and record no refusal, and such an inner
bundle given alone is refused. The outer Boundary is built as above, then the
inner curves, tip point and Boundary go into the same part with no merge, and
the part must hold exactly two fault-free solids. One STEP holds both. If
anything in the inner phase fails (a refusal, a failed check, a COM error),
the receipt's `inner` records it and any Boundary feature the inner phase
added is deleted (not suppressed, so the saved part carries no failed
feature). If the part then holds the outer body alone, as before the inner
phase, that is exported, saved and rebuilt and the command exits with 3;
otherwise nothing is exported.

**Keep Edit Feature closed on the Boundary.** Keep the rollback bar below it
and leave `tip_point` alone once the Boundary exists. SolidWorks can spend
minutes re-solving the curves.

A bundle of a set of inner bodies (below) is built on its own, in a new part, by the same command without `--inner`.
Given the set's folder instead, the one with `inner-bodies.json` in it, the command builds every body in its own new
part and its own folder under `--out`. One that fails does not stop the others: it exits with 3 and
`inner-bodies-receipt.json` says which were built. It opens and changes no existing part.

### Inner offset

An inner body is the wing offset inward by the true 3D distance and ended in its own round cap, which closes inside the
offset at half chord. [design/INNER-BODIES.md](design/INNER-BODIES.md) has the rules and what SolidWorks built. There are
two ways to make one.

**Beside the outer body.** Give `build_tip` `"offset": {"inward_mm": 1.2}` and a `folder`. The inner bundle goes in the
same folder name with `-inner` appended, or in `offset.folder`. The two folders must be apart: neither may be the other
or lie inside it. Everything in it is named `inner_...`, so `swboundary --inner` can build it in the outer body's part.
From Python, `tip.build.build_tip_offset(...)` returns the outer bundle, byte for byte what `build_tip` writes, the inner
one, and the reason when the offset is refused.

**A set of depths, each in its own part.** `"inward_mm"` can be a list: `{"inward_mm": [1.5, 1.65], "pairs": [[1.5,
1.65]]}`. The folder then holds:

- `inner-bodies.json`, the parent manifest: the depths, their pairs, each bundle's hash, notes and flags, and the depths
  that were refused, with the reason and the deepest depth that works;
- `outer-sections.json`, the wing the bodies were offset from, and its hash is in the manifest;
- a bundle per depth, `in150` for 1.5 mm, with every name in it starting `in150_`.

More options go in `offset` for either way:

| Option | Meaning |
| --- | --- |
| `pairs` | Depths that nest, a list of two each. A pair shares its cap's start, and the deeper cap is shortened to keep the clearance. For a list of depths only. |
| `top_seam` | No cap starts below this place. |
| `starts` | Depth to a pinned place for its cap's start: `{"1.5": {"up": 80}}`. |
| `reaches` | Depth to a pinned cap reach, mm. |
| `nose_radius` | One radius, mm, for every inner nose tighter than it. Off by default. |

A place is `{"up": mm}` or `{"outboard": mm}`, where the leading edge passes that coordinate, or a section's name in
`outer-sections.json` (`wing_s004`). `tip.build.build_tip_offsets(...)` takes the same options in Python.

A wing that comes as a `wing-outer-sections` file, as Wing Builder exports, needs no cap law. Make its set with

```
python -m airfoil_converter.tip.inner_bundle outer-sections.json --depth 1.5 1.65 --pair 1.5 1.65 --top-seam fin_s036 --out bodies
```

or `tip.inner_bundle.build_set(...)` in Python. `--start 1.5=up:80`, `--reach 1.5=9.7` and `--nose-radius 0.2` are the
other options. It exits with 0 when every depth was made and every pair keeps its clearance, 3 when some were, and 1 when
none was.

Each bundle has two files a tip bundle has not: `offset-report.json`, with the wall on and between the written curves, the
cap, the guides and the nose rounding, and `check-points.json`, points the finished body should pass through that no
written curve was made from.

A depth is refused when its wall would be more than 0.005 mm short, or over it below the cap, when no cap fits above the
top seam, or when a check of its curves fails. A trailing edge that stays blunt at that depth is refused too, because
SolidWorks has only been shown to build the cap on a sharp one; a deeper offset closes the edge. A refused depth writes no
bundle, a bundle an earlier build left in its folder is removed, and the others and the outer bundle are still written.

Flags to look at before building: `guide_row_ratio_not_built_before` (SolidWorks has built 0.60 and 0.65),
`guide_rows_dropped`, `cap_misses_its_conditions` (a pinned start or reach), `creased_nose` (these build) and `notes`.

Through SW-Agent, [design/inner-bodies/build-inner.cs](design/inner-bodies/build-inner.cs) builds one bundle in a new part;
its only parameter is the bundle's folder. SolidWorks cannot read curve files from a network path such as
`\\wsl.localhost\...`, so the script refuses one before it starts: copy the set to a local drive first. `swboundary` copies the
curves into `--out` before SolidWorks reads them, so there only `--out` must be on a local drive. To check what SolidWorks built, from the STEP files (needs cadquery-ocp):

```
python -m airfoil_converter.tip.step_check bodies in150=in150.STEP in165=in165.STEP --out report.json
```

It reads the shape, the wall, the cap against the intended one and the gap of every pair, and says PASS or FAIL. SolidWorks
may return a body's skin cut across at every section: that passes as long as every seam is smooth.

### Measured shapes

| Shape | Supported cases and observations |
| --- | --- |
| Sharp wedge | Swept Wing B over reaches of 0.114 to 0.514 times the attachment chord, plus swept55 and twisted test wings. The edge comes out smooth and can be about 0.01 mm off the written profile. |
| 0.4 mm blunt trailing edge | Wing B over the same reach range, plus flat, swept55, twisted and fin40 test wings. |
| Round closed trailing edge | Flat and fin40 passed as test shapes, with flags. The fin5 closed tip also built, with the zebra exception below. |

For sharp tips, `sharp_steps_short` counts the steps between the last profile
and the tip. The default is 3 and 2 is allowed. Both public tools refuse 1
before any curves are written. The one-step anchor was built as a bundle
only through the private acceptance path and SolidWorks refused the
Boundary.

Set `sections_start_at_trailing_edge: true` when supplying a known
trailing-edge-first outline that the nose guard would reject, such as the
elliptical fins. This adds `nose_guard_bypassed`. The report can flag the drawn
section deviation (`drawn_sections`), drawn guide deviation
(`drawn_guides`), the turn angle at a drawn closed-curve corner
(`round_te_turn`), and nose-side switches on an
ambiguous flat nose (`leading_edge_side_changes`). The
last-station trailing-edge corner allowance defaults to 1e-6 mm and can
be raised to 5e-6 mm with `last_station_limit_mm`, as in the twisted blunt
case. A raised allowance is flagged.

The blunt 5 mm fin (reach about 0.06 of its 85 mm chord) is unsupported.
SolidWorks refused it with a complete selection and a correctly tied tip.
The `notes` in `tip-report.json` record a blunt reach below 0.114 of the
attachment chord. The executor reports the refusal without switching features or
edge shapes. Other combinations of wings, reaches, rim radii or strip widths
can be attempted and carry a note about the measured envelope.

All 22 SW-Agent acceptance cases matched the earlier sweep. SolidWorks built 20.
Nineteen passed their checks, including thirteen with flags. All 20 built
caps measured within 0.010 mm, which is reported separately from the
0.012 mm cap distance gate. The largest cap-law-to-STEP distance was
0.009993575 mm on `wb-sharp-457`. The reverse maximum was 0.006756353 mm on
`swept55-blunt`. The largest wing input-section distance was 0.009770337 mm
on `wb-sharp-114`. On `fin5-sharp`, the upper and lower old-tip zebra
direction readings near the nose were 0.575265° and 0.577476° against a
0.5° limit. Its zebra gradient check passed.

## MCP server

Another agent can drive the Converter without its window, through an
[MCP](https://modelcontextprotocol.io) server: read a section, finish and
export ribs, stand a wing up from them, and get back the numbers and the loft
plan. It does what the window does, through the same code, so a rib or a wing
written by an agent is byte for byte the one the window would have written,
and its records are the same `*.airfoils.json` sidecar the window keeps
beside a part.

The server is an optional extra, as the SolidWorks link is, and needs Python
3.10 or newer. From the repository checkout, install it and pass an existing
directory as the workspace.

```
python -m pip install -e ".[mcp]"
airfoil-converter-mcp --workspace C:\work\wing
```

You can also run `python -m airfoil_converter.mcp --workspace DIR` after
installation. It talks over stdio. Every path a tool takes is resolved
against the **workspace**, symlinks followed, and refused if it lands outside;
nothing is ever written anywhere else. `--read-root DIR` (repeatable) adds a
folder sources may be read from but never written to. For Claude Code, in the
project's `.mcp.json`:

```json
{
  "mcpServers": {
    "airfoil-converter": {
      "command": "airfoil-converter-mcp",
      "args": ["--workspace", "C:\\work\\wing", "--read-root", "C:\\airfoils"]
    }
  }
}
```

A **project** is a part's path, such as `wing.SLDPRT`; the part need not exist.
Settings are the form's, by field name, as text: `converter_info` lists every
one with its meaning and default. A new section starts as the window's form
does when it loads one, with one difference: the reference point defaults to
`0`, the leading edge, where the window's fresh form says `25`. The tools:

| Tool | Does |
| --- | --- |
| `converter_info` | Version, units and axes, every `ExportSpec` and `WingSpec` field, the trailing-edge modes, whether SolidWorks is reachable, the workspace and read roots. |
| `read_section` | A CSV or curve file: name, points, chord, leading and trailing edge, TE gap, thickness and where, and a curve's plane. |
| `finish_section` | What an export of it would make, writing nothing: each curve's name, points, bounding box; the finished chord and TE thickness. |
| `export_rib` | Export a rib: write its curve files and record it in the project, new or again. |
| `list_project` | A project's ribs and wings, and whether each curve file is there and unchanged. |
| `check_wing` | Try a wing, new or with changes (ribs, edges, ends, thickness rule, offset, folder), saving nothing: what the Result panel says, the planform, the expected wall, and what a build would retire. |
| `build_wing` | The same, then write the wing's curves and its record together, and return the loft plan: profiles root to tip, guides, and the files. |
| `naca4` | Make a NACA four-digit section (cosine-spaced, Selig order, chord 1); save it as a `.dat` file to export it. |
| `blunt_trailing_edge` | Cut a section's trailing edge to a thickness in mm, saying where the cut fell, the chord it left and the regrowth scale. |
| `split_section` | Camber and half-thickness on a common grid of chord stations, from the true nose. |
| `morph_sections` | A section part way from one to another, its trailing edge held at a thickness in mm; save it as a `.dat` file. |
| `nose_radius` | The nose radius off the curve through the points, and across a swept leading edge. |
| `place_section` | Stand a section on any plane by its nose, chord and up directions, chord and twist; write the curve if asked. |
| `build_law` | Sections at the caller's own stations, with edges and surface guides through them, written as curve files with a loft plan in `build_wing`'s shape. Not recorded in a project. |
| `plan_tip` | With `--tips`, preview the rounded cap layout and guide fractions without writing files. |
| `build_tip` | With `--tips`, write the wing and rounded cap curves and the plan for one SolidWorks Boundary. See [Wing tips](#wing-tips). |
| `fetch_uiuc` | Only with `--allow-network`: download a coordinate file from the UIUC database into the workspace, with a note of its URL and when it was retrieved. |

The profile tools take a section the same way: a path to a CSV, UIUC `.dat` or
curve file, or its points inline as `[[x, y], ...]`, trailing edge round the
nose and back. They work in the section's own chord frame — the true nose at
the origin, the middle of the trailing edge at (1, 0) — and a section in
fractions of its chord (a UIUC file, a NACA or morphed profile) needs its
chord in millimetres before it can be exported or measured in millimetres.
Their `chord_mm` is that frame's chord, nose to the middle of the trailing
edge; an export's target chord keeps the window's meaning, the source's own
chord. A tool that writes a file you name (`save_as`, `write`, `build_law`,
`fetch_uiuc`) replaces only its own earlier output, never a file it did not
write unless asked with `overwrite`, and never writes through a link.

Points come back only when asked (`include_points`), at the curve files'
precision and capped; big geometry goes to curve files. A refusal comes back
as a tool error carrying the Converter's own message. A CAD bridge can use
the loft plan and curves. Rounded-tip bundles have a separate Windows
executor described under [Wing tips](#wing-tips). The server design is in
`design/MCP-SERVER.md`.

## Building the executable

```
pip install pyinstaller pywin32
build.bat
```

This produces `dist\Airfoil Converter v1.9.exe`, a single self-contained file.
If `build.bat` cannot find `pyinstaller`, use `python -m PyInstaller` instead —
pip may have installed the scripts outside your PATH.

## Development

```
pip install pytest
python -m pytest
```

The MCP server's tests (`tests/test_mcp_*.py`) are skipped unless the `mcp`
extra is installed.

Layout:

```
src/airfoil_converter/
  parser.py     # CSV or UIUC .dat -> metadata + point sections; curve file -> XYZ points
  geometry.py   # plane frames, 2D<->3D transform, trailing-edge handling, offsetting
  profile.py    # NACA sections; camber and thickness, morphs, placing, sections along a law
  writer.py     # .sldcrv / .txt output
  export.py     # the form as data, and the curves it produces
  wing.py       # a wing stood up from its ribs: axes, edge curves, the loft between
  wing_offset.py # offsetting the whole wing, and measuring the wall it leaves
  wing_build.py # a wing's settings -> the curves it puts in the part
  store.py      # what the app remembers about a part's curves
  swcom.py      # the only module that talks to SolidWorks
  swlink.py     # insert, refresh, rebuild -- in that order
  swloft.py     # loft a wing in SolidWorks and write each loft to STEP
  gui.py        # tkinter window: the panels, the handlers, the poll
  wing_tab.py   # the Wing tab
  theme.py      # every colour, size and face the window uses
  widgets.py    # the controls the design asks for, drawn by hand
  ui_text.py    # the readouts and tracker rows, worked out without a window
  mcp/          # the MCP server (optional extra; nothing else imports it)
    server.py   #   command line, workspace and path rules, errors, make_server()
    tools_info.py    # converter_info
    tools_section.py # one section: read, finish, export, project records
    tools_wing.py    # wings: check, build, loft plan
    tools_profile.py # profiles: NACA, blunt cut, split, morph, nose, place, law, UIUC fetch
tests/
main.py         # entry point
```
