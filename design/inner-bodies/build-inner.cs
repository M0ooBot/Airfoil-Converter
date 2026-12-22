// Build one inner body's bundle through SW-Agent, in a new isolated part: sections, tip point and guides in one Boundary,
// as design/inner-bodies/spike/build-inner.cs proved on S3F. Any bundle of tip/inner_bundle.py will do.
// sw_run_snippet: effects edits-open-document, newDocument part, writeContract agent-v1, recoveryPolicy agent-managed.
// params: bundle = Windows path of the bundle's folder (in150, with boundary-plan.json, offset-report.json and
// check-points.json in it).
// A refusal, or a Boundary with a rebuild error, is returned and not thrown, so the part stays open for a look.
// built = one Boundary without error, one fault-free solid with the planned faces, edges and vertices or with exactly those
// of the same solid cut at every section (shape says which; this script does not look whether the cuts are smooth, step_check
// does), and every point read (sections, guides and check points) within 0.02 mm of it, leaving out the crest (the last 2 mm of height below the
// tip), which is reported apart: near the crest judge the wall on the exported STEP (airfoil_converter.tip.step_check).
var doc = ctx.Document ?? throw new InvalidOperationException("A new isolated part is required.");
if (doc is not PartDoc part || !string.IsNullOrEmpty(doc.GetPathName()))
    throw new InvalidOperationException("The Boundary must be built in an untitled part.");

const double OnBodyMm = 0.02, CrestHeight = 0.002;
var folder = ctx.Params.GetString("bundle");
// SolidWorks cannot read curve files from a network path such as \\wsl.localhost\...: say so before the part takes any
if (folder.StartsWith(@"\\") || folder.StartsWith("//"))
    throw new InvalidOperationException($"The bundle {folder} is on a network path, and SolidWorks cannot read curve files "
        + "from one. Copy the set to a local drive (C:\\...) and pass that folder.");
using var specification = System.Text.Json.JsonDocument.Parse(File.ReadAllText(Path.Combine(folder, "boundary-plan.json")));
var plan = specification.RootElement;
if (plan.GetProperty("format").GetString() != "airfoil-converter-boundary-plan" || plan.GetProperty("version").GetInt32() != 1
    || plan.GetProperty("units").GetString() != "mm")
    throw new InvalidOperationException("Not a version 1 boundary plan in millimetres.");
if (plan.GetProperty("picks").EnumerateObject().Any())
    throw new InvalidOperationException("Single closed profiles need their pick points, which this script does not use.");
var expectedBody = plan.GetProperty("expected_body");
var files = plan.GetProperty("files").EnumerateObject().ToDictionary(row => row.Name, row => row.Value.GetString()!);
var imports = plan.GetProperty("imports").EnumerateArray().Select(value => value.GetString()!).ToArray();
var joins = plan.GetProperty("joins").EnumerateArray()
    .Select(row => (name: row.GetProperty("name").GetString()!,
                    curves: row.GetProperty("curves").EnumerateArray().Select(value => value.GetString()!).ToArray())).ToArray();
var tip = plan.GetProperty("tip").EnumerateArray().Select(value => value.GetDouble() / 1000).ToArray();
var operation = plan.GetProperty("ops").EnumerateArray().Single(row => row.GetProperty("op").GetString() == "boundary");
string[] Curves(string side) => operation.GetProperty(side).EnumerateArray()
    .Where(row => row.TryGetProperty("curve", out _)).Select(row => row.GetProperty("curve").GetString()!).ToArray();
var profiles = Curves("d1");
var guides = Curves("d2");
var boundaryName = operation.GetProperty("name").GetString()!;
var tipName = plan.GetProperty("settings").GetProperty("tip_constraint").GetProperty("name").GetString()!;
using var report = System.Text.Json.JsonDocument.Parse(File.ReadAllText(Path.Combine(folder, "offset-report.json")));
var cap = report.RootElement.GetProperty("cap");
var up = cap.GetProperty("up").EnumerateArray().Select(value => value.GetDouble()).ToArray();
double reach = cap.GetProperty("reach_mm").GetDouble() / 1000;

var manager = doc.FeatureManager;
var selection = (SelectionMgr)doc.SelectionManager;
object[] Items(object? value) => value is Array array ? array.Cast<object>().ToArray() : Array.Empty<object>();
double Distance(double[] a, double[] b) => Math.Sqrt(a.Take(3).Zip(b, (x, y) => (x - y) * (x - y)).Sum());
SelectData Mark(int n) { var data = selection.CreateSelectData(); data.Mark = n; return data; }
bool PickCurve(string name, bool append, int mark) =>
    doc.Extension.SelectByID2(name, "REFERENCECURVES", 0, 0, 0, append, mark, null, 0);
Feature Last() => doc.Extension.GetLastFeatureAdded() as Feature
    ?? throw new InvalidOperationException("Could not identify the new feature.");
Feature Named(string name) {
    var feature = Last();
    feature.Name = name;
    if (feature.Name != name) throw new InvalidOperationException("Unexpected feature name " + feature.Name);
    return feature;
}

Feature? boundary = null;
string vertexGuide = "";
int featuresBefore = 0, featuresAfter = 0;
bool inserted = false;
string? rebuildError = null;
try { using (Kit.Batch(doc)) {
    doc.SetUnits((short)swLengthUnit_e.swMM, (short)swFractionDisplay_e.swDECIMAL, 0, 6, false);
    var features = new Dictionary<string, Feature>();
    foreach (var name in imports) {
        doc.ClearSelection2(true);
        if (!doc.InsertCurveFile(Path.Combine(folder, files[name])))
            throw new InvalidOperationException($"SolidWorks could not read curve {name} from {Path.Combine(folder, files[name])}.");
        features[name] = Named(name);
    }
    foreach (var join in joins) {
        doc.ClearSelection2(true);
        for (int i = 0; i < join.curves.Length; i++)
            if (!PickCurve(join.curves[i], i != 0, 1))
                throw new InvalidOperationException("Could not select " + join.curves[i]);
        if (!doc.InsertCompositeCurve()) throw new InvalidOperationException("Could not join " + join.name);
        Named(join.name);
    }
    ctx.Log($"imported {imports.Length} curves and joined {joins.Length} sections");

    SketchPoint? point = null;
    {
        doc.ClearSelection2(true);
        var sketchManager = doc.SketchManager;
        sketchManager.Insert3DSketch(false);
        try {
            point = sketchManager.CreatePoint(tip[0], tip[1], tip[2])
                ?? throw new InvalidOperationException("Could not draw the tip point.");
            doc.ClearSelection2(true);
            if (!point.Select4(false, null)) throw new InvalidOperationException("Could not select the tip point.");
            foreach (var name in guides) {
                if (features[name].GetSpecificFeature2() is not ReferenceCurve curve) continue;
                foreach (var edge in Items(curve.GetSegments()).OfType<Edge>())
                    foreach (var end in new[] { edge.GetStartVertex() as Vertex, edge.GetEndVertex() as Vertex }) {
                        if (vertexGuide.Length > 0 || end?.GetPoint() is not double[] xyz || Distance(xyz, tip) > 1e-8) continue;
                        if (((Entity)end).Select4(true, null)) vertexGuide = name;
                    }
                if (vertexGuide.Length > 0) break;
            }
            if (vertexGuide.Length == 0 || selection.GetSelectedObjectCount2(-1) != 2)
                throw new InvalidOperationException("No guide ends on the tip point.");
            doc.SketchAddConstraints("sgCOINCIDENT");
        } finally {
            doc.ClearSelection2(true);
            sketchManager.Insert3DSketch(false);
        }
        var sketchFeature = Named(tipName);
        var sketch = (Sketch)sketchFeature.GetSpecificFeature2();
        point = Items(sketch.GetSketchPoints2()).OfType<SketchPoint>().Single();
        if (Distance(new[] { point.X, point.Y, point.Z }, tip) > 1e-8 || sketch.GetConstrainedStatus() != 3)
            throw new InvalidOperationException("The tip point moved or is not fully defined.");
    }

    doc.ClearSelection2(true);
    int d1Count = profiles.Length + 1;
    var expected = new List<(string name, int mark)>();
    for (int i = 0; i < profiles.Length; i++) {
        int mark = 1 + 8192 * (i + 1);
        if (!PickCurve(profiles[i], i != 0, mark)) throw new InvalidOperationException("Could not select " + profiles[i]);
        expected.Add((profiles[i], mark));
    }
    int tipMark = 1 + 8192 * d1Count;
    if (!point!.Select4(true, Mark(tipMark))) throw new InvalidOperationException("Could not select the tip point.");
    expected.Add((tipName, tipMark));
    for (int i = 0; i < guides.Length; i++) {
        int mark = 2 + 8192 * (i + 1);
        if (!PickCurve(guides[i], true, mark)) throw new InvalidOperationException("Could not select " + guides[i]);
        expected.Add((guides[i], mark));
    }
    if (selection.GetSelectedObjectCount2(-1) != expected.Count)
        throw new InvalidOperationException("SolidWorks returned an incomplete Boundary selection.");
    for (int i = 0; i < expected.Count; i++) {
        var picked = selection.GetSelectedObject6(i + 1, -1);
        var name = picked is SketchPoint ? tipName : (picked as Feature)?.Name;
        if (name != expected[i].name || selection.GetSelectedObjectMark(i + 1) != expected[i].mark)
            throw new InvalidOperationException("Unexpected Boundary selection at " + expected[i].name);
    }
    for (short i = 0; i < d1Count; i++) manager.SetNetBlendCurveData(0, i, 0, 0, 1, true);
    for (short i = 0; i < guides.Length; i++) manager.SetNetBlendCurveData(1, i, 0, 0, 1, true);
    manager.SetNetBlendDirectionData(0, 32, 0, false, false);
    manager.SetNetBlendDirectionData(1, 32, 0, false, false);
    ctx.Log($"inserting the Boundary: {profiles.Length} sections, {guides.Length} guides and the tip point");
    featuresBefore = doc.GetFeatureCount();
    inserted = true;
    var returned = manager.InsertNetBlend2(1, (short)d1Count, (short)guides.Length, false, 0.0001,
        true, false, true, true, false, -1, -1, false, -1, false, false, -1, false, -1, false, false);
    doc.ClearSelection2(true);
    featuresAfter = doc.GetFeatureCount();
    boundary = returned as Feature ?? (featuresAfter == featuresBefore + 1 ? Last() : null);
    if (boundary is not null && boundary.GetTypeName2() == "NetBlend") boundary.Name = boundaryName;
    else boundary = null;
} } catch (IOException failure) when (inserted) { rebuildError = failure.Message; }

int? error = null;
bool warning = false;
if (boundary is not null) error = boundary.GetErrorCode2(out warning);
var solids = Items(part.GetBodies2((int)swBodyType_e.swSolidBody, false)).OfType<Body2>().ToArray();
var sheets = Items(part.GetBodies2((int)swBodyType_e.swSheetBody, false));
var bodies = solids.Select(body => {
    double[] Extreme(double x, double y, double z) =>
        body.GetExtremePoint(x, y, z, out var a, out var b, out var c) ? new[] { a * 1000, b * 1000, c * 1000 } : Array.Empty<double>();
    return new {
        faces = Items(body.GetFaces()).Length, edges = body.GetEdgeCount(), vertices = body.GetVertexCount(),
        faults = (body.Check3 as FaultEntity)?.Count,
        volumeMm3 = body.GetMassProperties(1) is double[] mass ? mass[3] * 1e9 : (double?)null,
        lowXMm = Extreme(-1, 0, 0), highXMm = Extreme(1, 0, 0), lowYMm = Extreme(0, -1, 0), highYMm = Extreme(0, 1, 0),
        lowZMm = Extreme(0, 0, -1), highZMm = Extreme(0, 0, 1),
    };
}).ToArray();
double worst = 0, crestWorst = 0;
int overLimit = 0, crestRead = 0;
double[]? worstAt = null;
string? worstOf = null;
int read = 0;
if (solids.Length == 1) {
    var faces = Items(solids[0].GetFaces()).OfType<Face2>().ToArray();
    void Check(double[] at, string of) {
        var nearest = faces.Select(face => face.GetClosestPointOn(at[0], at[1], at[2]) as double[])
            .Where(found => found is { Length: >= 3 }).Select(found => Distance(found!, at)).DefaultIfEmpty(double.PositiveInfinity).Min() * 1000;
        read++;
        if (nearest > OnBodyMm) overLimit++;
        // the last 2 mm of height is no wider than 1.5 reaches
        double below = tip.Zip(at, (x, y) => x - y).Zip(up, (x, y) => x * y).Sum();
        if (Distance(at, tip) < 1.5 * reach && below < CrestHeight) { crestRead++; crestWorst = Math.Max(crestWorst, nearest); return; }
        if (nearest > worst) { worst = nearest; worstAt = at.Select(value => value * 1000).ToArray(); worstOf = of; }
    }
    double[][] Rows(string name) => File.ReadAllLines(Path.Combine(folder, files[name])).Where(line => line.Trim().Length > 0)
        .Select(line => line.Split('\t').Select(cell => double.Parse(cell.Replace("mm", ""), System.Globalization.CultureInfo.InvariantCulture) / 1000).ToArray()).ToArray();
    var used = joins.Where(join => profiles.Contains(join.name)).SelectMany(join => join.curves).ToArray();
    foreach (var name in used) {
        var rows = Rows(name);
        for (int i = 0; i < rows.Length; i += 12) Check(rows[i], name);
    }
    foreach (var name in guides) foreach (var row in Rows(name)) Check(row, name);
    using var list = System.Text.Json.JsonDocument.Parse(File.ReadAllText(Path.Combine(folder, "check-points.json")));
    foreach (var row in list.RootElement.GetProperty("points").EnumerateArray())
        Check(row.EnumerateArray().Select(value => value.GetDouble() / 1000).ToArray(), "check points");
}
int Planned(string count) => expectedBody.GetProperty(count).GetInt32();
// the planned solid with its skin faces cut across at n - 1 sections past the root: n = 1 is the plan itself
bool CutInto(int n) => bodies.Length == 1 && bodies[0].faces == (Planned("faces") - 1) * n + 1
    && bodies[0].edges == Planned("edges") * n && bodies[0].vertices == (Planned("vertices") - 1) * n + 1;
bool planned = CutInto(1), cutAtSections = !planned && CutInto(profiles.Length);
string shape = planned ? "as planned" : cutAtSections
    ? "cut at every section: airfoil_converter.tip.step_check must find the seams smooth in the STEP" : "neither";
ctx.SetResult(new {
    built = boundary is not null && rebuildError is null && error == 0 && !warning && solids.Length == 1 && sheets.Length == 0
        && bodies[0].faults == 0 && (planned || cutAtSections) && read > crestRead && worst <= OnBodyMm && double.IsFinite(crestWorst),
    rebuildError, shapeAsPlanned = planned, cutAtSections, shape, pointsRead = read, worstMm = double.IsFinite(worst) ? worst : -1, worstAt, worstOf, overLimit, crestRead, crestWorstMm = double.IsFinite(crestWorst) ? crestWorst : -1,
    revision = ctx.Sw.RevisionNumber(), document = doc.GetTitle(), feature = boundary?.Name, error, warning,
    profiles = profiles.Length, guides = guides.Length,
    tipGuide = vertexGuide, featuresAdded = featuresAfter - featuresBefore, sheets = sheets.Length, bodies,
});
