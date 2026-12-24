// Build one inner body of design/INNER-BODIES.md through SW-Agent, in a new isolated part.
// sw_run_snippet: effects edits-open-document, newDocument part, writeContract agent-v1, recoveryPolicy agent-managed.
// params: plan = Windows path of the bundle's boundary-plan.json (the .sldcrv files sit beside it); checks = path of a
// JSON list of [x, y, z] points in mm that should lie on the body, or "" (the section and guide points are always read).
// For narrowing a refusal down: first, last = profile numbers to use (1-based, inclusive; 0 = all), point = "no" to
// leave the tip point out of direction 1, skip = comma-separated guide names. The guides are NOT shortened: they still
// run on to the tip, so a narrowed run that builds clears its sections, but one that is refused proves nothing.
// A refusal, or a Boundary with a rebuild error, is returned and not thrown, so the part stays open for a look.
// built = one Boundary without error, one fault-free solid with the planned faces, edges and vertices (full runs), and
// every point read within 0.02 mm of it, leaving out the crest (the last 2 mm of height below the tip), which is
// reported apart: near the crest judge the wall on the exported STEP.
var doc = ctx.Document ?? throw new InvalidOperationException("A new isolated part is required.");
if (doc is not PartDoc part || !string.IsNullOrEmpty(doc.GetPathName()))
    throw new InvalidOperationException("The Boundary must be built in an untitled part.");

var planPath = ctx.Params.GetString("plan");
int firstProfile = int.Parse(ctx.Params.GetString("first"));
int lastProfile = int.Parse(ctx.Params.GetString("last"));
var pointWord = ctx.Params.GetString("point");
if (pointWord != "yes" && pointWord != "no") throw new InvalidOperationException("point must be yes or no.");
bool usePoint = pointWord == "yes";
var skip = new HashSet<string>(ctx.Params.GetString("skip").Split(',').Select(name => name.Trim()).Where(name => name.Length > 0));
var checksPath = ctx.Params.GetString("checks");
const double OnBodyMm = 0.02;
var folder = Path.GetDirectoryName(planPath)!;
using var specification = System.Text.Json.JsonDocument.Parse(File.ReadAllText(planPath));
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
var allProfiles = Curves("d1");
if (lastProfile == 0) lastProfile = allProfiles.Length;
if (firstProfile == 0) firstProfile = 1;
if (firstProfile < 1 || lastProfile > allProfiles.Length || firstProfile >= lastProfile)
    throw new InvalidOperationException($"Profiles {firstProfile} to {lastProfile} of {allProfiles.Length} is not a range.");
var unknown = skip.Except(Curves("d2")).ToArray();
if (unknown.Length > 0) throw new InvalidOperationException("No such guide: " + string.Join(", ", unknown));
bool whole = firstProfile == 1 && lastProfile == allProfiles.Length && usePoint && skip.Count == 0;
var profiles = allProfiles.Skip(firstProfile - 1).Take(lastProfile - firstProfile + 1).ToArray();
var guides = Curves("d2").Where(name => !skip.Contains(name)).ToArray();
var boundaryName = operation.GetProperty("name").GetString()!;
const string tipName = "inner_tip";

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
            throw new InvalidOperationException("Could not read curve " + name);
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
    if (usePoint) {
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
    int d1Count = profiles.Length + (usePoint ? 1 : 0);
    var expected = new List<(string name, int mark)>();
    for (int i = 0; i < profiles.Length; i++) {
        int mark = 1 + 8192 * (i + 1);
        if (!PickCurve(profiles[i], i != 0, mark)) throw new InvalidOperationException("Could not select " + profiles[i]);
        expected.Add((profiles[i], mark));
    }
    if (usePoint) {
        int mark = 1 + 8192 * d1Count;
        if (!point!.Select4(true, Mark(mark))) throw new InvalidOperationException("Could not select the tip point.");
        expected.Add((tipName, mark));
    }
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
    ctx.Log($"inserting the Boundary: {profiles.Length} sections, {guides.Length} guides, tip point {usePoint}");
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
        outboardMm = Extreme(-1, 0, 0), topMm = Extreme(0, 1, 0), rootMm = Extreme(1, 0, 0),
    };
}).ToArray();
double worst = 0, crestWorst = 0;
int overLimit = 0, crestRead = 0;
var crestHeight = 0.002;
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
        if (Distance(at, tip) < 0.012 && Math.Abs(tip[1] - at[1]) < crestHeight) { crestRead++; crestWorst = Math.Max(crestWorst, nearest); return; }
        if (nearest > worst) { worst = nearest; worstAt = at.Select(value => value * 1000).ToArray(); worstOf = of; }
    }
    double[][] Rows(string name) => File.ReadAllLines(Path.Combine(folder, files[name])).Where(line => line.Trim().Length > 0)
        .Select(line => line.Split('\t').Select(cell => double.Parse(cell.Replace("mm", ""), System.Globalization.CultureInfo.InvariantCulture) / 1000).ToArray()).ToArray();
    var used = joins.Where(join => profiles.Contains(join.name)).SelectMany(join => join.curves).ToArray();
    foreach (var name in used) {
        var rows = Rows(name);
        for (int i = 0; i < rows.Length; i += 12) Check(rows[i], name);
    }
    if (whole) foreach (var name in guides) foreach (var row in Rows(name)) Check(row, name);
    if (whole && checksPath.Length > 0) {
        using var list = System.Text.Json.JsonDocument.Parse(File.ReadAllText(checksPath));
        foreach (var row in list.RootElement.EnumerateArray())
            Check(row.EnumerateArray().Select(value => value.GetDouble() / 1000).ToArray(), "check points");
    }
}
bool shape = !whole || (bodies.Length == 1 && bodies[0].faces == expectedBody.GetProperty("faces").GetInt32()
    && bodies[0].edges == expectedBody.GetProperty("edges").GetInt32() && bodies[0].vertices == expectedBody.GetProperty("vertices").GetInt32());
ctx.SetResult(new {
    built = boundary is not null && rebuildError is null && error == 0 && !warning && solids.Length == 1 && sheets.Length == 0
        && bodies[0].faults == 0 && shape && read > crestRead && worst <= OnBodyMm && double.IsFinite(crestWorst),
    whole, rebuildError, shapeAsPlanned = whole ? shape : (bool?)null, pointsRead = read, checkPointsGiven = checksPath.Length > 0, worstMm = double.IsFinite(worst) ? worst : -1, worstAt, worstOf, overLimit, crestRead, crestWorstMm = double.IsFinite(crestWorst) ? crestWorst : -1,
    skipped = skip.ToArray(), firstProfile, lastProfile,
    revision = ctx.Sw.RevisionNumber(), document = doc.GetTitle(), feature = boundary?.Name, error, warning,
    profiles = profiles.Length, ofProfiles = allProfiles.Length, guides = guides.Length, usePoint,
    tipGuide = vertexGuide, featuresAdded = featuresAfter - featuresBefore, sheets = sheets.Length, bodies,
});
