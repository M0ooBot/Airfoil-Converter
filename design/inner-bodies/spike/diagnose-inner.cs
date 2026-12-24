// Find what SolidWorks refuses in an inner body: import one bundle once, then try several Boundaries in the same part.
// Run like build-inner.cs. params: plan = Windows path of boundary-plan.json; trials = JSON list of
// {"name", "first", "last" (1-based, inclusive), "point" (true/false), "keep" or "skip" (guide names)}.
// Guides are never shortened. A trial that builds clears its inputs; a refused one that leaves guides overhanging its
// sections does not convict them. Every Boundary made is measured and deleted again; nothing is saved.
var doc = ctx.Document ?? throw new InvalidOperationException("A new isolated part is required.");
if (doc is not PartDoc part || !string.IsNullOrEmpty(doc.GetPathName()))
    throw new InvalidOperationException("The trials need an untitled part.");
var planPath = ctx.Params.GetString("plan");
using var trialList = System.Text.Json.JsonDocument.Parse(ctx.Params.GetString("trials"));
var folder = Path.GetDirectoryName(planPath)!;
using var specification = System.Text.Json.JsonDocument.Parse(File.ReadAllText(planPath));
var plan = specification.RootElement;
if (plan.GetProperty("format").GetString() != "airfoil-converter-boundary-plan" || plan.GetProperty("version").GetInt32() != 1
    || plan.GetProperty("units").GetString() != "mm")
    throw new InvalidOperationException("Not a version 1 boundary plan in millimetres.");
if (plan.GetProperty("picks").EnumerateObject().Any())
    throw new InvalidOperationException("Single closed profiles need their pick points, which this script does not use.");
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
var allGuides = Curves("d2");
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

var results = new List<object>();
var clock = System.Diagnostics.Stopwatch.StartNew();
using (Kit.Batch(doc)) {
    doc.SetUnits((short)swLengthUnit_e.swMM, (short)swFractionDisplay_e.swDECIMAL, 0, 6, false);
    foreach (var name in imports) {
        doc.ClearSelection2(true);
        if (!doc.InsertCurveFile(Path.Combine(folder, files[name]))) throw new InvalidOperationException("Could not read curve " + name);
        Named(name);
    }
    foreach (var join in joins) {
        doc.ClearSelection2(true);
        for (int i = 0; i < join.curves.Length; i++)
            if (!PickCurve(join.curves[i], i != 0, 1)) throw new InvalidOperationException("Could not select " + join.curves[i]);
        if (!doc.InsertCompositeCurve()) throw new InvalidOperationException("Could not join " + join.name);
        Named(join.name);
    }
    doc.ClearSelection2(true);
    doc.SketchManager.Insert3DSketch(false);
    SketchPoint point;
    try {
        point = doc.SketchManager.CreatePoint(tip[0], tip[1], tip[2]) ?? throw new InvalidOperationException("No tip point.");
    } finally { doc.ClearSelection2(true); doc.SketchManager.Insert3DSketch(false); }
    var sketchFeature = Named(tipName);
    point = Items(((Sketch)sketchFeature.GetSpecificFeature2()).GetSketchPoints2()).OfType<SketchPoint>().Single();
    ctx.Log($"imported in {clock.Elapsed.TotalSeconds:0} s");

    foreach (var trial in trialList.RootElement.EnumerateArray()) {
        string label = trial.GetProperty("name").GetString()!;
        string[] List(string key) => trial.TryGetProperty(key, out var value)
            ? value.EnumerateArray().Select(item => item.GetString()!).ToArray() : Array.Empty<string>();
        var keep = List("keep");
        var skip = List("skip");
        var unknown = keep.Concat(skip).Except(allGuides).ToArray();
        if (unknown.Length > 0) throw new InvalidOperationException("No such guide: " + string.Join(", ", unknown));
        var guides = allGuides.Where(name => (keep.Length == 0 || keep.Contains(name)) && !skip.Contains(name)).ToArray();
        if (trial.TryGetProperty("noGuides", out var none) && none.GetBoolean()) guides = Array.Empty<string>();
        int first = trial.GetProperty("first").GetInt32(), last = trial.GetProperty("last").GetInt32();
        int step = trial.TryGetProperty("step", out var every) ? every.GetInt32() : 1;
        bool usePoint = trial.GetProperty("point").GetBoolean();
        var profiles = allProfiles.Where((_, i) => i + 1 >= first && i + 1 <= last && ((i + 1 - first) % step == 0 || i + 1 == last)).ToArray();
        int d1 = profiles.Length + (usePoint ? 1 : 0);
        doc.ClearSelection2(true);
        bool picked = true;
        for (int i = 0; i < profiles.Length; i++) picked &= PickCurve(profiles[i], i != 0, 1 + 8192 * (i + 1));
        if (usePoint) picked &= point.Select4(true, Mark(1 + 8192 * d1));
        for (int i = 0; i < guides.Length; i++) picked &= PickCurve(guides[i], true, 2 + 8192 * (i + 1));
        if (!picked || selection.GetSelectedObjectCount2(-1) != d1 + guides.Length)
            throw new InvalidOperationException("Incomplete selection in trial " + label);
        for (short i = 0; i < d1; i++) manager.SetNetBlendCurveData(0, i, 0, 0, 1, true);
        for (short i = 0; i < guides.Length; i++) manager.SetNetBlendCurveData(1, i, 0, 0, 1, true);
        manager.SetNetBlendDirectionData(0, 32, 0, false, false);
        if (guides.Length > 0) manager.SetNetBlendDirectionData(1, 32, 0, false, false);
        int before = doc.GetFeatureCount();
        clock.Restart();
        var returned = manager.InsertNetBlend2(1, (short)d1, (short)guides.Length, false, 0.0001,
            true, false, true, true, false, -1, -1, false, -1, false, false, -1, false, -1, false, false);
        double seconds = clock.Elapsed.TotalSeconds;
        doc.ClearSelection2(true);
        var made = returned as Feature ?? (doc.GetFeatureCount() > before ? Last() : null);
        if (made is null) {
            results.Add(new { label, made = false, seconds, profiles = profiles.Length, guides = guides.Length });
        } else {
            int error = made.GetErrorCode2(out var warning);
            var bodies = Items(part.GetBodies2((int)swBodyType_e.swSolidBody, false)).OfType<Body2>()
                .Select(body => new { faces = Items(body.GetFaces()).Length, faults = (body.Check3 as FaultEntity)?.Count }).ToArray();
            results.Add(new { label, made = true, seconds, profiles = profiles.Length, guides = guides.Length,
                type = made.GetTypeName2(), error, warning, bodies });
            made.Select2(false, 0);
            if (!doc.Extension.DeleteSelection2(0) || doc.GetFeatureCount() != before)
                throw new InvalidOperationException("Could not delete the Boundary of trial " + label);
        }
        ctx.Log(label);
    }
}
ctx.SetResult(new { document = doc.GetTitle(), sections = allProfiles.Length, results });
