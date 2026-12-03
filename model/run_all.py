"""Recompute all cases from settings.json and rebuild the app data (several hours; about 6 GB RAM)."""
import subprocess, sys, os, json
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here); py = [sys.executable, "-W", "ignore"]
S = json.load(open("settings.json")); FT = S["FULL_TYRE"]
def run(args, out):
    if os.path.exists(os.path.join("runs", out + ".npz")): print("skip", out); return
    print("run", out, flush=True); subprocess.call(py + ["tyre2.py"] + [str(a) for a in args])
for p in S["PRESSURES_BAR"]:
    for v in S["SPEEDS_KMH"]: run(["free", "runs", p, v, S["MAX_DEFLECTION_MM"], S["DEFLECTION_STEPS"]], "free_p%.1f_v%03d" % (p, v))
p = FT["pressure_bar"]; d = FT["deflection_mm"]
run(["brake", "runs", p, d, FT["brake_shift_mm"], FT["steps"]], "brake_p%.1f" % p)
run(["corner", "runs", p, d, FT["corner_shift_mm"], FT["steps"]], "corner_p%.1f" % p)
run(["cleat", "runs", p, d, FT["bump_range_mm"], FT["bump_positions"]], "cleat_p%.1f" % p)
subprocess.call(py + ["post2.py", "runs", "appdata", "*.npz"])
app = os.path.join("..", "app")
for f in os.listdir(app):
    if f.endswith(".json"): os.remove(os.path.join(app, f))
subprocess.call(py + ["build_app2.py", "appdata", app])
print("done - start the app with Start_Tyre_App.bat (Windows) or python serve.py")
