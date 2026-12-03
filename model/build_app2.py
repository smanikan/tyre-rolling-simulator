"""Copy the post-processed JSON results into the app folder and write config.js.
Run: python build_app2.py <appdata dir> <app dir>"""
import sys, os, json, glob, shutil
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import tyre2 as T
src, app = sys.argv[1:3]
def usable(f):                      # drop a free run that stopped below 2 kN (no loaded equilibrium)
    d = json.load(open(f)); return d["mode"] != "free" or d["states"][-1]["F"][2] > 2000
files = [f for f in glob.glob(os.path.join(src, "*.json")) if os.path.basename(f).startswith("geometry") or usable(f)]
for f in files: shutil.copy(f, app)
runs = sorted(os.path.basename(f)[:-5] for f in files if not os.path.basename(f).startswith("geometry"))
names = {"tread": "tread", "sidewall": "sidewall", "cap": "cap ply", "belt2": "belt 2", "belt1": "belt 1", "carcass": "carcass", "liner": "inner liner", "apex": "bead / apex"}
rows = []
for k, v in names.items():
    c = T.CORD.get(k); ang = "–" if not c else ((("±%.0f°" % abs(c[1])) if c[2] is not None else ("%.0f°" % c[1])) + " from circumferential")
    rows.append([v, T.MU[k], "%.0f" % c[0] if c else "–", ang, T.TAN_DELTA[k], "%.0f" % (T.RHO[k] * 1e12)])
open(os.path.join(app, "config.js"), "w").write("window.TYRE_RUNS = %s;\nwindow.TYRE_MATERIALS = %s;\nwindow.TYRE_TAND = %s;\n" % (json.dumps(runs), json.dumps(rows), json.dumps(T.TAN_DELTA)))
print("runs:", runs)
