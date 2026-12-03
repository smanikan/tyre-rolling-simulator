"""Quasi-static FElupe model of a generic 205/55 R16 passenger tyre with a rib tread (four circumferential grooves).

Scenarios
  free   : quarter model (symmetric about y = 0 and x = 0), inflation, speed (centrifugal load), wheel load on a frictionless road
  brake  : full tyre, inflation, wheel load, then the road is moved along the rolling direction with the tread stuck (mu = 1):
           the state under a brake (or drive) torque at low slip, rim held
  corner : full tyre, as brake but the road is moved sideways: lateral force at low slip angle (lateral stiffness state)
  cleat  : full tyre, wheel load on a frictionless road, then a rigid 10 mm high cylindrical cleat passes through the footprint
           at fixed axle height, one static state per cleat position (slow rolling over the bump)

Units: mm, N, MPa, tonne/mm^3, s. Axle along y; theta = 0 at the bottom. All tyre data are ASSUMED generic values.

Run: python3 tyre2.py free   <out> <p_bar> <v_kmh> <dmax_mm> <nsteps>
     python3 tyre2.py brake  <out> <p_bar> <d_load_mm> <x_max_mm> <nsteps>
     python3 tyre2.py corner <out> <p_bar> <d_load_mm> <y_max_mm> <nsteps>
     python3 tyre2.py cleat  <out> <p_bar> <d_load_mm> <x_range_mm> <npos>
"""
import sys, os, time, json
import numpy as np
import felupe as fem
import felupe.constitution.tensortrax as mat
import tensortrax.math as tm
from scipy.interpolate import CubicSpline

# ------------------------------------------------------------------ geometry (assumed)
CARCASS_PTS = np.array([[0.0, 302.5], [25.0, 302.2], [50.0, 301.0], [68.0, 298.5], [82.0, 292.0], [92.0, 281.0],
                        [97.5, 266.0], [99.0, 252.0], [97.0, 238.0], [91.5, 226.0], [84.0, 216.0], [78.0, 209.0]])
BELT_EDGE = (72.0, 76.0); CAP_EDGE = 78.0; TREAD_EDGE = 80.0
GROOVES = [(14.0, 24.0), (44.0, 54.0)]          # |y| bands of the circumferential grooves (mm), depth = two outer layers
NS = 46
NS_FULL = 30                                    # meridional divisions of the full-tyre mesh (memory)
NLAYER = 8
LAYER_NAMES = ["liner", "carcass", "belt1", "belt2", "cap", "undertread", "tread_a", "tread_b"]

def layer_thicknesses(y, s_frac):
    crown = 1.0 / (1.0 + np.exp((y - TREAD_EDGE) / 3.0)); bead = 1.0 / (1.0 + np.exp(-(s_frac - 0.86) / 0.03))
    z = 0 * y
    return [1.5 + z, 1.0 + z, 1.0 + z, 1.0 + z, 0.8 + z, 1.5 + 0.5 * crown + 4.0 * bead, 0.5 + 3.5 * crown + 2.5 * bead, 0.5 + 4.0 * crown + 2.5 * bead]

# ------------------------------------------------------------------ materials (assumed)
MU = {"liner": 0.6, "carcass": 1.0, "belt1": 1.2, "belt2": 1.2, "cap": 1.0, "tread": 1.3, "sidewall": 0.7, "apex": 8.0}
TAN_DELTA = {"liner": 0.12, "carcass": 0.08, "belt1": 0.08, "belt2": 0.08, "cap": 0.08, "tread": 0.20, "sidewall": 0.10, "apex": 0.08}
RHO = {"liner": 1.2e-9, "carcass": 1.3e-9, "belt1": 3.0e-9, "belt2": 3.0e-9, "cap": 1.2e-9, "tread": 1.15e-9, "sidewall": 1.12e-9, "apex": 1.3e-9}
CORD = {"carcass": (1500.0, 90.0, None), "belt1": (20000.0, 23.0, -23.0), "belt2": (20000.0, -23.0, 23.0), "cap": (900.0, 0.0, None)}
BULK = 1000.0; MULT = 200.0; MU_ROAD = 1.0; CLEAT_R = 25.0; CLEAT_H = 10.0          # bump: cylinder of radius 25 mm standing 10 mm out of the road
NSV = 20
# optional overrides from settings.json next to this file (materials, grooves, friction, bump)
_sf = os.path.join(os.path.dirname(os.path.abspath(__file__)), "settings.json")
if os.path.exists(_sf):
    _s = json.load(open(_sf))
    for _k in ("MU", "TAN_DELTA", "RHO"): globals()[_k].update(_s.get(_k, {}))
    CORD.update({k: tuple(v) for k, v in _s.get("CORD", {}).items()})
    GROOVES = [tuple(g) for g in _s.get("GROOVES", GROOVES)]
    MU_ROAD = _s.get("MU_ROAD", MU_ROAD); CLEAT_R = _s.get("BUMP_RADIUS", CLEAT_R); CLEAT_H = _s.get("BUMP_HEIGHT", CLEAT_H)

def section(full=False):
    p = CARCASS_PTS; seg = np.hypot(*np.diff(p, axis=0).T); s = np.r_[0, np.cumsum(seg)]
    cy = CubicSpline(s, p[:, 0], bc_type=((1, 1.0), "not-a-knot")); cr = CubicSpline(s, p[:, 1], bc_type=((1, 0.0), "not-a-knot"))
    si = np.linspace(0, s[-1], NS + 1); y, r = cy(si), cr(si); dy, dr = cy(si, 1), cr(si, 1); tl = np.hypot(dy, dr); ty, tr = dy / tl, dr / tl
    ny, nr = tr, -ty
    if nr[0] < 0: ny, nr = -ny, -nr
    T = np.array(layer_thicknesses(y, si / si[-1])); off = np.vstack([np.zeros(NS + 1), np.cumsum(T, axis=0)]) - (T[0] + T[1] / 2)
    pts = np.zeros((NLAYER + 1, NS + 1, 2))
    for k in range(NLAYER + 1): pts[k, :, 0] = y + off[k] * ny; pts[k, :, 1] = r + off[k] * nr
    pts[:, 0, 0] = 0.0
    # nodes of the right half: (interface k, station i)
    P = [pts[k, i] for k in range(NLAYER + 1) for i in range(NS + 1)]; K = [k for k in range(NLAYER + 1) for i in range(NS + 1)]; I = [i for k in range(NLAYER + 1) for i in range(NS + 1)]
    idR = np.arange(len(P)).reshape(NLAYER + 1, NS + 1); side = [1] * len(P)
    halves = [(idR, 1)]
    if full:
        idL = idR.copy(); n0 = len(P)
        for k in range(NLAYER + 1):
            for i in range(1, NS + 1):
                idL[k, i] = len(P); P.append(pts[k, i] * [-1, 1]); K.append(k); I.append(i); side.append(-1)
        halves.append((idL, -1))
    P = np.array(P); K = np.array(K); I = np.array(I); side = np.array(side)
    cells, lay, sc, yc, tmy, tmr = [], [], [], [], [], []
    tcy = 0.5 * (ty[:-1] + ty[1:]); tcr = 0.5 * (tr[:-1] + tr[1:])
    for idx, sg in halves:
        for k in range(NLAYER):
            for i in range(NS):
                q = [idx[k, i], idx[k, i + 1], idx[k + 1, i + 1], idx[k + 1, i]]
                if sg < 0: q = [q[1], q[0], q[3], q[2]]
                ycen = P[q][:, 0].mean()
                if k >= 6 and any(a <= abs(ycen) <= b for a, b in GROOVES): continue       # groove
                cells.append(q); lay.append(k); sc.append(i); yc.append(ycen)
                tmy.append(tcy[i]); tmr.append(sg * tcr[i])          # meridional direction of increasing y (belt angles consistent across the centre)
    cells = np.array(cells); used = np.unique(cells); remap = -np.ones(len(P), int); remap[used] = np.arange(len(used))
    meta = dict(layer=np.array(lay), s_index=np.array(sc), y_center=np.array(yc), t_y=np.array(tmy), t_r=np.array(tmr), s_total=si[-1],
                s_mid=0.5 * (si[:-1] + si[1:])[np.array(sc)], node_k=K[used], node_i=I[used], node_side=side[used])
    return P[used], remap[cells], meta

def angles(full=False):
    if not full:
        return np.radians(np.r_[np.arange(0, 24, 1.0), np.arange(24, 48, 2.0), np.arange(48, 180.1, 6.0)])
    h = np.r_[np.arange(0, 30, 2.0), np.arange(30, 60, 5.0), np.arange(60, 180.1, 15.0)]
    return np.radians(np.r_[-h[::-1], h[1:]])

def build_mesh(full=False):
    P, C2, meta = section(full); th = angles(full); n2 = len(P); nt = len(th)
    X = np.zeros((nt, n2, 3))
    for j, t in enumerate(th): X[j, :, 0] = P[:, 1] * np.sin(t); X[j, :, 1] = P[:, 0]; X[j, :, 2] = -P[:, 1] * np.cos(t)
    cells = np.array([[j * n2 + q[0], j * n2 + q[1], j * n2 + q[2], j * n2 + q[3], (j + 1) * n2 + q[0], (j + 1) * n2 + q[1], (j + 1) * n2 + q[2], (j + 1) * n2 + q[3]]
                      for j in range(nt - 1) for q in C2])
    if full:                                                   # close the ring: the +180 deg station is the -180 deg one
        last = cells >= (nt - 1) * n2; cells[last] -= (nt - 1) * n2
    mesh = fem.Mesh(X.reshape(-1, 3), cells, "hexahedron")
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore"); reg = fem.RegionHexahedron(mesh)
    neg = (reg.dV < 0).any(axis=0)
    if neg.any():
        c = mesh.cells.copy(); c[neg] = c[neg][:, [0, 3, 2, 1, 4, 7, 6, 5]]; mesh = fem.Mesh(mesh.points, c, "hexahedron")
    tc = 0.5 * (th[:-1] + th[1:]); nc2 = len(C2)
    m3 = {k: np.tile(v, nt - 1) for k, v in meta.items() if isinstance(v, np.ndarray) and len(v) == nc2}
    m3.update(theta=np.repeat(tc, nc2), s_total=meta["s_total"], n2=n2, nt=nt, ncell2=nc2, theta_nodes=th,
              node_k=np.tile(meta["node_k"], nt), node_i=np.tile(meta["node_i"], nt), node_side=np.tile(meta["node_side"], nt),
              section_points=P, section_cells=C2, section_meta=meta)
    return mesh, m3

def assign(m3):
    lay = m3["layer"]; y = np.abs(m3["y_center"]); sf = m3["s_mid"] / m3["s_total"]; out = np.empty(len(lay), dtype=object)
    for i, (L, yy, s_) in enumerate(zip(lay, y, sf)):
        if L == 0: n = "liner"
        elif L == 1: n = "carcass"
        elif L == 2: n = "belt1" if yy < BELT_EDGE[1] else "sidewall"
        elif L == 3: n = "belt2" if yy < BELT_EDGE[0] else "sidewall"
        elif L == 4: n = "cap" if yy < CAP_EDGE else "sidewall"
        else: n = "tread" if yy < TREAD_EDGE + 4 else ("apex" if s_ > 0.86 else "sidewall")
        out[i] = n
    return out

def frames(m3):
    th = m3["theta"]; ec = np.stack([np.cos(th), 0 * th, np.sin(th)])
    em = np.stack([m3["t_r"] * np.sin(th), m3["t_y"], -m3["t_r"] * np.cos(th)]); em = em / np.linalg.norm(em, axis=0)
    en = np.cross(ec.T, em.T).T
    return ec, em, en

def fibre_tensors(m3, names):
    ec, em, en = frames(m3); nc = len(names); A1 = np.zeros((3, 3, nc)); A2 = np.zeros((3, 3, nc)); k = np.zeros(nc)
    for name, (kk, a1, a2) in CORD.items():
        sel = names == name
        if not sel.any(): continue
        k[sel] = kk
        for A, a in ((A1, a1), (A2, a2)):
            if a is None: continue
            v = np.cos(np.radians(a)) * ec[:, sel] + np.sin(np.radians(a)) * em[:, sel]; A[:, :, sel] = np.einsum("ic,jc->ijc", v, v)
    return A1, A2, k

def strain_energy(C, statevars):
    mu, k = statevars[0], statevars[1]
    A1 = statevars[2:11].reshape(3, 3, *statevars.shape[1:]); A2 = statevars[11:20].reshape(3, 3, *statevars.shape[1:])
    J23 = tm.linalg.det(C) ** (-1 / 3); I4a = tm.trace(C @ A1); I4b = tm.trace(C @ A2)
    return [mu / 2 * (J23 * tm.trace(C) - 3) + k / 8 * ((I4a - 1) ** 2 + (I4b - 1) ** 2), statevars]

class Centrifugal(fem.SolidBodyForce):
    """centrifugal body force rho omega^2 (x, 0, z) in the frame rotating with the wheel (reference positions)"""
    def __init__(self, field, rho_cells, Xq):
        super().__init__(field, values=[0.0, 0.0, 0.0], scale=1.0)
        self.omega = 0.0; r = Xq.copy(); r[1] = 0.0; self.base = r * rho_cells[None, None, :]
    def _vector(self, field=None, parallel=False):
        if field is not None: self.field = field
        f = self.field.copy(); f.fields = f.fields[0:1]
        self.results.force = self._form(fun=[self.omega ** 2 * self.base], v=f, dV=self.field.region.dV, grad_v=[False]).assemble(parallel=parallel)
        return self.results.force

def _solver():
    try:
        from pypardiso import spsolve; return spsolve
    except Exception:
        from scipy.sparse.linalg import spsolve; return spsolve

def _solve(items, bcs):
    fem.Job(steps=[fem.Step(items=items, boundaries=bcs)]).evaluate(solver=_solver(), tol=1e-6, verbose=0)

def _force(contact, field, point):
    v = contact.assemble.vector(field); f = np.asarray(v.toarray() if hasattr(v, "toarray") else v).ravel().reshape(-1, 3); return f[point]

def setup(full, p_bar):
    mesh, m3 = build_mesh(full); names = assign(m3); A1, A2, k = fibre_tensors(m3, names)
    R_out = float(np.max(np.hypot(mesh.points[:, 0], mesh.points[:, 2]))); GAP = 25.0
    extra = [[0.0, 0.0, -R_out - GAP], [0.0, 0.0, -R_out - GAP - 50.0]]              # road reference point, cleat axis point
    mesh.update(points=np.vstack([mesh.points, extra])); road_pt, cleat_pt = mesh.npoints - 2, mesh.npoints - 1
    region = fem.RegionHexahedron(mesh); u = fem.Field(region, dim=3); field = fem.FieldContainer([u])
    solid = fem.SolidBodyNearlyIncompressible(mat.Hyperelastic(strain_energy, nstatevars=NSV), field, bulk=BULK)
    sv = solid.results.statevars; sv[0] = np.array([MU[n] for n in names])[None, :]; sv[1] = k[None, :]
    sv[2:11] = A1.reshape(9, 1, -1); sv[11:20] = A2.reshape(9, 1, -1)
    X = mesh.points; nk = np.r_[m3["node_k"], -1, -1]; ni = np.r_[m3["node_i"], -1, -1]
    bnd = fem.RegionHexahedronBoundary(mesh, mask=nk == 0, ensure_3d=True)
    up = fem.FieldContainer([fem.Field(bnd, dim=3)]); up.link(field); pressure = fem.SolidBodyPressure(up, pressure=0.0)
    Xq = fem.Field(region, dim=3, values=X).interpolate()
    cf = Centrifugal(field, np.array([RHO[n] for n in names]), Xq)
    bcs = fem.BoundaryDict(); bcs["rim"] = fem.Boundary(u, mask=ni == NS)
    if full:                                                   # nodes of the +180 deg station are not used by any cell
        seam = np.zeros(mesh.npoints, bool); seam[(m3["nt"] - 1) * m3["n2"]:m3["nt"] * m3["n2"]] = True; bcs["seam"] = fem.Boundary(u, mask=seam)
    if not full:
        bcs["sym_y"] = fem.Boundary(u, mask=np.isclose(X[:, 1], 0.0) & (nk >= 0), skip=(1, 0, 1))
        bcs["sym_x"] = fem.Boundary(u, mask=np.isclose(X[:, 0], 0.0, atol=1e-9) & (nk >= 0), skip=(0, 1, 1))
    m_road = np.zeros(mesh.npoints, bool); m_road[road_pt] = True; m_cl = np.zeros(mesh.npoints, bool); m_cl[cleat_pt] = True
    for ax, nm in ((0, "road_x"), (1, "road_y"), (2, "road_z")):
        bcs[nm] = fem.Boundary(u, mask=m_road, skip=tuple(int(a != ax) for a in range(3)), value=0.0)
        bcs["cleat_" + "xyz"[ax]] = fem.Boundary(u, mask=m_cl, skip=tuple(int(a != ax) for a in range(3)), value=0.0)
    ang = np.abs(np.arctan2(X[:, 0], -X[:, 2])); cand = np.where((nk >= 6) & (ang < np.radians(50)))[0]
    return dict(mesh=mesh, m3=m3, names=names, R_out=R_out, GAP=GAP, road_pt=road_pt, cleat_pt=cleat_pt, u=u, field=field, solid=solid,
                pressure=pressure, cf=cf, bcs=bcs, cand=cand, X=X, nk=nk, p_bar=p_bar, full=full)

def inflate_spin_load(S, v_kmh, d_list, friction, log, keep=True):
    """inflation, speed (centrifugal), then the road raised by each deflection of d_list; returns the states"""
    u, bcs, X = S["u"], S["bcs"], S["X"]
    road = fem.ContactRigidPlane(S["field"], points=S["cand"], centerpoint=S["road_pt"], normal=[0, 0, 1.0], friction=friction, multiplier=MULT, multiplier_tangential=MULT)  # stick stiffness 200 N/mm per node
    items = [S["solid"], S["pressure"], S["cf"], road]; S["road"] = road; S["items"] = items
    for pv in np.linspace(0, S["p_bar"] * 0.1, 4)[1:]: S["pressure"].update(pv); _solve(items, bcs)
    R_eff0 = 0.31e3
    for vv in np.linspace(0, v_kmh, 9)[1:] if v_kmh > 0 else []:
        S["cf"].omega = (vv / 3.6 * 1e3) / R_eff0; _solve(items, bcs)
    xi = X + u.values; outer = S["cand"]; r_inf = float(np.max(np.hypot(xi[outer, 0], xi[outer, 2])))
    S["R_inflated"] = r_inf; touch = (S["R_out"] + S["GAP"]) - r_inf; S["touch"] = touch
    states, done = [], []
    for d in d_list:
        prev = u.values.copy(); d0 = done[-1] if done else 0.0
        try:
            bcs["road_z"].update(touch + d); _solve(items, bcs)
        except Exception:
            try:
                u.values[:] = prev
                for dd in np.linspace(d0, d, 5)[1:]: bcs["road_z"].update(touch + dd); _solve(items, bcs)
            except Exception:
                u.values[:] = prev; log("stopped: no convergence at d = %.1f mm" % d); break
        done.append(d); F = _force(road, S["field"], S["road_pt"])
        st = dict(d=float(d), F=F.tolist()); states.append((st, u.values[:-2].astype(np.float32).copy() if keep else None)); log("d %5.1f mm  F %s" % (d, np.round(F, 0)))
    return states

def mirror_states(S, states):
    """bump states at x < 0 plus their mirror images at x > 0 (x -> -x): station a <-> nt-1-a, u_x -> -u_x"""
    n2, nt = S["m3"]["n2"], S["m3"]["nt"]; out = list(states)
    flip = lambda f: [-f[0], f[1], f[2]]
    for st, U in reversed(states):
        V = U.reshape(nt, n2, 3).copy(); V[-1] = V[0]; V = V[::-1].copy(); V[..., 0] *= -1
        out.append((dict(st, x=-st["x"], F=flip(st["F"]), Fc=flip(st["Fc"]), mirrored=True), V.reshape(-1, 3)))
    return out

def save(out, tag, S, states, extra):
    os.makedirs(out, exist_ok=True); m3 = S["m3"]; ec, em, en = frames(m3)
    U = np.array([s[1] for s in states])
    if S.get("full"):                                          # copy the -180 deg station to the unused +180 deg station
        n2, nt = m3["n2"], m3["nt"]; U[:, (nt - 1) * n2:nt * n2] = U[:, 0:n2]
    np.savez_compressed(os.path.join(out, tag + ".npz"), U=U, X=S["X"][:-2], cells=S["mesh"].cells,
                        info=json.dumps([s[0] for s in states]), names=S["names"].astype(str), theta=m3["theta"], layer=m3["layer"], s_index=m3["s_index"],
                        y_center=m3["y_center"], s_mid=m3["s_mid"], ec=ec, em=em, en=en, node_k=m3["node_k"], node_i=m3["node_i"], node_side=m3["node_side"],
                        theta_nodes=m3["theta_nodes"], n2=m3["n2"], nt=m3["nt"], ncell2=m3["ncell2"], R_out=S["R_out"], R_inflated=S["R_inflated"],
                        section_points=m3["section_points"], section_cells=m3["section_cells"], extra=json.dumps(extra))

def main():
    global NS
    mode, out = sys.argv[1], sys.argv[2]; p = float(sys.argv[3]); t0 = time.time()
    log = lambda s: print("[%s p%.1f %5.0f s] %s" % (mode, p, time.time() - t0, s), flush=True)
    if mode == "free":
        v, dmax, n = float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6])
        S = setup(False, p); states = inflate_spin_load(S, v, np.linspace(0, dmax, n + 1), 0.0, log)
        states = [(dict(st, F=[4 * f for f in st["F"]]), U) for st, U in states]       # quarter model -> full tyre
        save(out, "free_p%.1f_v%03d" % (p, v), S, states, dict(mode="free", p=p, v=v, R_inflated=S["R_inflated"]))
        return
    d_load = float(sys.argv[4]); amax = float(sys.argv[5]); n = int(sys.argv[6])
    NS = NS_FULL; S = setup(True, p)
    fr = MU_ROAD if mode in ("brake", "corner") else 0.0
    st0 = inflate_spin_load(S, 0.0, np.linspace(0, d_load, 7), fr, log, keep=False)
    u, bcs, items = S["u"], S["bcs"], S["items"]; states = []
    if mode in ("brake", "corner"):
        comp = "road_x" if mode == "brake" else "road_y"
        for a in np.linspace(0, amax, n + 1):
            try:
                bcs[comp].update(a); _solve(items, bcs)
            except Exception:
                log("stopped: no convergence at %.2f mm" % a); break
            F = _force(S["road"], S["field"], S["road_pt"]); states.append((dict(shift=float(a), F=F.tolist()), u.values[:-2].astype(np.float32).copy()))
            log("%s %.2f mm  F %s" % (comp, a, np.round(F, 0)))
    else:
        zc = -(S["R_out"] + S["GAP"]) + S["touch"] + d_load                              # road surface height (z)
        z_low = zc - (-(S["R_out"] + S["GAP"] + 50.0)) - CLEAT_R    # top of the cleat level with the road: no contact
        xs = np.linspace(-amax, 0, n + 1)[:-1]                        # x < 0 only; x > 0 by mirror symmetry (frictionless, symmetric tyre)
        cleat = fem.ContactRigidCylinder(S["field"], points=S["cand"], centerpoint=S["cleat_pt"], radius=CLEAT_R, axis=[0, 1.0, 0], friction=0.0, multiplier=MULT)
        items2 = items + [cleat]
        bcs["cleat_x"].update(xs[0]); bcs["cleat_z"].update(z_low); _solve(items2, bcs); base = u.values.copy()
        for xc in xs:                                                 # each position: start from the loaded tyre, raise the cleat out of the road
            u.values[:] = base; bcs["cleat_z"].update(z_low); bcs["cleat_x"].update(xc); ok = True
            for h in np.linspace(z_low, z_low + CLEAT_H, 5)[1:]:
                prev = u.values.copy()
                try:
                    bcs["cleat_z"].update(h); _solve(items2, bcs)
                except Exception:
                    try:
                        u.values[:] = prev
                        for hq in np.linspace(h - CLEAT_H / 4, h, 5)[1:]: bcs["cleat_z"].update(hq); _solve(items2, bcs)
                    except Exception:
                        ok = False; break
            if not ok: log("cleat at x = %.0f: no convergence, skipped" % xc); continue
            F = _force(S["road"], S["field"], S["road_pt"]); Fc = _force(cleat, S["field"], S["cleat_pt"])
            states.append((dict(x=float(xc), F=F.tolist(), Fc=Fc.tolist()), u.values[:-2].astype(np.float32).copy())); log("cleat x %6.1f  F_road %s  F_cleat %s" % (xc, np.round(F, 0), np.round(Fc, 0)))
            save(out, "%s_p%.1f" % (mode, p), S, mirror_states(S, states), dict(mode=mode, p=p, d_load=d_load, loaded=st0[-1][0] if st0 else None, R_inflated=S["R_inflated"]))
            import gc; gc.collect()
        return
    save(out, "%s_p%.1f" % (mode, p), S, states, dict(mode=mode, p=p, d_load=d_load, loaded=st0[-1][0] if st0 else None, R_inflated=S["R_inflated"]))

if __name__ == "__main__":
    main()
