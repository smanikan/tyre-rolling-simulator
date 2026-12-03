"""Post-processing of tyre2 results into the app's data files (one JSON file per run), with rolling loss and heat-up.

Run: python3 post2.py <runs dir> <out dir>
"""
import sys, os, glob, json, base64
import numpy as np
import felupe as fem
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tyre2 as T

SCALE_E = 1e5      # strain stored as int16 in units of 1e-5
SCALE_U = 100.0    # displacement stored as int16 in units of 0.01 mm
K_TH = 0.25e-3     # thermal conductivity of rubber, W/(mm K)   (assumed)
T_AMB = 25.0
def h_out(v):      # outer convection, W/(mm^2 K), v in m/s   (assumed)
    return (10.0 + 2.5 * v) * 1e-6
def h_in(v):
    return 0.4 * h_out(v)
H_RIM = 50e-6

b64 = lambda a: base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()

def cell_F(X, cells, U):
    mesh = fem.Mesh(X, cells, "hexahedron"); region = fem.RegionHexahedron(mesh, quadrature=fem.GaussLegendre(order=0, dim=3))
    return fem.Field(region, dim=3, values=U).extract(grad=True, add_identity=True)[:, :, 0, :]

def thermal(sec_pts, sec_cells, meta, q, v, top_edges, inner_edges, bead_edges):
    """steady axisymmetric conduction on the half section: div(k grad T) + q = 0, convection on the surfaces (bilinear quads)"""
    P = sec_pts; n = len(P); Kg = np.zeros((n, n)); f = np.zeros(n)
    g = np.array([-1, 1]) / np.sqrt(3)
    for c, qc in zip(sec_cells, q):
        xy = P[c]                                                    # (4, 2): y, r
        for a in g:
            for b in g:
                N = 0.25 * np.array([(1 - a) * (1 - b), (1 + a) * (1 - b), (1 + a) * (1 + b), (1 - a) * (1 + b)])
                dN = 0.25 * np.array([[-(1 - b), -(1 - a)], [(1 - b), -(1 + a)], [(1 + b), (1 + a)], [-(1 + b), (1 - a)]])
                J = dN.T @ xy; dJ = np.linalg.det(J); B = np.linalg.solve(J, dN.T); r = N @ xy[:, 1]; w = abs(dJ) * r
                Kg[np.ix_(c, c)] += K_TH * (B.T @ B) * w; f[c] += N * qc * w
    for edges, h in ((top_edges, h_out(v)), (inner_edges, h_in(v)), (bead_edges, H_RIM)):
        for i, j in edges:
            L = np.linalg.norm(P[i] - P[j]); r = 0.5 * (P[i, 1] + P[j, 1])
            M = h * L * r * np.array([[2, 1], [1, 2]]) / 6
            Kg[np.ix_([i, j], [i, j])] += M; f[[i, j]] += h * T_AMB * L * r / 2
    Tn = np.linalg.solve(Kg, f)
    return Tn, Tn[sec_cells].mean(axis=1)

def thermal_parts(P, cells, top_edges, inner_edges, bead_edges):
    """pieces of the axisymmetric heat problem for the in-app solver: conduction triplets (k = 1), surface edges with
    their weights L*r, and the nodal weights of each cell (int N r dA), used for the heat source and the heat capacity"""
    g = np.array([-1, 1]) / np.sqrt(3); trip = {}; cw = []
    for c in cells:
        xy = P[c]; Ke = np.zeros((4, 4)); w4 = np.zeros(4)
        for a in g:
            for b in g:
                N = 0.25 * np.array([(1 - a) * (1 - b), (1 + a) * (1 - b), (1 + a) * (1 + b), (1 - a) * (1 + b)])
                dN = 0.25 * np.array([[-(1 - b), -(1 - a)], [(1 - b), -(1 + a)], [(1 + b), (1 + a)], [-(1 + b), (1 - a)]])
                J = dN.T @ xy; B = np.linalg.solve(J, dN.T); w = abs(np.linalg.det(J)) * (N @ xy[:, 1]); Ke += (B.T @ B) * w; w4 += N * w
        for i in range(4):
            for j in range(4): trip[(int(c[i]), int(c[j]))] = trip.get((int(c[i]), int(c[j])), 0.0) + Ke[i, j]
        cw.append(np.round(w4, 4).tolist())
    ed = lambda E: [[int(i), int(j), round(float(np.linalg.norm(P[i] - P[j]) * 0.5 * (P[i, 1] + P[j, 1])), 3)] for i, j in E]
    return dict(n=len(P), cells=np.asarray(cells).tolist(), cw=cw, kc=[[i, j, round(v, 5)] for (i, j), v in trip.items() if i <= j],
                out=ed(top_edges), inn=ed(inner_edges), rim=ed(bead_edges))

def process(f, outdir):
    d = np.load(f, allow_pickle=True); info = json.loads(str(d["info"])); extra = json.loads(str(d["extra"])); mode = extra["mode"]
    X, cells, U = d["X"], d["cells"], d["U"]; names = d["names"]; nc2 = int(d["ncell2"]); nt = int(d["nt"]); n2 = int(d["n2"]); nst = nt - 1
    lay, sidx, yc = d["layer"][:nc2], d["s_index"][:nc2], d["y_center"][:nc2]; ec, em, en = d["ec"], d["em"], d["en"]
    nk, ni, nside = d["node_k"][:n2], d["node_i"][:n2], d["node_side"][:n2]; th_n = d["theta_nodes"]
    full = mode != "free"; NSl = T.NS_FULL if full else T.NS
    mu = np.array([T.MU[n] for n in names]); tand = np.array([T.TAN_DELTA[n] for n in names])
    reg = fem.RegionHexahedron(fem.Mesh(X, cells, "hexahedron")); vol = reg.dV.sum(axis=0)
    # ordering of the section columns (left half reversed, then right half) and the cells of the stored layers
    cols = sorted(set(zip(nside, ni)), key=lambda t: (t[0] * (t[1] if t[0] > 0 else -t[1])))          # node columns across the width
    cols = sorted(set(zip(nside, ni)), key=lambda t: t[0] * t[1] if t[0] > 0 else -t[1])
    def col_key(side, i): return i if side > 0 else -i
    cell_side = np.sign(yc + 1e-9 * (lay * 0 + 1)); cell_side[np.isclose(yc, 0)] = 1
    ckey = np.where(cell_side > 0, sidx, -sidx - 1)
    order_s = np.unique(ckey)                                                                 # cell columns across the width
    layers = {}
    for L in (0, 1, 2):
        sel = np.where(lay == L)[0]; layers[str(L)] = sel[np.argsort(ckey[sel])]
    # outer surface: topmost cell of each column
    top = []
    for kk in order_s:
        sel = np.where(ckey == kk)[0]; top.append(sel[np.argmax(lay[sel])])
    layers["surf"] = np.array(top)
    # surface nodes per node column (top node and inner node), ordered across the width
    ncol = sorted(set(zip(nside, ni)), key=lambda t: col_key(*t))
    top_nodes, in_nodes = [], []
    for sd, i in ncol:
        sel = np.where((nside == sd) & (ni == i))[0]
        if sd < 0 and i == 0: continue
        top_nodes.append(sel[np.argmax(nk[sel])]); in_nodes.append(sel[np.argmin(nk[sel])])
    top_nodes = np.array(top_nodes); in_nodes = np.array(in_nodes)
    # edges of the half section for the heat problem (free rolling only)
    sp, sc_ = d["section_points"], d["section_cells"]; smeta_names = names[:nc2]
    edges = {}
    for c in sc_:
        for a, b in ((0, 1), (1, 2), (2, 3), (3, 0)): e = tuple(sorted((c[a], c[b]))); edges[e] = edges.get(e, 0) + 1
    bnd = [e for e, cnt in edges.items() if cnt == 1]
    k2, i2 = nk[:len(sp)] if len(nk) >= len(sp) else nk, ni[:len(sp)]
    sk, si_ = d["node_k"][:len(sp)], d["node_i"][:len(sp)]
    inner_e = [e for e in bnd if sk[e[0]] == 0 and sk[e[1]] == 0]
    bead_e = [e for e in bnd if si_[e[0]] == NSl and si_[e[1]] == NSl]
    sym_e = [e for e in bnd if np.isclose(sp[e[0], 0], 0) and np.isclose(sp[e[1], 0], 0)]
    top_e = [e for e in bnd if e not in inner_e and e not in bead_e and e not in sym_e]
    states = []
    R_inf = float(d["R_inflated"])
    for j, st in enumerate(info):
        F = cell_F(X, cells, U[j].astype(float)); C = np.einsum("kic,kjc->ijc", F, F); E = 0.5 * (C - np.eye(3)[:, :, None])
        Q = np.stack([ec, em, en]); El = np.einsum("aic,ijc,bjc->abc", Q, E, Q)
        Rr = lambda a: a.reshape(nst, nc2)
        comps = {"cc": Rr(El[0, 0]), "mm": Rr(El[1, 1]), "cm": Rr(El[0, 1])}
        fields = {}
        for L, idx in layers.items():
            for cmp_, A in comps.items():
                fields[L + "_" + cmp_] = b64(np.clip(np.round(A[:, idx] * SCALE_E), -32767, 32767).astype("<i2"))
        x = X + U[j]
        # deformed surfaces (station nodes x columns)
        topI = top_nodes[None, :] + n2 * np.arange(nt)[:, None]; inI = in_nodes[None, :] + n2 * np.arange(nt)[:, None]
        su = lambda I: b64(np.clip(np.round(U[j][I] * SCALE_U), -32767, 32767).astype("<i2"))
        # road height and footprint
        d_ = st.get("d", extra.get("d_load", 0.0)); road_z = -R_inf + (d_ if mode == "free" else extra["d_load"])
        pen = np.clip(road_z - x[topI][:, :, 2], 0, None)
        # tributary area of the top nodes on the deformed surface (projected), quarter model: halves on symmetry planes
        xx, yy = x[topI][:, :, 0], x[topI][:, :, 1]
        dx = np.abs(np.gradient(xx, axis=0)); dy = np.abs(np.gradient(yy, axis=1)); area = dx * dy
        if not full: area[0] *= 0.5; area[:, 0] *= 0.5
        press = np.where(pen > 1e-4, T.MULT * pen / np.maximum(area, 1e-6), 0.0)
        A_c = float(np.sum(area[pen > 1e-4])) * (4 if not full else 1); Lc = float(np.ptp(xx[pen > 1e-4])) if (pen > 1e-4).any() else 0.0
        if not full and Lc > 0: Lc = 2 * float(xx[pen > 1e-4].max())
        Wc = float(np.ptp(yy[pen > 1e-4])) if (pen > 1e-4).any() else 0.0
        if not full and Wc > 0: Wc = 2 * float(yy[pen > 1e-4].max())
        rec = dict(st, A=round(A_c, 0), Lc=round(Lc, 1), Wc=round(Wc, 1), road_z=round(road_z, 3), f=fields, top=su(topI), inner=su(inI),
                   press=b64(np.round(press * 1e4).clip(0, 65535).astype("<u2")))
        if mode == "free":
            Ci = np.moveaxis(np.linalg.inv(np.moveaxis(C, -1, 0)), 0, -1); J = np.sqrt(np.linalg.det(np.moveaxis(C, -1, 0)))
            S = mu * J ** (-2 / 3) * (np.eye(3)[:, :, None] - np.einsum("iic->c", C) / 3 * Ci); Sl = np.einsum("aic,ijc,bjc->abc", Q, S, Q)
            Sr = Sl.reshape(3, 3, nst, nc2); Er = El.reshape(3, 3, nst, nc2)
            dens = np.pi * tand[:nc2] * np.einsum("ijc,ijc->c", Sr.max(axis=2) - Sr.min(axis=2), Er.max(axis=2) - Er.min(axis=2)) / 4    # mJ/mm^3 per rev
            loss = float(np.sum(dens * 2 * Rr(vol).sum(axis=0)) * 2)
            tn = T.angles(False)[:3]; t_ = top_nodes[0] + n2 * np.arange(3); R_eff = float(np.linalg.norm(x[t_[1]] - x[t_[0]]) / (tn[1] - tn[0]))
            v = extra["v"] / 3.6; rec.update(Re=round(R_eff, 2), loss=round(loss, 1))
            rec.update(q0=b64((dens / tand[:nc2]).astype("<f4")))                 # loss per revolution per unit loss factor, mJ/mm^3
        states.append(rec)
    out = dict(mode=mode, p=extra["p"], v=extra.get("v", 0.0), R_out=float(d["R_out"]), R_inf=R_inf, extra=extra, states=states)
    tag = os.path.basename(f).replace(".npz", "")
    json.dump(out, open(os.path.join(outdir, tag + ".json"), "w"), separators=(",", ":"))
    # geometry common to a mesh type: reference surface nodes, theta, layer columns, section outline
    geo = dict(theta_nodes=np.degrees(th_n).round(3).tolist(), top_ref=np.round(X[top_nodes[None, :] + n2 * np.arange(nt)[:, None]], 3).tolist(),
               inner_ref=np.round(X[in_nodes[None, :] + n2 * np.arange(nt)[:, None]], 3).tolist(),
               layers={L: dict(cells=idx.tolist(), y=np.round(yc[idx], 2).tolist(), material=[str(names[i]) for i in idx]) for L, idx in layers.items()},
               section=dict(quads=np.round(sp[sc_], 2).tolist(), material=[str(n) for n in smeta_names]), full=full,
               heat_cells=[int(k) for k in range(len(sc_))])
    if not full: geo["thermal"] = thermal_parts(sp, sc_, top_e, inner_e, bead_e)
    json.dump(geo, open(os.path.join(outdir, "geometry_%s.json" % ("full" if full else "quarter")), "w"), separators=(",", ":"))
    return tag, out

if __name__ == "__main__":
    runs, outdir = sys.argv[1], sys.argv[2]; os.makedirs(outdir, exist_ok=True)
    pat = sys.argv[3] if len(sys.argv) > 3 else "*.npz"
    for f in sorted(glob.glob(os.path.join(runs, pat))):
        tag, out = process(f, outdir)
        for s in out["states"]:
            print(tag, {k: s[k] for k in s if k in ("d", "shift", "x", "F", "Fc", "A", "Lc", "Wc", "Re", "loss", "Tmax")})
