#!/usr/bin/env python3
"""gchp_month4_results.py -- July 2019 GCHP benchmark, single-node rerun (Nov 2026).
Four runs, all 1 node x 12 ranks (NX=2, NY=6), all started 2019-07-01 from the same restart:
  stock     stock code
  control   FMA build of stock code (rounding control #1)
  control2  stock code, restart nudged by 1 ulp per SPC_ value (rounding control #2)
  hybrid    GPU hybrid (GC_BATCH_CHEM=3, 2 V100, FRAC 0.7)
Rule (as envelope.py): candidate X is OUTSIDE if d_X > 3 x d_ref and d_X >= 1e-6,
  d = global |run - stock| summed over all cells / global |stock|.
Parts: A) monthly-mean HISTORY files (11 collections), B) 30 daily checkpoints,
C) concentration test (top-10-cell share, worst cell) for every flagged var-day,
D) where the worst cells are on any isoprene-chain flagged day."""
import glob, os, numpy as np, netCDF4 as nc
B = "/shared/bench/gchp"
RUNS = ("stock", "control", "control2", "hybrid")
FN = lambda d: f"gcchem_internal_checkpoint.201907{d:02d}_0000z.nc4"
DAYS = list(range(2, 32))
ISO = {"ISOP", "LISOPOH", "IHOO1", "IHOO4", "IHN2", "IHN1", "IHN3", "IHN4", "IEPOXA", "IEPOXB", "IEPOXD",
       "RIPA", "RIPB", "RIPC", "RIPD", "HPALD1", "HPALD2", "ICHE", "IDC", "IDHPE", "ISOPNOO1", "ISOPNOO2",
       "IHPOO1", "IHPOO2", "IHPOO3", "IDN", "INPB", "INPD", "MVK", "MACR", "LISOPNO3"}
KEY = ["O3", "OH", "CO", "NO2", "HNO3", "NIT", "SO4", "CH4", "MTPO", "ISOP", "HMS"]

def gm(a, b):
    if np.array_equal(a, b): return 0.0
    den = np.abs(a).sum()
    return float(np.abs(a - b).sum() / den) if den > 0 else float(np.abs(a - b).max())

def outside(dx, dref): return dx > 3 * dref and dx >= 1e-6

def conc(a, x):
    """share of |x-a| in the 10 largest cells; largest relative diff among cells >= 1e-3 * max(stock)."""
    e = np.abs(x - a); s = e.sum()
    top = np.sort(e)[-10:].sum() / s if s > 0 else 0.0
    m = np.abs(a) > 1e-3 * np.abs(a).max() if np.abs(a).max() > 0 else np.zeros_like(a, bool)
    rel = float((e[m] / np.abs(a[m])).max()) if m.any() else 0.0
    return top, rel

def rd(ds, v):
    x = ds[v][:]
    x = np.ma.filled(x.astype(np.float64), 0.0) if np.ma.isMaskedArray(x) else np.asarray(x, np.float64)
    return x.ravel()

def summary(rat):
    r = np.array([x for x in rat if np.isfinite(x)])
    return f"median {np.median(r):.2f}  p90 {np.percentile(r,90):.2f}  max {r.max():.2f}" if len(r) else "n/a"

# ---------------------------------------------------------------- A) monthly means
print("########## A) MONTHLY-MEAN HISTORY FILES (OutputDir, 11 collections)")
print("Candidates vs stock; envelope from control (FMA), from control2 (1-ulp start), and from the larger of the two.")
tot = dict(n=0, ident=0, g_c1=[], g_c2=[], g_mx=[], c2_c1=[], r_c1=[], r_c2=[], r_mx=[], r_c2c1=[])
keyrows = {}
for f in sorted(glob.glob(f"{B}/stock/OutputDir/GEOSChem.*.nc4")):
    col = os.path.basename(f).split(".")[1]
    D = {r: nc.Dataset(f.replace("/stock/", f"/{r}/")) for r in RUNS}
    vs = [v for v in D["stock"].variables if D["stock"][v].ndim >= 3 and "time" in D["stock"][v].dimensions]
    o = dict(g_c1=[], g_c2=[], g_mx=[], c2_c1=[]); n = ident = 0
    for v in vs:
        a, c1, c2, g = (rd(D[r], v) for r in RUNS)
        d1, d2, dg = gm(a, c1), gm(a, c2), gm(a, g)
        n += 1
        if dg == 0.0: ident += 1; continue
        if outside(dg, d1): o["g_c1"].append(f"{v}({dg/d1 if d1 else np.inf:.1f})")
        if outside(dg, d2): o["g_c2"].append(f"{v}({dg/d2 if d2 else np.inf:.1f})")
        if outside(dg, max(d1, d2)): o["g_mx"].append(f"{v}({dg/max(d1,d2) if max(d1,d2) else np.inf:.1f})")
        if outside(d2, d1): o["c2_c1"].append(f"{v}({d2/d1 if d1 else np.inf:.1f})")
        if d1 > 1e-12: tot["r_c1"].append(dg / d1); tot["r_c2c1"].append(d2 / d1)
        if d2 > 1e-12: tot["r_c2"].append(dg / d2)
        if max(d1, d2) > 1e-12: tot["r_mx"].append(dg / max(d1, d2))
        if col == "SpeciesConc":
            sp = v.replace("SpeciesConcVV_", "")
            if sp in KEY:
                sa = a.sum()
                keyrows[sp] = tuple((x.sum() - sa) / sa * 100 for x in (g, c1, c2)) + (dg, d1, d2)
    for r in RUNS: D[r].close()
    tot["n"] += n; tot["ident"] += ident
    for k in ("g_c1", "g_c2", "g_mx", "c2_c1"): tot[k] += o[k]
    print(f"{col:22s} vars {n:4d}  identical {ident:4d}  hybrid outside: vs ctl {len(o['g_c1']):3d}  vs ctl2 {len(o['g_c2']):3d}"
          f"  vs max {len(o['g_mx']):3d}   | ctl2 outside vs ctl {len(o['c2_c1']):3d}", flush=True)
print(f"\nTOTAL vars {tot['n']}  identical {tot['ident']}")
print(f"  hybrid vs control  : outside {len(tot['g_c1'])}   ratio {summary(tot['r_c1'])}")
print(f"  hybrid vs control2 : outside {len(tot['g_c2'])}   ratio {summary(tot['r_c2'])}")
print(f"  hybrid vs max(ctl) : outside {len(tot['g_mx'])}   ratio {summary(tot['r_mx'])}")
print(f"  control2 vs control: outside {len(tot['c2_c1'])}   ratio {summary(tot['r_c2c1'])}  (rounding vs rounding)")
for k, lab in (("g_c1", "hybrid>3x ctl"), ("g_c2", "hybrid>3x ctl2"), ("g_mx", "hybrid>3x max"), ("c2_c1", "ctl2>3x ctl")):
    if tot[k]: print(f"  {lab}: {' '.join(tot[k][:40])}")
print(f"\n{'species':8s} {'hybrid %':>11s} {'control %':>11s} {'control2 %':>11s} {'|d| hyb':>9s} {'|d| ctl':>9s} {'|d| ctl2':>9s}   (monthly mean, global total change vs stock)")
for k in KEY:
    if k in keyrows:
        h, c1, c2, dg, d1, d2 = keyrows[k]
        print(f"{k:8s} {h:11.2e} {c1:11.2e} {c2:11.2e} {dg:9.2e} {d1:9.2e} {d2:9.2e}")

# ---------------------------------------------------------------- B) daily checkpoints
print("\n########## B) DAILY CHECKPOINTS (end of day, 00 UTC), 2-31 July")
print("cols: hybrid outside vs ctl | vs ctl2 | vs max(ctl,ctl2) | ctl2 outside vs ctl | ctl outside vs ctl2  ;  then the flagged names")
S0 = nc.Dataset(f"{B}/stock/Restarts/{FN(2)}")
names = [v for v in S0.variables if S0[v].ndim >= 2]
S0.close()
flags = []  # (day, var, who, ratio)
cnt = dict(g1=0, g2=0, gm=0, c21=0, c12=0)
for d in DAYS:
    D = {r: nc.Dataset(f"{B}/{r}/Restarts/{FN(d)}") for r in RUNS}
    o = dict(g1=[], g2=[], gm=[], c21=[], c12=[])
    for v in names:
        a, c1, c2, g = (rd(D[r], v) for r in RUNS)
        d1, d2, dg = gm(a, c1), gm(a, c2), gm(a, g)
        sv = v[4:] if v.startswith("SPC_") else v
        if outside(dg, d1): o["g1"].append(sv)
        if outside(dg, d2): o["g2"].append(sv)
        if outside(dg, max(d1, d2)):
            o["gm"].append(f"{sv}({dg/max(d1,d2) if max(d1,d2) else np.inf:.1f})"); flags.append((d, v, "hybrid", dg / max(d1, d2) if max(d1, d2) else np.inf))
        if outside(d2, d1):
            o["c21"].append(f"{sv}({d2/d1 if d1 else np.inf:.1f})"); flags.append((d, v, "control2", d2 / d1 if d1 else np.inf))
        if outside(d1, d2): o["c12"].append(f"{sv}({d1/d2 if d2 else np.inf:.1f})")
    for r in RUNS: D[r].close()
    for k in cnt: cnt[k] += len(o[k])
    print(f"07-{d:02d}  {len(o['g1']):3d} {len(o['g2']):3d} {len(o['gm']):3d} | {len(o['c21']):3d} {len(o['c12']):3d}   "
          f"hyb>max: {' '.join(o['gm'])}   ctl2>ctl: {' '.join(o['c21'])}   ctl>ctl2: {' '.join(o['c12'])}", flush=True)
print(f"\nflagged variable-days over 30 days x {len(names)} vars: hybrid vs ctl {cnt['g1']}, vs ctl2 {cnt['g2']}, vs max {cnt['gm']};"
      f"  control2 vs ctl {cnt['c21']};  control vs ctl2 {cnt['c12']}")

# ---------------------------------------------------------------- C) concentration of flagged cases
print("\n########## C) CONCENTRATION: share of the diff in the 10 largest cells / largest single-cell relative diff")
print("(hybrid-type flags and control2-type flags; plus isoprene chain on 14-16 July regardless of flags)")
extra = [(d, f"SPC_{s}", "iso") for d in (14, 15, 16) for s in ("ISOP", "LISOPOH", "IHOO1", "IHOO4", "IHN2")]
todo = sorted({(d, v) for d, v, _, _ in flags} | {(d, v) for d, v, _ in extra})
print(f"{'date':6s} {'var':10s} {'top10 hyb':>9s} {'ctl':>6s} {'ctl2':>6s}   {'maxrel hyb':>10s} {'ctl':>9s} {'ctl2':>9s}")
for d, v in todo[:80]:
    D = {r: nc.Dataset(f"{B}/{r}/Restarts/{FN(d)}") for r in RUNS}
    a, c1, c2, g = (rd(D[r], v) for r in RUNS)
    for r in RUNS: D[r].close()
    (tg, rg), (t1, r1), (t2, r2) = conc(a, g), conc(a, c1), conc(a, c2)
    print(f"07-{d:02d}  {v[4:]:10s} {tg:9.2f} {t1:6.2f} {t2:6.2f}   {rg:10.2e} {r1:9.2e} {r2:9.2e}")

# ---------------------------------------------------------------- D) where: worst cells, isoprene chain
print("\n########## D) LOCATION of the 5 largest |diff| cells, isoprene chain, on flagged days (and 15 July)")
G = nc.Dataset(f"{B}/stock/OutputDir/GEOSChem.SpeciesConc.20190701_0000z.nc4")
lats, lons = np.asarray(G["lats"][:]), np.asarray(G["lons"][:])   # (nf, Y, X)
G.close()
isodays = sorted({d for d, v, _, _ in flags if v[4:] in ISO} | {15})
for d in isodays:
    D = {r: nc.Dataset(f"{B}/{r}/Restarts/{FN(d)}") for r in RUNS}
    for s in ("LISOPOH", "IHOO4", "ISOP"):
        v = f"SPC_{s}"
        a = np.asarray(D["stock"][v][:], np.float64)  # (lev, lat=6*24, lon=24)
        for r in ("hybrid", "control2", "control"):
            x = np.asarray(D[r][v][:], np.float64)
            e = np.abs(x - a); idx = np.argsort(e.ravel())[-5:][::-1]
            locs = []
            for i in idx:
                k, j, ii = np.unravel_index(i, e.shape)
                f_, y = divmod(j, 24)
                locs.append(f"L{k+1} ({lats[f_,y,ii]:.0f},{lons[f_,y,ii]:.0f}) {e[k,j,ii]/max(abs(a[k,j,ii]),1e-30)*100:.1f}%")
            print(f"07-{d:02d} {s:8s} {r:8s}: " + "; ".join(locs))
    for r in RUNS: D[r].close()
print("GCHP_MONTH4_RESULTS_DONE")
