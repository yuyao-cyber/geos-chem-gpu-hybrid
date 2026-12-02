#!/usr/bin/env python3
"""iso_column.py -- inspect the 15-July-2019 isoprene 'event' column.
Checkpoints are top-down (lev 1 = model top, lev 72 = surface)."""
import numpy as np, netCDF4 as nc
B = "/shared/bench/gchp"
FN = lambda d: f"gcchem_internal_checkpoint.201907{d:02d}_0000z.nc4"
G = nc.Dataset(f"{B}/stock/OutputDir/GEOSChem.SpeciesConc.20190701_0000z.nc4")
lats, lons = np.asarray(G["lats"][:]), np.asarray(G["lons"][:]); G.close()
ll = lambda j, i: (lats[j // 24, j % 24, i], lons[j // 24, j % 24, i])
op = lambda run, d, sub="Restarts": nc.Dataset(f"{B}/{run}/{sub}/{FN(d)}")
arr = lambda ds, v: np.asarray(ds[v][:], np.float64)

# 1) the event column (largest LISOPOH control-stock diff, column-summed)
S, C, C2, H = op("stock", 15), op("control", 15), op("control2", 15), op("hybrid", 15)
e = np.abs(arr(C, "SPC_LISOPOH") - arr(S, "SPC_LISOPOH")).sum(0)
j, i = np.unravel_index(np.argmax(e), e.shape)
la, lo = ll(j, i)
print(f"EVENT COLUMN: index lat={j} lon={i}  -> {la:.1f}N {lo:.1f}E ({lo-360:.1f}E)  local solar time at 00 UTC ~ {(lo/15)%24:.1f} h")

# 2) every species: how much it changed in this column, and how much of its GLOBAL |diff| comes from this column
names = [v for v in S.variables if v.startswith("SPC_")]
rows = []
for v in names:
    a, c, c2, h = arr(S, v), arr(C, v), arr(C2, v), arr(H, v)
    col = a[:, j, i]
    m = np.abs(col) > 1e-3 * np.abs(col).max() if np.abs(col).max() > 0 else np.zeros_like(col, bool)
    rel = lambda x: float((np.abs(x[:, j, i] - col)[m] / np.abs(col[m])).max()) if m.any() else 0.0
    gd = np.abs(c - a); share = gd[:, j, i].sum() / gd.sum() if gd.sum() > 0 else 0.0
    dc = gd.sum() / np.abs(a).sum() if np.abs(a).sum() > 0 else 0.0
    dc2 = np.abs(c2 - a).sum() / np.abs(a).sum() if np.abs(a).sum() > 0 else 0.0
    # what fraction of the species' global burden sits in this one column
    burden = np.abs(col).sum() / np.abs(a).sum() if np.abs(a).sum() > 0 else 0.0
    rows.append((rel(c), v[4:], rel(c2), rel(h), share, burden, dc / dc2 if dc2 > 0 else np.inf))
rows.sort(reverse=True)
print(f"\nSPECIES IN THE EVENT COLUMN, sorted by largest control-vs-stock relative change in the column")
print(f"{'species':10s} {'ctl':>8s} {'ctl2':>8s} {'hybrid':>8s}   {'col share of global|d_ctl|':>26s} {'col share of burden':>20s} {'global ratio ctl/ctl2':>22s}")
for r in rows[:45]:
    print(f"{r[1]:10s} {r[0]:8.2%} {r[2]:8.2%} {r[3]:8.2%}   {r[4]:26.3f} {r[5]:20.2e} {r[6]:22.1f}")
print(f"... species with >1% column change in control: {sum(1 for r in rows if r[0] > 0.01)} of {len(rows)}")
for key in ("O3", "OH", "NO", "NO2", "HO2", "CO", "ISOP", "MVK", "MACR", "HCHO", "LISOPOH", "IHOO1", "IHOO4"):
    for r in rows:
        if r[1] == key: print(f"  {key:8s} ctl {r[0]:8.3%}  col share of global |d| {r[4]:.3f}  col share of burden {r[5]:.1e}  global ratio ctl/ctl2 {r[6]:.1f}")

# 3) vertical profile, lowest 14 layers (bottom-up numbering), stock vs control
print("\nPROFILE (bottom-up layer: 1 = surface).  stock value and control/stock - 1")
for v in ("SPC_ISOP", "SPC_LISOPOH", "SPC_IHOO1", "SPC_OH", "SPC_NO", "SPC_O3"):
    a, c = arr(S, v)[:, j, i], arr(C, v)[:, j, i]
    print(f"{v[4:]:8s} " + "  ".join(f"L{72-k}:{a[k]:.2e}({(c[k]/a[k]-1) if a[k] else 0:+.1%})" for k in range(71, 57, -1)))
for x in (S, C, C2, H): x.close()

# 4) transient? same column on 14 and 16 July
for d in (14, 16):
    S, C = op("stock", d), op("control", d)
    a, c = arr(S, "SPC_LISOPOH")[:, j, i], arr(C, "SPC_LISOPOH")[:, j, i]
    m = np.abs(a) > 1e-3 * np.abs(a).max()
    print(f"07-{d:02d} same column, LISOPOH max rel diff control: {(np.abs(c-a)[m]/np.abs(a[m])).max():.2%}")
    S.close(); C.close()

# 5) the November run (2 nodes x 12, hybrid AWS-33): where was ITS 15-July event?
try:
    S1, H1, C1 = (op(r, 15, "Restarts_run1") for r in ("stock", "hybrid", "control"))
    for v in ("SPC_LISOPOH", "SPC_IHOO4", "SPC_ISOP"):
        a = arr(S1, v)
        for lab, X in (("Nov hybrid ", H1), ("Nov control", C1)):
            e = np.abs(arr(X, v) - a); k, jj, ii = np.unravel_index(np.argmax(e), e.shape)
            la2, lo2 = ll(jj, ii)
            print(f"NOV RUN 07-15 {v[4:]:8s} {lab}: worst cell bottom-up L{72-k} at {la2:.0f}N {lo2-360:.0f}E, rel {e[k,jj,ii]/abs(a[k,jj,ii]):.1%}; "
                  f"same column as event: {(jj, ii) == (j, i)}")
except Exception as ex:
    print("NOV RUN check skipped:", ex)
print("ISO_COLUMN_DONE")
