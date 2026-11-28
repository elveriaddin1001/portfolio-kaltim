import re, json, math, sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch
repo = sys.argv[1]
s = open(f"{repo}/output/tables/k2_grid_rle.txt").read().strip()
cells = []
for v, n in re.findall(r"([.A-G])(\d*)", s): cells += [v] * (int(n) if n else 1)
NC = 124; X0, Y0, DX, DY, S = 144662.4, 9728771.4, 4653.0, 5372.8, 3102.0
names = {"A":"Cold spot","B":"Consecutive hot spot","C":"New hot spot","D":"No pattern detected",
         "E":"Oscillating hot spot","F":"Sporadic hot spot","G":"Sporadic, not in final year"}
cols = {"A":"#4393c3","B":"#c51b8a","C":"#7a0177","D":"#f7f7f7","E":"#e7d4e8","F":"#fddbc7","G":"#e0e0e0"}
ang = np.radians(np.arange(6) * 60)
polys, fc = [], []
order = "DAGEFBC"  # draw hot spots last
for k in order:
    for i, v in enumerate(cells):
        if v != k: continue
        r, c = divmod(i, NC)
        x, y = X0 + c * DX, Y0 + r * DY / 2
        polys.append(np.c_[x + S * np.cos(ang), y + S * np.sin(ang)]); fc.append(cols[k])
# WGS84 -> UTM 50S
a, f = 6378137.0, 1/298.257223563; e2 = f*(2-f); k0 = 0.9996; lon0 = math.radians(117)
ep2 = e2/(1-e2)
def utm(lon, lat):
    ph, la = math.radians(lat), math.radians(lon)
    N = a/math.sqrt(1-e2*math.sin(ph)**2); T = math.tan(ph)**2; C = ep2*math.cos(ph)**2
    A = math.cos(ph)*(la-lon0)
    M = a*((1-e2/4-3*e2**2/64-5*e2**3/256)*ph-(3*e2/8+3*e2**2/32+45*e2**3/1024)*math.sin(2*ph)
           +(15*e2**2/256+45*e2**3/1024)*math.sin(4*ph)-(35*e2**3/3072)*math.sin(6*ph))
    x = k0*N*(A+(1-T+C)*A**3/6+(5-18*T+T*T+72*C-58*ep2)*A**5/120)+500000
    y = k0*(M+N*math.tan(ph)*(A*A/2+(5-T+9*C+4*C*C)*A**4/24+(61-58*T+T*T+600*C-330*ep2)*A**6/720))+1e7
    return x, y
gj = json.load(open(f"{repo}/data/kab_boundary.geojson"))
fig, ax = plt.subplots(figsize=(8, 9), dpi=160)
ax.add_collection(PolyCollection(polys, facecolors=fc, edgecolors="none"))
for ft in gj["features"]:
    g = ft["geometry"]; P = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
    for poly in P:
        for ring in poly:
            if len(ring) < 50: continue
            xy = np.array([utm(*p[:2]) for p in ring]); ax.plot(xy[:,0], xy[:,1], color="#3a3a3a", lw=0.35)
ax.set_aspect("equal"); ax.autoscale_view(); ax.axis("off")
ax.set_title("Emerging hot spots of tree cover loss, East Kalimantan 2001–2025", loc="left", fontsize=12, fontweight="bold")
ax.text(0, 1.0, "Getis-Ord Gi* per year on 25 km² hexagons (n = 5,024), Mann-Kendall trend on Gi*, Esri pattern rules",
        transform=ax.transAxes, fontsize=8.5, color="#444", va="bottom")
h = [Patch(facecolor=cols[k], edgecolor="#999" if k=="D" else "none", label=names[k]) for k in "CBFEGAD"]
ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=3, frameon=False, fontsize=8.5)
fig.text(0.02, 0.012, "Data: Hansen/UMD GFC v1.13; boundaries: geoBoundaries. Analysis: own work, R (sfdep); map redrawn in Python.", fontsize=7, color="#555")
fig.subplots_adjust(left=0.02, right=0.98, top=0.93, bottom=0.11)
fig.savefig(sys.argv[2], dpi=110, pil_kwargs={"quality": 82}, facecolor="white")
