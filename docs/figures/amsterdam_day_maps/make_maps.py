"""Walk-through maps of the UCM water-body extension, Amsterdam day run."""
import csv
import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.warp import transform as warp_transform
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm, LogNorm, Normalize, TwoSlopeNorm
from matplotlib.patches import Rectangle
import matplotlib.patheffects as pe

B = "/mnt/user-data/uploads/day/"
OUT = "/home/claude/maps/out/"
TXT, TXT2 = "#191919", "#666666"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10.5,
                     "axes.titleweight": "bold", "axes.titlelocation": "left"})

FILES = {
    "lulc": "intermediate/lulc.tif", "cc": "intermediate/cc.tif",
    "hm0": "hm.tif", "hm1": "postprocessing/hm.tif",
    "tn0": "intermediate/T_air_nomix.tif", "tn1": "postprocessing/intermediate/T_air_nomix.tif",
    "ta0": "intermediate/T_air.tif", "ta1": "postprocessing/intermediate/T_air.tif",
    "ccw": "postprocessing/intermediate/cc_water_park.tif",
    "wa": "postprocessing/intermediate/water_area.tif",
    "d": "postprocessing/intermediate/water_distance.tif",
    "A": "postprocessing/intermediate/water_body_area.tif",
    "s": "postprocessing/intermediate/water_area_factor.tif",
    "D": "postprocessing/intermediate/water_cooling_distance.tif",
}
CATEGORICAL = {"lulc", "wa"}


def read(key, window=None, factor=1):
    with rasterio.open(B + FILES[key]) as r:
        win = window
        h = (win.height if win else r.height) // factor
        w = (win.width if win else r.width) // factor
        rs = Resampling.nearest if key in CATEGORICAL else Resampling.average
        a = r.read(1, window=win, out_shape=(h, w), resampling=rs, masked=True).astype("float64")
        a = np.ma.masked_invalid(a)
        a = np.ma.masked_where(a < -1e30, a)
        return a


with rasterio.open(B + FILES["lulc"]) as r:
    T, CRS, W, H = r.transform, r.crs, r.width, r.height
FULL = (T.c, T.c + T.a * W, T.f + T.e * H, T.f)  # left, right, bottom, top

# Stations
rows = list(csv.DictReader(open(B + "validation/station_values.csv")))
lon = [float(r["longitude"]) for r in rows]; lat = [float(r["latitude"]) for r in rows]
SX, SY = warp_transform("EPSG:4326", CRS, lon, lat)
SX, SY = np.array(SX), np.array(SY)
OBS = np.array([float(r["obs_anomaly_day"]) for r in rows])
STOCK = np.array([float(r["stock_t_air"]) for r in rows]); WATER = np.array([float(r["water_t_air"]) for r in rows])
R_STOCK = np.corrcoef(OBS, STOCK)[0, 1]; R_WATER = np.corrcoef(OBS, WATER)[0, 1]

# ESA WorldCover classes present
LULC = {10: ("Tree cover", "#006400"), 20: ("Shrubland", "#ffbb22"), 30: ("Grassland", "#ffff4c"),
        40: ("Cropland", "#f096ff"), 50: ("Built-up", "#fa0000"), 60: ("Bare / sparse", "#b4b4b4"),
        80: ("Permanent water", "#0064c8"), 90: ("Herbaceous wetland", "#0096a0")}

BLUES = "Blues"
LAND = "#ececec"


def head(ax, title, eq=None, note=None):
    ax.set_title(title, pad=58, color=TXT)
    if eq:
        ax.annotate(eq, xy=(0, 1), xycoords="axes fraction", xytext=(0, 18), textcoords="offset points",
                    va="bottom", ha="left", fontsize=10.5, color=TXT)
    if note:
        ax.annotate(note, xy=(0, 1), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points",
                    va="bottom", ha="left", fontsize=8, color=TXT2)


def scalebar(ax, extent, km):
    l, r_, b, t = extent
    x0 = l + 0.04 * (r_ - l); y0 = b + 0.05 * (t - b)
    ax.add_patch(Rectangle((x0, y0), km * 1000, (t - b) * 0.008, color="black", zorder=6))
    ax.text(x0 + km * 500, y0 + (t - b) * 0.02, f"{km:g} km", ha="center", va="bottom", fontsize=8,
            zorder=6, path_effects=[pe.withStroke(linewidth=2.5, foreground="white")])


def base(ax, extent):
    ax.set_xticks([]); ax.set_yticks([])
    for s_ in ax.spines.values():
        s_.set_edgecolor("#bbbbbb")
    ax.set_xlim(extent[0], extent[1]); ax.set_ylim(extent[2], extent[3])


def cbar(fig, ax, im, label, **kw):
    cb = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.046, pad=0.03, aspect=35, **kw)
    cb.set_label(label, color=TXT, fontsize=8.5); cb.ax.tick_params(labelsize=8, colors=TXT2)
    cb.outline.set_edgecolor("#bbbbbb")
    return cb


# ----------------------------------------------------------------------
# Panel drawers: each takes (fig, ax, data dict, extent, zoom flag)
# ----------------------------------------------------------------------
def p_lulc(fig, ax, D, ext, zoom=False):
    codes = sorted(LULC)
    cmap = ListedColormap([LULC[c][1] for c in codes])
    norm = BoundaryNorm([c - 0.5 for c in codes] + [codes[-1] + 0.5], cmap.N)
    lut = np.full(256, np.nan); [lut.__setitem__(c, i) for i, c in enumerate(codes)]
    idx = np.ma.masked_invalid(lut[D["lulc"].filled(0).astype(int)])
    im = ax.imshow(idx, extent=ext, cmap=ListedColormap([LULC[c][1] for c in codes]),
                   vmin=-0.5, vmax=len(codes) - 0.5, interpolation="nearest")
    base(ax, ext)
    cb = cbar(fig, ax, im, " ")
    cb.ax.set_visible(False)
    head(ax, "Land cover (ESA WorldCover)", None, "Biophysical table: water_area = 1 for class 80")
    present = [c for c in codes if (D["lulc"] == c).any()]
    handles = [plt.Rectangle((0, 0), 1, 1, color=LULC[c][1]) for c in present]
    ax.legend(handles, [LULC[c][0] for c in present], loc="upper center", bbox_to_anchor=(0.5, -0.02),
              ncol=4, frameon=False, fontsize=7.5, handlelength=1, columnspacing=0.8)


def p_bodies(fig, ax, D, ext, zoom=False):
    land = np.ma.masked_where(D["wa"] > 0.5, np.ones_like(D["wa"]))
    ax.imshow(land, extent=ext, cmap=ListedColormap([LAND]), interpolation="nearest")
    A = np.ma.masked_where(D["wa"] < 0.5, D["A"])
    im = ax.imshow(A, extent=ext, cmap=BLUES, norm=LogNorm(0.03, 2200), interpolation="nearest")
    base(ax, ext)
    head(ax, "1. Water bodies and their area, A", r"$A_b$ = area of each 8-connected group of water pixels",
         "3,631 water bodies; the IJ and Markermeer arm alone is 2,178 ha" if not zoom else "276 water bodies here; 258 are under 1 ha (s < 0.34): WorldCover breaks the canals into fragments")
    cbar(fig, ax, im, "Water body area, A (ha, log scale)")


def p_d(fig, ax, D, ext, zoom=False):
    im = ax.imshow(D["d"], extent=ext, cmap="Purples", vmin=0, vmax=600 if not zoom else 200, interpolation="nearest")
    base(ax, ext)
    head(ax, "2. Distance to the nearest water, d", r"$d$ = distance between pixel centres (0 on water)",
         "Median 120 m; 95% of pixels are within 440 m of water" if not zoom else None)
    cbar(fig, ax, im, "d (m)", extend="max")


def p_A(fig, ax, D, ext, zoom=False):
    im = ax.imshow(D["A"], extent=ext, cmap=BLUES, norm=LogNorm(0.03, 2200), interpolation="nearest")
    base(ax, ext)
    head(ax, "3. Area of the nearest water body, A", None,
         "Each pixel takes A from the water body nearest to it")
    cbar(fig, ax, im, "A (ha, log scale)")


def p_s(fig, ax, D, ext, zoom=False):
    im = ax.imshow(D["s"], extent=ext, cmap=BLUES, vmin=0, vmax=1, interpolation="nearest")
    base(ax, ext)
    head(ax, "4. Water area factor, s(A)",
         r"$s(A) = \mathrm{clip}\left(\dfrac{\ln(A/A_{min})}{\ln(A_{sat}/A_{min})},\,0,\,1\right)$",
         "A_min = 0.03 ha, A_sat = 1000 ha; same pattern as A, rescaled to 0–1")
    cbar(fig, ax, im, "s(A)")


def p_D(fig, ax, D, ext, zoom=False):
    im = ax.imshow(D["D"], extent=ext, cmap=BLUES, vmin=0, vmax=600, interpolation="nearest")
    base(ax, ext)
    head(ax, "5. Water cooling distance, D(A)",
         r"$D(A) = \max\left(D_1 + k\,\ln\min(A, A_{sat}),\ \Delta x\right)$",
         "D₁ = 180 m, k = 60 m; same pattern as A, in metres (594 m for the IJ)")
    cbar(fig, ax, im, "D(A) (m)")


def p_ccw(fig, ax, D, ext, zoom=False):
    im = ax.imshow(D["ccw"], extent=ext, cmap=BLUES, vmin=0, vmax=0.95, interpolation="nearest")
    base(ax, ext)
    head(ax, "6. Waterbody effect, CC_water",
         r"$CC_{water} = C_w \cdot s(A) \cdot f(LSI) \cdot 0.05^{\,d\,/\,D(A)}$",
         "C_w = 0.95; shape factor off (f = 1)")
    cbar(fig, ax, im, "CC_water (heat mitigation added)")


def p_cc(fig, ax, D, ext, zoom=False):
    im = ax.imshow(D["cc"], extent=ext, cmap="Greens", vmin=0, vmax=1, interpolation="nearest")
    base(ax, ext)
    head(ax, "7. Stock UCM cooling capacity, CC",
         r"$CC = 0.6\,shade + 0.2\,albedo + 0.2\,ETI$", "Unchanged by the extension")
    cbar(fig, ax, im, "CC")


def p_hm(fig, ax, D, ext, zoom=False):
    im = ax.imshow(D["hm1"], extent=ext, cmap="GnBu", vmin=0, vmax=1, interpolation="nearest")
    base(ax, ext)
    head(ax, "8. Heat mitigation index, HM",
         r"$HM = \min\left(CC + w_{green}\,\max(CC_{park} - CC,\,0) + CC_{water},\ 1\right)$",
         f"Median HM {np.ma.median(D['hm0']):.2f} (stock) → {np.ma.median(D['hm1']):.2f} (with water)")
    cbar(fig, ax, im, "HM")


def p_ta(fig, ax, D, ext, zoom=False):
    im = ax.imshow(D["ta1"], extent=ext, cmap="OrRd", vmin=16.6, vmax=16.6 + 5.72, interpolation="nearest")
    base(ax, ext)
    head(ax, "9. Air temperature, T_air",
         r"$T_{air,nomix} = T_{ref} + (1 - HM)\cdot UHI_{max}$, then air mixing (450 m)",
         "T_ref = 16.6 °C, UHI_max = 5.72 °C")
    cbar(fig, ax, im, "T_air (°C)")


def p_dta(fig, ax, D, ext, zoom=False, key="ta"):
    diff = D[key + "1"] - D[key + "0"]
    lim = 2.0 if key == "ta" else 3.0
    im = ax.imshow(diff, extent=ext, cmap="RdBu_r", norm=TwoSlopeNorm(0, -lim, lim), interpolation="nearest")
    base(ax, ext)
    name = "T_air" if key == "ta" else "T_air_nomix"
    head(ax, f"10. Change from the stock UCM, Δ{name}", rf"$\Delta T = T_{{with\ water}} - T_{{stock}}$",
         f"Median {np.ma.median(diff):+.2f} °C; up to {diff.min():.1f} °C on and beside the IJ")
    cbar(fig, ax, im, f"Δ{name} (°C)", extend="both")


def p_obs(fig, ax, D, ext, zoom=False):
    st = WATER
    anom = D["ta1"] - st.mean()
    im = ax.imshow(anom, extent=ext, cmap="RdBu_r", norm=TwoSlopeNorm(0, -1.5, 1.5), interpolation="nearest")
    ax.scatter(SX, SY, c=OBS, cmap="RdBu_r", norm=TwoSlopeNorm(0, -1.5, 1.5), s=52,
               edgecolors="black", linewidths=0.9, zorder=7)
    base(ax, ext)
    head(ax, "11. Modelled vs observed daytime anomaly", "Map: model T_air minus mean at stations; dots: observed",
         f"23 FAIRUrbTemp stations, summer 12–17 h; Pearson r {R_STOCK:+.2f} (stock) → {R_WATER:+.2f} (with water)")
    cbar(fig, ax, im, "Anomaly (°C)", extend="both")


PANELS_FULL = [("01_land_cover", p_lulc), ("02_water_bodies", p_bodies), ("03_water_distance", p_d),
               ("04_nearest_body_area", p_A), ("05_water_area_factor", p_s), ("06_water_cooling_distance", p_D),
               ("07_waterbody_effect", p_ccw), ("08_cooling_capacity_stock", p_cc), ("09_heat_mitigation", p_hm),
               ("10_air_temperature", p_ta), ("11_change_from_stock", p_dta), ("12_model_vs_observed", p_obs)]


def load(window=None, factor=1):
    return {k: read(k, window, factor) for k in FILES}


def standalone(name, fn, Dd, ext, km, zoom=False, suffix=""):
    fig, ax = plt.subplots(figsize=(6.4, 6.6))
    fn(fig, ax, Dd, ext, zoom)
    scalebar(ax, ext, km)
    fig.savefig(f"{OUT}{name}{suffix}.png", dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def storyboard(panels, Dd, ext, km, path, ncols, title, zoom=False):
    n = len(panels); nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(5.6 * ncols, 6.3 * nrows))
    for ax in axes.ravel()[n:]:
        ax.axis("off")
    for (name, fn), ax in zip(panels, axes.ravel()):
        fn(fig, ax, Dd, ext, zoom)
        scalebar(ax, ext, km)
    fig.suptitle(title, x=0.01, ha="left", fontsize=14, fontweight="bold", color=TXT, y=1.0)
    fig.tight_layout(h_pad=2.5, w_pad=1.5)
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    import os, sys
    os.makedirs(OUT, exist_ok=True)
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("all", "full"):
        Dfull = load(factor=2)
        for name, fn in PANELS_FULL:
            standalone(name, fn, Dfull, FULL, 5)
        storyboard(PANELS_FULL, Dfull, FULL, 5, OUT + "amsterdam_day_walkthrough.png", 3,
                   "How the waterbody extension works: Amsterdam, summer daytime run")
    if which in ("all", "zoom"):
        from rasterio.windows import Window
        x, y = warp_transform("EPSG:4326", CRS, [4.8930], [52.3700])
        c0, r0 = ~T * (x[0], y[0])
        w = int(4000 / T.a); h = int(3400 / T.a)
        win = Window(int(c0 - w / 2), int(r0 - h / 2), w, h)
        Dz = load(window=win, factor=1)
        l = T.c + T.a * win.col_off; t = T.f + T.e * win.row_off
        ZEXT = (l, l + T.a * w, t + T.e * h, t)
        zp = [("z1_water_bodies", p_bodies), ("z2_water_distance", p_d), ("z3_water_area_factor", p_s),
              ("z4_waterbody_effect", p_ccw), ("z5_heat_mitigation", p_hm), ("z6_change_from_stock", p_dta)]
        for name, fn in zp:
            standalone(name, fn, Dz, ZEXT, 1, zoom=True)
        storyboard(zp, Dz, ZEXT, 1, OUT + "amsterdam_day_walkthrough_centre.png", 3,
                   "City centre close-up (4 × 3.4 km around the Dam)", zoom=True)
        print("zoom extent", ZEXT)
