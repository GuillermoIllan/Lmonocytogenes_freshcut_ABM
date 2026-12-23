#!/usr/bin/env python3
"""Fig. 2: plano de la planta modelada, red de contactos y mapas de agua y de trafico.

Los paneles proceden de `export-view` de NetLogo (modelo v5.2, solo setup, semilla 1, prevalencia
inicial 0) con fig2_export_view.xml. Tamano de parche 40 px = 25 cm.
Uso:  python3 make_fig2.py   (desde esta carpeta)
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.offsetbox import OffsetImage, AnnotationBbox
from PIL import Image

HERE = Path(__file__).resolve().parent
P = HERE / "panels"
PX_PER_PATCH = 40          # set-patch-size 40
PATCH_CM = 25              # parches de 625 cm2
WMIN, WMAX = -53, 53       # min/max-pxcor
HMIN, HMAX = -23, 23       # min/max-pycor


def rgb(*c):
    return tuple(v / 255 for v in c)


# Colores tomados de las vistas exportadas (paleta de NetLogo)
C = dict(
    outside=rgb(141, 141, 141), floor=rgb(255, 255, 255), entry=rgb(215, 50, 41),
    z1=rgb(209, 209, 209), z2=rgb(247, 247, 173), z3=rgb(216, 197, 182),
    moist=rgb(45, 141, 190), water=rgb(52, 93, 169),
    t_low=rgb(171, 236, 177), t_med=rgb(44, 209, 59), t_high=rgb(18, 88, 24),
)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5})


def px(x, y):
    """Coordenadas de parche de NetLogo -> coordenadas de pixel de la vista exportada."""
    return (x - (WMIN - 0.5)) * PX_PER_PATCH, ((HMAX + 0.5) - y) * PX_PER_PATCH


def employee_icon():
    im = np.asarray(Image.open(P / "C_traffic_high.png").convert("RGB"))[500:650, 1320:1440]
    dark = im.sum(axis=2) < 60
    rgba = np.zeros(im.shape[:2] + (4,))
    rgba[dark] = (0, 0, 0, 1)
    return rgba


EMP = employee_icon()


def legend_axis(ax, items, title):
    """items: lista de (tipo, especificacion, etiqueta). Dibuja una leyenda manual en coordenadas de los ejes."""
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    ax.text(0.0, 0.97, title, fontweight="bold", va="top", ha="left")
    y, dy = 0.83, 0.105
    for kind, spec, label in items:
        x0 = 0.07
        if kind == "patch":
            ax.add_patch(Rectangle((x0 - 0.045, y - 0.035), 0.09, 0.07, facecolor=spec,
                                   edgecolor="0.35", lw=0.4))
        elif kind == "marker":
            m, col, s = spec
            ax.scatter([x0], [y], marker=m, s=s, c=[col], edgecolors="0.35", linewidths=0.4)
        elif kind == "employee":
            ab = AnnotationBbox(OffsetImage(EMP, zoom=0.10), (x0, y), frameon=False)
            ax.add_artist(ab)
        elif kind == "arrow":
            ax.add_patch(FancyArrowPatch((x0 + 0.05, y), (x0 - 0.05, y), arrowstyle="-|>",
                                         mutation_scale=6, lw=0.8, color="k"))
        elif kind == "line":
            ax.plot([x0 - 0.05, x0 + 0.05], [y, y], color="k", lw=0.8)
        ax.text(0.16, y, label, va="center", ha="left")
        y -= dy


def scale_bar(ax, metres=5):
    n = metres * 100 / PATCH_CM * PX_PER_PATCH
    x0, y0 = px(-51, -21)
    ax.plot([x0, x0 + n], [y0, y0], color="k", lw=1.6, solid_capstyle="butt")
    ax.text(x0 + n / 2, y0 - 45, f"{metres} m", ha="center", va="bottom", fontsize=6.5)


def room_labels(ax):
    for x, y, lab in [(-41, 21.6, "Packaging area"), (8, 21.6, "Clean room"),
                      (40.5, 21.6, "Dumping area")]:
        X, Y = px(x, y)
        ax.text(X, Y, lab, ha="center", va="center", fontsize=6.5, color="white",
                fontweight="bold")


panels = [
    ("A", "A_layout_links.png", "Agents and links", [
        ("marker", ("o", C["z1"], 22), "Zone 1 agent"),
        ("marker", ("^", C["z2"], 24), "Zone 2 agent"),
        ("marker", ("s", C["z3"], 18), "Zone 3 agent"),
        ("employee", None, "Employee"),
        ("arrow", None, "Directed link (n = 73)"),
        ("line", None, "Undirected link (n = 90)"),
        ("patch", C["entry"], "Zone 4 entry point (n = 6)"),
        ("patch", C["outside"], "Outside the facility / wall"),
    ]),
    ("B", "B_water_high.png", "Moisture (production)", [
        ("patch", C["moist"], "Moist"),
        ("patch", C["water"], "Visible water"),
        ("patch", C["entry"], "Zone 4 entry point"),
    ]),
    ("C", "C_traffic_high.png", "Traffic (production)", [
        ("patch", C["t_low"], "Low"),
        ("patch", C["t_med"], "Medium"),
        ("patch", C["t_high"], "High"),
        ("patch", C["entry"], "Zone 4 entry point"),
    ]),
]

W_IN = 190 / 25.4                      # doble columna de Food Control, 190 mm
img_w_frac, leg_w_frac = 0.755, 0.225
aspect = 1880 / 4280
row_h = W_IN * img_w_frac * aspect
GAP = 0.10
H_IN = 3 * row_h + 2 * GAP + 0.12
fig = plt.figure(figsize=(W_IN, H_IN))

for i, (lab, fn, title, items) in enumerate(panels):
    bottom = 1 - ((i + 1) * row_h + i * GAP + 0.04) / H_IN
    axi = fig.add_axes([0.005, bottom, img_w_frac, row_h / H_IN])
    axi.imshow(Image.open(P / fn).convert("RGB"), interpolation="antialiased")
    axi.set_xticks([]); axi.set_yticks([])
    for s in axi.spines.values():
        s.set_linewidth(0.5)
    axi.text(0.006, 0.985, f"({lab})", transform=axi.transAxes, ha="left", va="top", color="white",
             fontweight="bold", fontsize=9)
    room_labels(axi)
    if i == 0:
        scale_bar(axi)
    axl = fig.add_axes([0.005 + img_w_frac + 0.012, bottom, leg_w_frac, row_h / H_IN])
    legend_axis(axl, items, title)

for ext, kw in [("png", dict(dpi=600)), ("tiff", dict(dpi=600, pil_kwargs={"compression": "tiff_lzw"})),
                ("pdf", {})]:
    fig.savefig(HERE / f"Fig2_facility_layout.{ext}", **kw)
print("OK", HERE)
