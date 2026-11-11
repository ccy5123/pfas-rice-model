#!/usr/bin/env python3
# =============================================================================
# validation/report_y2_figures.py
# -----------------------------------------------------------------------------
# Two figures for the year-2 annual report (rice section), on the current default
# configuration (amendment 4, main dcb32a7):
#
#   1. validation/figures/report_y2_kim2019_grain.png
#      Kim 2019 Korean paddy fields: brown-rice BAF, measured (published point, non-detects
#      as a 0-MDL interval) against the default (redistributed_fit) and the lipid-loading
#      comparison (redistributed_lipid). Same layout as policy_kim2019_grain.png. The log10
#      RMSE printed on the figure is recomputed here from the same scoring functions as
#      validation/transfer_sourced.py and checked against params/transfer_scores.json
#      (default 0.561 point / 0.443 interval, CLAUDE.md 6.3); the script stops if they differ.
#   2. docs/figures/model_schematic.png
#      The model structure as shipped after amendment 4 (linear equilibrium root entry ->
#      xylem split over 4 stem segments + leaf + panicle -> phloem from the leaf to brown
#      rice and back to the root; panicle transpiration to a terminal husk + rachis pool;
#      K_cw from measured sorption on surrogate sorbents, not on rice cell walls).
#
# Style: PNG, 300 dpi, 17 cm wide, English labels, Inter, Okabe-Ito colours, no in-figure
# title (the report carries the caption). The written FIGSTYLE v1.2 spec was not in the
# repository when this was made; the constants below are the stand-in and are the one place
# to change.
#
#   python validation/report_y2_figures.py            (~10 s)
# =============================================================================
from __future__ import annotations

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, HERE)

import matplotlib                      # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt        # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch   # noqa: E402

import kim2019_censored as K           # noqa: E402
import literature_params as lp         # noqa: E402
import model_api as api                # noqa: E402

# --- style (stand-in for FIGSTYLE v1.2) --------------------------------------
CM = 1 / 2.54
WIDTH_CM = 17.0
DPI = 300
FONT = "Inter"
FS_TICK, FS_LABEL, FS_SMALL = 8.0, 9.0, 7.5
C_OBS = "#000000"
C_DEFAULT = "#0072B2"      # Okabe-Ito blue
C_LIPID = "#E69F00"        # Okabe-Ito orange
C_BAND = "#BBBBBB"

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": [FONT, "DejaVu Sans"],
    "font.size": FS_TICK, "axes.labelsize": FS_LABEL, "xtick.labelsize": FS_TICK,
    "ytick.labelsize": FS_TICK, "legend.fontsize": FS_SMALL, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "ytick.minor.width": 0.4,
    "axes.spines.top": False, "axes.spines.right": False, "mathtext.fontset": "dejavusans",
    "savefig.dpi": DPI,
})

FIG_DIR = os.path.join(HERE, "figures")
KIM_PNG = os.path.join(FIG_DIR, "report_y2_kim2019_grain.png")
SCHEMATIC_PNG = os.path.join(ROOT, "docs", "figures", "model_schematic.png")
SCORES_JSON = os.path.join(ROOT, "params", "transfer_scores.json")

# the two variants, exactly as validation/transfer_sourced.py runs them
VARIANTS = {
    "redistributed_fit": dict(shoot="redistributed", lipid_loading=False, f_xy_source="fit"),
    "redistributed_lipid": dict(shoot="redistributed", lipid_loading=True),
}
LABELS = {"redistributed_fit": "model, default (redistributed_fit)",
          "redistributed_lipid": "model, lipid co-loading (redistributed_lipid)"}


# ---------------------------------------------------------------------------
# 1. Kim 2019
# ---------------------------------------------------------------------------
def kim_numbers():
    """Model BAFs, measured bounds and the log10 RMSEs (PFOA not scored, as in kim2019_censored)."""
    assert api.variant_key(**VARIANTS["redistributed_fit"]) == api.variant_key(), \
        "redistributed_fit is no longer model_api's default"
    b = lp.kim2019_grain_baf_bounds()
    preds, scores = {}, {}
    for v, kw in VARIANTS.items():
        preds[v] = {nm: float(api.simulate(nm, Cwo=1.0, **kw)["baf_final_dw"]["grain"])
                    for nm in K.CHAIN}
        ep = [K.point_error(preds[v][nm], b[nm]) for nm in K.SCORED]
        ei = [K.interval_error(preds[v][nm], b[nm]) for nm in K.SCORED]
        scores[v] = dict(point=float(np.sqrt(np.mean(np.square(ep)))),
                         interval=float(np.sqrt(np.mean(np.square(ei)))),
                         inside=int(sum(e == 0.0 for e in ei)))
    stored = json.load(open(SCORES_JSON))["scores"]
    for key, mine in (("Kim 2019 grain BAF (point)", scores["redistributed_fit"]["point"]),
                      ("Kim 2019 grain BAF ([0, MDL] interval)",
                       scores["redistributed_fit"]["interval"])):
        if abs(stored[key] - mine) > 5e-4:
            raise SystemExit(f"{key}: recomputed {mine:.4f} != stored {stored[key]:.4f}")
    return b, preds, scores


def kim_figure(b, preds, scores, path=KIM_PNG):
    names = list(K.CHAIN)
    xi = np.arange(len(names))
    lo = np.array([b[n][0] for n in names])
    pub = np.array([b[n][1] for n in names])
    hi = np.array([b[n][2] for n in names])

    fig, ax = plt.subplots(figsize=(WIDTH_CM * CM, 9.0 * CM))
    ax.vlines(xi, lo, hi, color=C_BAND, lw=7, alpha=0.7, zorder=1,
              label="measured, non-detects anywhere in 0 to MDL")
    ax.plot(xi, pub, "o", color=C_OBS, ms=5.5, zorder=4,
            label="measured, published (non-detects = 0)")
    off = 0.17
    ax.plot(xi - off, [preds["redistributed_fit"][n] for n in names], "s", color=C_DEFAULT,
            ms=5.5, mec="white", mew=0.5, zorder=3, label=LABELS["redistributed_fit"])
    ax.plot(xi + off, [preds["redistributed_lipid"][n] for n in names], "D", color=C_LIPID,
            ms=5.0, mec="white", mew=0.5, zorder=3, label=LABELS["redistributed_lipid"])

    ax.set_xticks(xi)
    ax.set_xticklabels(names)
    i_pfoa = names.index("PFOA")
    ax.get_xticklabels()[i_pfoa].set_color("#777777")
    ax.annotate("not scored*", (i_pfoa, 0), xycoords=("data", "axes fraction"),
                xytext=(0, -21), textcoords="offset points", ha="center", va="top",
                fontsize=FS_SMALL - 0.5, color="#777777")
    ax.set_xlim(-0.6, len(names) - 0.4)
    ax.set_yscale("log")
    ax.set_ylim(1e-1, 2e3)
    ax.set_ylabel("brown-rice BAF  [L/kg dry weight]")
    ax.grid(alpha=0.3, which="major", axis="y", lw=0.5)
    ax.legend(frameon=False, loc="upper left", handlelength=1.4, borderaxespad=0.2)

    sd, sl = scores["redistributed_fit"], scores["redistributed_lipid"]
    n = len(K.SCORED)
    txt = (f"log10 RMSE, {n} congeners (PFOA excluded)\n"
           f"point / 0–MDL interval\n"
           f"default            {sd['point']:.3f} / {sd['interval']:.3f}  ({sd['inside']}/{n} inside)\n"
           f"lipid co-loading  {sl['point']:.3f} / {sl['interval']:.3f}  ({sl['inside']}/{n} inside)")
    ax.text(0.99, 0.03, txt, transform=ax.transAxes, ha="right", va="bottom",
            fontsize=FS_SMALL, linespacing=1.35,
            bbox=dict(boxstyle="round,pad=0.4", fc="white", ec="#BBBBBB", lw=0.5))
    fig.text(0.01, 0.01, "* PFOA is scored per site instead (validation/kim2019_pfoa_anchor.py). "
             "Pore water 1 µg/L, calibration site-year drivers, dry basis.",
             fontsize=FS_SMALL - 1, color="#555555", ha="left", va="bottom")
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=DPI)
    plt.close(fig)
    return path


# ---------------------------------------------------------------------------
# 2. model structure (amendment 4)
# ---------------------------------------------------------------------------
C_SOIL, C_ROOT, C_STEM, C_LEAF = "#E8E2D6", "#D5E8D4", "#DCE6F2", "#D9EAD3"
C_GRAIN, C_HUSK = "#F6E3C6", "#EFEFEF"
C_XYL, C_PHL, C_ENTRY = "#0072B2", "#D55E00", "#6B4E2E"


def _box(ax, x, y, w, h, fc, title, sub=None, ec="#333333", lw=0.8, ls="-", fs=8.0, sfs=6.6):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.15",
                                fc=fc, ec=ec, lw=lw, ls=ls, zorder=2))
    cx, cy = x + w / 2, y + h / 2
    if sub:
        two = "\n" in sub
        ax.text(cx, cy + (0.30 if two else 0.17), title, ha="center", va="center", fontsize=fs, fontweight="bold",
                zorder=3)
        ax.text(cx, cy - (0.25 if two else 0.22), sub, ha="center", va="center", fontsize=sfs, color="#333333",
                zorder=3, linespacing=1.2)
    else:
        ax.text(cx, cy, title, ha="center", va="center", fontsize=fs, fontweight="bold", zorder=3)


def _arrow(ax, p, q, color, lw=1.3, rad=0.0, ls="-", ms=8):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=ms, color=color, lw=lw,
                                 ls=ls, connectionstyle=f"arc3,rad={rad}", zorder=1.5,
                                 shrinkA=0, shrinkB=0))


def schematic_figure(path=SCHEMATIC_PNG):
    """Drawn on a centimetre grid (1 data unit = 1 cm on the printed page)."""
    W, H = WIDTH_CM, 12.6
    fig = plt.figure(figsize=(W * CM, H * CM))
    ax = fig.add_axes((0, 0, 1, 1))
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis("off")
    note = dict(fontsize=6.5, color="#333333", va="center", linespacing=1.25)

    # --- soil and root (left column) ---
    _box(ax, 0.3, 0.35, 5.0, 1.35, C_SOIL, "Soil pore water  $C_w^o(t)$",
         "HYDRUS-1D (Method A) or constant;  $Q_{TP}(t)$")
    rx, ry, rw, rh = 0.3, 2.9, 5.0, 1.45
    _box(ax, rx, ry, rw, rh, C_ROOT, "Root (1)", "binding $B_1$;  organ water $\\theta_{fw}$(DVS)")
    _arrow(ax, (2.8, 1.7), (2.8, ry), C_ENTRY, lw=1.6)
    ax.text(3.0, 2.3, "linear equilibrium entry\n$\\lambda_{eq}(r_{eq}C_w^o - C_{w,1})$,"
            "  $r_{eq}$ fitted", fontsize=6.5, color=C_ENTRY, va="center", linespacing=1.25)

    # --- xylem trunk and branches ---
    xt = 6.2
    ox, ow = 6.9, 3.7                      # organ column
    yj = ry + rh / 2
    ax.plot([rx + rw, xt], [yj, yj], color=C_XYL, lw=1.6, zorder=1.4, solid_capstyle="butt")
    seg_y = [3.30, 4.15, 5.00, 5.85]
    seg_h = 0.70
    ly, lh = 6.85, 1.55
    hy, hh = 9.55, 1.30
    ax.plot([xt, xt], [yj, hy + hh / 2], color=C_XYL, lw=1.6, zorder=1.4)
    for k, y in enumerate(seg_y):
        _box(ax, ox, y, ow, seg_h, C_STEM, f"Stem segment {k + 1}", fs=7.0, lw=0.6)
        _arrow(ax, (xt, y + seg_h / 2), (ox, y + seg_h / 2), C_XYL, lw=1.0, ms=6)
    ax.text(ox, 2.75, "xylem $Q_{TP}$, loaded at $f_{xy}\\,C_{w,1}$  ($f_{xy}$ fitted per congener)",
            fontsize=6.5, color=C_XYL, va="center")
    ax.text(ox + ow + 0.25, 4.9, "sheath + culm: 0.29 (0.22–0.36) of\ntranspiration, split evenly "
            "over the\nsegments; each keeps the solute its\nown transpiration deposits "
            "(retention 1)", **note)

    _box(ax, ox, ly, ow, lh, C_LEAF, "Leaf (3)",
         "green blades: the remaining share;\ndead blades kept in the straw", sfs=6.2)
    _arrow(ax, (xt, ly + lh / 2), (ox, ly + lh / 2), C_XYL, lw=1.2, ms=7)

    # --- panicle frame: husk + rachis pool and brown rice ---
    ax.add_patch(FancyBboxPatch((6.7, 9.25), 10.05, 3.1, boxstyle="round,pad=0,rounding_size=0.2",
                                fc="none", ec="#888888", lw=0.7, ls=(0, (4, 2)), zorder=1.2))
    ax.text(6.9, 12.0, "Panicle", fontsize=7.5, fontweight="bold", va="center")
    ax.text(6.9, 11.35, "transpiration share 0 before heading, 0.21 at DVS 1, 0.07 at DVS 2"
            " → husk + rachis;\nno xylem reaches the brown rice"
            " (Zee 1972; Oparka & Gates 1981)", fontsize=6.3, color="#333333", va="center",
            linespacing=1.25)
    _box(ax, ox, hy, ow, hh, C_HUSK, "Husk + rachis pool", "terminal; per kg dry")
    _arrow(ax, (xt, hy + hh / 2), (ox, hy + hh / 2), C_XYL, lw=1.2, ms=7)
    gx, gw = 12.6, 3.95
    _box(ax, gx, hy, gw, hh, C_GRAIN, "Brown rice (4)", "phloem only; terminal")

    # --- phloem from the leaf ---
    _arrow(ax, (ox + ow, ly + lh * 0.65), (gx + gw * 0.45, hy), C_PHL, lw=1.5, rad=0.25)
    ax.text(ox + ow + 0.25, 7.45, "phloem to the grain: $T_{C,Ph}\\times$ grain dry growth,\n"
            "loaded at $L_{Ph}\\,C_{w,3}$ ($L_{Ph}$ fitted); no pH ion trap",
            fontsize=6.5, color=C_PHL, va="center", linespacing=1.25)
    _arrow(ax, (ox, ly + lh * 0.25), (rx + 1.2, ry + rh), C_PHL, lw=1.2, rad=0.25,
           ls=(0, (3, 2)))
    ax.text(3.0, 5.15, "phloem to the root:\n$\\varphi\\,Q_{TP}$,  $\\varphi$ = 0.057\n(range 0.014–0.10)",
            fontsize=6.5, color=C_PHL, va="center", linespacing=1.25)

    # --- binding (every organ) ---
    bx, by, bw, bh = 0.3, 8.75, 5.75, 3.6
    ax.add_patch(FancyBboxPatch((bx, by), bw, bh, boxstyle="round,pad=0,rounding_size=0.2",
                                fc="#FAFAF7", ec="#999999", lw=0.6, zorder=2))
    ax.text(bx + 0.2, by + bh - 0.35, "Binding in every organ (basis A, fresh wt)",
            fontsize=6.8, fontweight="bold", va="center", zorder=3)
    ax.text(bx + 0.2, by + bh - 0.95,
            "$B_k = \\theta_{fw} + (1-\\theta_{fw})\\,(f_{prot}K_{prot} + f_{PL}K_{PL}"
            " + f_{cw}K_{cw})$", fontsize=6.5, va="center", zorder=3)
    ax.text(bx + 0.2, by + 1.25,
            "$K_{cw}$: one whole-wall value per compound, the\n"
            "geometric mean of measured sorption on peat\n"
            "(Makselon 2019) and on plant-derived sorbents\n"
            "(Sörengård 2020); not measured on rice cell walls.\n"
            "PFBA–PFHxA: lower end only; PFHpA, GenX: removed.",
            fontsize=5.9, va="center", color="#333333", zorder=3, linespacing=1.3)

    # --- line legend ---
    lx, lyy = 12.7, 1.55
    for i, (c, ls, t) in enumerate(((C_ENTRY, "-", "root entry"), (C_XYL, "-", "xylem"),
                                    (C_PHL, "-", "phloem"))):
        y = lyy - i * 0.45
        ax.plot([lx, lx + 0.8], [y, y], color=c, lw=1.5, ls=ls)
        ax.text(lx + 1.0, y, t, fontsize=6.5, va="center")
    ax.text(lx, 2.15, "$\\gamma_k \\approx 0$ (no metabolism); air exchange off",
            fontsize=6.2, color="#555555", va="center")

    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=DPI)
    plt.close(fig)
    return path


def main():
    b, preds, scores = kim_numbers()
    print(f"{'PFAS':8}{'[lo, published, hi]':>28}{'default':>10}{'lipid':>10}")
    for nm in K.CHAIN:
        lo, pt, hi = b[nm]
        print(f"{nm:8}{f'[{lo:.2f}, {pt:.2f}, {hi:.2f}]':>28}"
              f"{preds['redistributed_fit'][nm]:>10.3g}{preds['redistributed_lipid'][nm]:>10.3g}")
    for v, s in scores.items():
        print(f"{v:22} log10 RMSE point {s['point']:.4f}  interval {s['interval']:.4f}  "
              f"inside {s['inside']}/{len(K.SCORED)}")
    print(os.path.relpath(kim_figure(b, preds, scores), ROOT))
    print(os.path.relpath(schematic_figure(), ROOT))


if __name__ == "__main__":
    main()
