#!/usr/bin/env python3
# =============================================================================
# validation/report_y2_figures.py
# -----------------------------------------------------------------------------
# Two figures for the year-2 annual report (rice section), on the current default
# configuration (amendment 4), drawn with FIGSTYLE v1.2 (validation/figstyle.py, the block
# verbatim), medium "paper", width "double" (7.0 in = 17.8 cm), saved by save_figure() as SVG +
# 600-dpi PNG after its overlap check:
#
#   1. validation/figures/kim2019_brown_rice_baf_paper.{svg,png}
#      Kim 2019 Korean paddy fields: brown-rice BAF, measured (published point; non-detects as
#      a 0-MDL interval) against the default (redistributed_fit) and the lipid co-loading
#      comparison (redistributed_lipid). The log10 RMSE on the figure is recomputed with the
#      scoring of validation/transfer_sourced.py and checked against params/transfer_scores.json
#      (default 0.561 point / 0.443 interval, CLAUDE.md 6.3); the script stops if they differ.
#   2. docs/figures/model_structure_paper.{svg,png}
#      The model structure as shipped after amendment 4: linear equilibrium root entry -> xylem
#      split over 4 stem segments + leaf + panicle (husk + rachis pool) -> phloem from the leaf to
#      brown rice and back to the root; K_cw from measured sorption on surrogate sorbents, not on
#      rice cell walls.
#
#   python validation/report_y2_figures.py            (~10 s)
# =============================================================================
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, HERE)

import matplotlib                      # noqa: E402
matplotlib.use("Agg")

from figstyle import *                 # noqa: E402,F401,F403  (FIGSTYLE v1.2)
from figstyle import (MEDIA, MUTED, PALETTE, MARKERS, LINESTYLES, INK,   # noqa: E402
                      allow_overlap, apply_style, axis_label, new_figure, save_figure)
from matplotlib.patches import FancyBboxPatch                            # noqa: E402

import kim2019_censored as K           # noqa: E402
import literature_params as lp         # noqa: E402
import model_api as api                # noqa: E402

MEDIUM = "paper"
FIG_DIR = os.path.join(HERE, "figures")
DOC_FIG_DIR = os.path.join(ROOT, "docs", "figures")
KIM_NAME = "kim2019_brown_rice_baf_paper"
STRUCT_NAME = "model_structure_paper"
SCORES_JSON = os.path.join(ROOT, "params", "transfer_scores.json")

# the two variants, exactly as validation/transfer_sourced.py runs them
VARIANTS = {
    "redistributed_fit": dict(shoot="redistributed", lipid_loading=False, f_xy_source="fit"),
    "redistributed_lipid": dict(shoot="redistributed", lipid_loading=True),
}
# one colour (and marker) per entity, in PALETTE order, reused in every report figure
COLOR_MAP = {"default": PALETTE[0], "lipid": PALETTE[1], "measured": PALETTE[2]}
MARKER_MAP = {"default": MARKERS[0], "lipid": MARKERS[1], "measured": MARKERS[2]}


# ---------------------------------------------------------------------------
# 1. Kim 2019
# ---------------------------------------------------------------------------
def kim_numbers():
    """Model BAFs, measured bounds and the log10 RMSEs (PFOA not scored, as in kim2019_censored)."""
    import numpy as np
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


def kim_figure(b, preds, scores):
    import numpy as np
    names = list(K.CHAIN)
    xi = np.arange(len(names))
    lo = np.array([b[n][0] for n in names])
    pub = np.array([b[n][1] for n in names])
    hi = np.array([b[n][2] for n in names])
    small = MEDIA[MEDIUM]["small"]

    fig, ax = new_figure("double", aspect=0.48)
    ax.vlines(xi, lo, hi, color=COLOR_MAP["measured"], lw=7, alpha=0.2, zorder=1,
              label="Measured, non-detects anywhere in 0–MDL")
    ax.plot(xi, pub, ls="none", marker=MARKER_MAP["measured"], color=COLOR_MAP["measured"],
            ms=5, zorder=4, label="Measured, published (non-detects = 0)")
    off = 0.18
    ax.plot(xi - off, [preds["redistributed_fit"][n] for n in names], ls="none",
            marker=MARKER_MAP["default"], color=COLOR_MAP["default"], ms=5, zorder=3,
            label="Model, default (redistributed_fit)")
    ax.plot(xi + off, [preds["redistributed_lipid"][n] for n in names], ls="none",
            marker=MARKER_MAP["lipid"], color=COLOR_MAP["lipid"], ms=4.5, zorder=3,
            label="Model, lipid co-loading (redistributed_lipid)")

    ax.set_xticks(xi)
    ax.set_xticklabels([n + ("*" if n not in K.SCORED else "") for n in names])
    for lab, n in zip(ax.get_xticklabels(), names):
        if n not in K.SCORED:
            lab.set_color(MUTED)
    ax.set_xlim(-0.6, len(names) - 0.4)
    ax.set_yscale("log")
    ax.set_ylim(1e-1, 3e3)
    ax.set_ylabel(axis_label("Brown-rice BAF, dry weight", "L kg-1"))
    ax.legend(loc="upper left")

    sd, sl = scores["redistributed_fit"], scores["redistributed_lipid"]
    n = len(K.SCORED)
    txt = (f"log$_{{10}}$ RMSE over {n} compounds (*PFOA not scored),\n"
           f"point / 0–MDL interval:\n"
           f"default  {sd['point']:.3f} / {sd['interval']:.3f}  ({sd['inside']} of {n} inside)\n"
           f"lipid co-loading  {sl['point']:.3f} / {sl['interval']:.3f}  "
           f"({sl['inside']} of {n} inside)")
    ax.text(0.995, 0.03, txt, transform=ax.transAxes, ha="right", va="bottom",
            fontsize=small, linespacing=1.3)
    return save_figure(fig, KIM_NAME, outdir=FIG_DIR)


# ---------------------------------------------------------------------------
# 2. model structure (amendment 4), drawn on a centimetre grid
# ---------------------------------------------------------------------------
C_XYL, C_PHL, C_ENTRY = PALETTE[0], PALETTE[1], PALETTE[2]
LS_XYL, LS_PHL, LS_ENTRY = LINESTYLES[0], LINESTYLES[1], LINESTYLES[2]
FILL_ORGAN, FILL_POOL = "white", "#F2F2F2"


def _text(ax, x, y, s, size, inside=False, **kw):
    t = ax.text(x, y, s, fontsize=size, color=kw.pop("color", INK), linespacing=1.3, **kw)
    if inside:                 # deliberately placed inside a drawn box: exempt from data overlap
        allow_overlap(t)
    return t


def _box(ax, x, y, w, h, title, sub=None, fill=FILL_ORGAN, ls="-"):
    base, small = MEDIA[MEDIUM]["base"], MEDIA[MEDIUM]["small"]
    lw = MEDIA[MEDIUM]["axis"]
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.15",
                                fc=fill, ec=INK, lw=lw, ls=ls, zorder=2))
    cx, cy = x + w / 2, y + h / 2
    if sub:
        two = "\n" in sub
        _text(ax, cx, cy + (0.36 if two else 0.22), title, base, inside=True, ha="center",
              va="center", fontweight="bold", zorder=3)
        _text(ax, cx, cy - (0.28 if two else 0.22), sub, small, inside=True, ha="center",
              va="center", zorder=3)
    else:
        _text(ax, cx, cy, title, base, inside=True, ha="center", va="center",
              fontweight="bold", zorder=3)


def _arrow(ax, p, q, color, ls="-", rad=0.0, head=0.28, width=0.18):
    """Arrow as a Line2D shaft + a Polygon head, so the overlap check sees the drawn geometry.
    `rad` bends it like matplotlib's arc3 (quadratic Bezier, control point off the chord)."""
    import numpy as np
    from matplotlib.patches import Polygon
    p, q = np.asarray(p, float), np.asarray(q, float)
    d = q - p
    c = (p + q) / 2 + rad * np.array([d[1], -d[0]])
    s = np.linspace(0.0, 1.0, 60)[:, None]
    pts = (1 - s) ** 2 * p + 2 * (1 - s) * s * c + s ** 2 * q
    tan = 2 * (q - c)
    tan /= np.hypot(*tan)
    base = q - head * tan
    keep = np.hypot(*(pts - q).T) >= head            # shaft stops where the head begins
    shaft = np.vstack([pts[keep], base])
    ax.plot(shaft[:, 0], shaft[:, 1], color=color, lw=MEDIA[MEDIUM]["line"], ls=ls,
            solid_capstyle="butt", zorder=1.5)
    nrm = np.array([-tan[1], tan[0]]) * width / 2
    ax.add_patch(Polygon([q, base + nrm, base - nrm], closed=True, fc=color, ec="none",
                         zorder=1.6))


def structure_figure():
    base, small = MEDIA[MEDIUM]["base"], MEDIA[MEDIUM]["small"]
    lw = MEDIA[MEDIUM]["line"]
    W = MEDIA[MEDIUM]["widths"]["double"] * 2.54          # 17.78 cm
    H = 14.6
    fig, ax = new_figure("double", aspect=H / W)
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.set_axis_off()

    # --- soil and root (left column) ---
    _box(ax, 0.3, 0.3, 6.0, 1.5, "Soil pore water  $\\mathit{C}_{\\mathrm{w}}^{\\mathrm{o}}(\\mathit{t})$",
         "HYDRUS-1D (Method A) or constant;  $\\mathit{Q}_{\\mathrm{TP}}(\\mathit{t})$",
         fill=FILL_POOL)
    rx, ry, rw, rh = 0.3, 3.3, 6.0, 1.6
    _box(ax, rx, ry, rw, rh, "Root (1)",
         "binding $\\mathit{B}_{1}$;  organ water $\\mathit{\\theta}_{\\mathrm{fw}}$(DVS)")
    _arrow(ax, (1.6, 1.8), (1.6, ry), C_ENTRY, ls=LS_ENTRY)
    _text(ax, 1.9, 2.55, "linear equilibrium entry\n"
          "$\\mathit{\\lambda}_{\\mathrm{eq}}(\\mathit{r}_{\\mathrm{eq}}\\mathit{C}_{\\mathrm{w}}^{\\mathrm{o}}"
          " - \\mathit{C}_{\\mathrm{w},1})$,  $\\mathit{r}_{\\mathrm{eq}}$ fitted", small, va="center")

    # --- xylem trunk and branches ---
    xt = 6.95
    ox, ow = 7.5, 4.3                    # organ column
    nx = ox + ow + 0.3                   # notes column
    yj = ry + rh / 2
    seg_y, seg_h = [3.45, 4.35, 5.25, 6.15], 0.75
    ly, lh = 7.35, 1.75
    hy, hh = 10.0, 1.9
    ax.plot([rx + rw, xt], [yj, yj], color=C_XYL, lw=lw, ls=LS_XYL, solid_capstyle="butt")
    ax.plot([xt, xt], [seg_y[0] + seg_h / 2, hy + hh / 2], color=C_XYL, lw=lw, ls=LS_XYL)
    for k, y in enumerate(seg_y):
        _box(ax, ox, y, ow, seg_h, f"Stem segment {k + 1}")
        _arrow(ax, (xt, y + seg_h / 2), (ox, y + seg_h / 2), C_XYL)
    _text(ax, ox, 2.85, "xylem $\\mathit{Q}_{\\mathrm{TP}}$, loaded at "
          "$\\mathit{f}_{\\mathrm{xy}}\\,\\mathit{C}_{\\mathrm{w},1}$  "
          "($\\mathit{f}_{\\mathrm{xy}}$ fitted per compound)", small, va="center")
    _text(ax, nx, 5.2, "sheath + culm: 0.29 (0.22–0.36) of\ntranspiration, split evenly; each\n"
          "segment keeps the solute its own\ntranspiration deposits (retention 1)",
          small, va="center")

    _box(ax, ox, ly, ow, lh, "Leaf (3)", "green blades: remaining share;\ndead blades kept in the straw")
    _arrow(ax, (xt, ly + lh / 2), (ox, ly + lh / 2), C_XYL)

    # --- panicle frame: husk + rachis pool and brown rice ---
    ax.add_patch(FancyBboxPatch((7.3, 9.7), W - 7.3 - 0.2, 4.6,
                                boxstyle="round,pad=0,rounding_size=0.2", fill=False,
                                ec=MUTED, lw=MEDIA[MEDIUM]["axis"], ls=(0, (4, 2)), zorder=1.2))
    _text(ax, 7.55, 13.9, "Panicle", base, va="center", fontweight="bold")
    _text(ax, 7.55, 13.0, "transpiration share: 0 before heading, 0.21 at DVS 1, 0.07 at DVS 2,\n"
          "deposited in the husk + rachis; no xylem reaches the brown rice", small, va="center")
    _box(ax, ox, hy, ow, hh, "Husk + rachis pool", "terminal; per kg dry", fill=FILL_POOL)
    _arrow(ax, (xt, hy + hh / 2), (ox, hy + hh / 2), C_XYL)
    gx, gw = 13.2, W - 13.2 - 0.45
    _box(ax, gx, hy, gw, hh, "Brown rice (4)", "phloem only; terminal")

    # --- phloem from the leaf ---
    _arrow(ax, (ox + ow, ly + lh * 0.75), (gx + gw * 0.45, hy), C_PHL, ls=LS_PHL, rad=0.25)
    _text(ax, nx, 7.95, "phloem to the grain:\n"
          "$\\mathit{T}_{\\mathrm{C,Ph}}$ × grain dry growth, loaded at\n"
          "$\\mathit{L}_{\\mathrm{Ph}}\\,\\mathit{C}_{\\mathrm{w},3}$ ($\\mathit{L}_{\\mathrm{Ph}}$"
          " fitted); no pH ion trap", small, va="center")
    _arrow(ax, (ox, ly + lh * 0.25), (rx + 1.0, ry + rh), C_PHL, ls=LS_PHL, rad=0.25)
    _text(ax, 3.4, 6.05, "phloem to the root:\n$\\mathit{\\varphi}\\,\\mathit{Q}_{\\mathrm{TP}}$, "
          "$\\mathit{\\varphi}$ = 0.057\n(range 0.014–0.10)", small, va="center")

    # --- binding (every organ) ---
    bx, by, bw, bh = 0.3, 10.55, 6.3, 3.75
    ax.add_patch(FancyBboxPatch((bx, by), bw, bh, boxstyle="round,pad=0,rounding_size=0.2",
                                fc="white", ec=MUTED, lw=MEDIA[MEDIUM]["axis"], zorder=2))
    _text(ax, bx + 0.25, by + bh - 0.4, "Binding in every organ (basis A, fresh wt)", base,
          inside=True, va="center", fontweight="bold", zorder=3)
    _text(ax, bx + 0.25, by + bh - 1.05,
          "$\\mathit{B}_{\\mathit{k}} = \\mathit{\\theta}_{\\mathrm{fw}} + (1 - \\mathit{\\theta}_{\\mathrm{fw}})"
          "(\\mathit{f}_{\\mathrm{prot}}\\mathit{K}_{\\mathrm{prot}} + \\mathit{f}_{\\mathrm{PL}}"
          "\\mathit{K}_{\\mathrm{PL}} + \\mathit{f}_{\\mathrm{cw}}\\mathit{K}_{\\mathrm{cw}})$",
          small, inside=True, va="center", zorder=3)
    _text(ax, bx + 0.25, by + bh - 1.55,
          "$\\mathit{K}_{\\mathrm{cw}}$: one whole-wall value per compound,\n"
          "the geometric mean of measured sorption\n"
          "on peat (Makselon 2019) and plant-derived\n"
          "sorbents (Sörengård 2020); not measured on\n"
          "rice cell walls. PFBA–PFHxA: lower end only;\n"
          "PFHpA, GenX: term removed.",
          small, inside=True, va="top", zorder=3)

    # --- line key and fixed settings ---
    kx, ky = 13.4, 1.55
    for i, (c, ls, t) in enumerate(((C_ENTRY, LS_ENTRY, "root entry"), (C_XYL, LS_XYL, "xylem"),
                                    (C_PHL, LS_PHL, "phloem"))):
        y = ky - i * 0.5
        ax.plot([kx, kx + 0.9], [y, y], color=c, lw=lw, ls=ls)
        _text(ax, kx + 1.15, y, t, small, va="center")
    _text(ax, nx, 2.3, "$\\mathit{\\gamma}_{\\mathit{k}}$ ≈ 0 (no metabolism); air exchange off",
          small, va="center", color=MUTED)
    return save_figure(fig, STRUCT_NAME, outdir=DOC_FIG_DIR)


def main():
    apply_style(MEDIUM)
    b, preds, scores = kim_numbers()
    print(f"{'PFAS':8}{'[lo, published, hi]':>28}{'default':>10}{'lipid':>10}")
    for nm in K.CHAIN:
        lo, pt, hi = b[nm]
        print(f"{nm:8}{f'[{lo:.2f}, {pt:.2f}, {hi:.2f}]':>28}"
              f"{preds['redistributed_fit'][nm]:>10.3g}{preds['redistributed_lipid'][nm]:>10.3g}")
    for v, s in scores.items():
        print(f"{v:22} log10 RMSE point {s['point']:.4f}  interval {s['interval']:.4f}  "
              f"inside {s['inside']}/{len(K.SCORED)}")
    kim_figure(b, preds, scores)
    structure_figure()


if __name__ == "__main__":
    main()
