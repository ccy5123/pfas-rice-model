#!/usr/bin/env python3
# =============================================================================
# validation/sop_figures.py
# -----------------------------------------------------------------------------
# Procedure diagrams for the field SOP (docs/sop/*.docx), drawn with FIGSTYLE v1.2
# (validation/figstyle.py, the block verbatim) and saved by save_figure() as SVG + 600-dpi PNG
# after its overlap check. Six figures, each one procedure of the sampling checklist
# (docs/rice_sample_processing_KR.md §3):
#
#   1. sop_timeline        when to sample (A; the 5 plant + 4 panicle + 2 root + water/soil rounds)
#   2. sop_plant_flow      one hill from digging to the mill (A-C; the fresh/dry pair -> theta_fw)
#   3. sop_panicle_split   the panicle split step by step (B item 9; husk share, rachis, white:brown)
#   4. sop_root_fraction   root washing and the mass-balanced 3-way fractionation (D item 16; K_cw, K_surf)
#   5. sop_height_bands    the shoot's four height bands (B item 10; the straw's mass weighting)
#   6. sop_exposure        the water and soil samples (I items 29-31)
#
# These are schematics, not data figures: text placed inside a drawn box is exempted from the
# data-overlap check with allow_overlap() (figstyle's documented use), while the text-text check
# stays active. Arrows are a Line2D shaft + a Polygon head -- the same helpers as
# validation/report_y2_figures.py, since FancyArrowPatch's path carries a vertex at the origin
# that the overlap check reads as a filled triangle.
#
# FONT: the labels are Korean, which the FIGSTYLE font candidates (Arial / Liberation Sans /
# DejaVu Sans) do not cover, so font.sans-serif is prepended with a Korean family after
# apply_style(). figstyle.py itself is not touched. Install with: apt-get install -y fonts-nanum
#
#   python validation/sop_figures.py            (~10 s)  -> docs/figures/sop/
# =============================================================================
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

import matplotlib                      # noqa: E402
matplotlib.use("Agg")
import matplotlib as mpl               # noqa: E402
import numpy as np                     # noqa: E402
from matplotlib import font_manager    # noqa: E402
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle  # noqa: E402

from figstyle import (MEDIA, MUTED, PALETTE, INK, LINESTYLES,       # noqa: E402
                      allow_overlap, apply_style, new_figure, save_figure)

FIG_DIR = os.path.join(ROOT, "docs", "figures", "sop")
MEDIUM = "paper"
# drawn at the width the Word document places them at (16.5 cm), so the 8 pt labels are not reduced
WIDTH_IN = 6.5
WIDTH_CM = WIDTH_IN * 2.54

KOREAN_FONTS = ["NanumGothic", "NanumBarunGothic", "Noto Sans CJK KR", "Malgun Gothic",
                "AppleGothic", "UnDotum"]

C_PLANT, C_PANICLE, C_ROOT, C_WATER = PALETTE[0], PALETTE[1], PALETTE[2], PALETTE[4]
C_MODEL = PALETTE[3]
FILL_STEP, FILL_OUT, FILL_NOTE = "white", "#F2F2F2", "#FBFBFB"


def use_korean_font():
    """Prepend an installed Korean family to FIGSTYLE's font list (figstyle.py is not edited)."""
    available = {f.name for f in font_manager.fontManager.ttflist}
    for name in KOREAN_FONTS:
        if name in available:
            mpl.rcParams["font.sans-serif"] = [name] + list(mpl.rcParams["font.sans-serif"])
            for key in ("mathtext.rm", "mathtext.it", "mathtext.bf", "mathtext.sf",
                        "mathtext.cal"):
                mpl.rcParams[key] = name
            return name
    raise SystemExit("No Korean font installed. Run: apt-get install -y fonts-nanum")


# --- drawing helpers (same pattern as validation/report_y2_figures.py) ------------------
def _sz(key):
    return MEDIA[MEDIUM][key]


def _text(ax, x, y, s, size=None, inside=False, **kw):
    t = ax.text(x, y, s, fontsize=size or _sz("base"), color=kw.pop("color", INK),
                linespacing=1.35, **kw)
    if inside:                 # deliberately placed on a drawn shape
        allow_overlap(t)
    return t


def _box(ax, x, y, w, h, title, sub=None, fill=FILL_STEP, ls="-", ec=INK,
         title_size=None, sub_size=None, bold=True):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.12",
                                fc=fill, ec=ec, lw=_sz("axis"), ls=ls, zorder=2))
    cx, cy = x + w / 2, y + h / 2
    ts, ss = title_size or _sz("base"), sub_size or _sz("small")
    if sub:
        # centre the whole (title + sub) block, so a box with many sub lines does not spill out
        n_sub = sub.count("\n") + 1
        line = ss * 1.35 / 72 * 2.54                 # pt -> cm, the figure's data unit
        total = ts / 72 * 2.54 + 0.10 + n_sub * line
        top = cy + total / 2
        _text(ax, cx, top - ts / 72 * 2.54 / 2, title, ts, inside=True, ha="center",
              va="center", fontweight="bold" if bold else "normal", zorder=3)
        _text(ax, cx, top - ts / 72 * 2.54 - 0.10, sub, ss, inside=True, ha="center",
              va="top", zorder=3)
    else:
        _text(ax, cx, cy, title, ts, inside=True, ha="center", va="center",
              fontweight="bold" if bold else "normal", zorder=3)


def _arrow(ax, p, q, color=INK, ls="-", rad=0.0, head=0.22, width=0.15, lw=None):
    """Line2D shaft + Polygon head. `rad` bends it like matplotlib's arc3."""
    p, q = np.asarray(p, float), np.asarray(q, float)
    d = q - p
    c = (p + q) / 2 + rad * np.array([d[1], -d[0]])
    s = np.linspace(0.0, 1.0, 60)[:, None]
    pts = (1 - s) ** 2 * p + 2 * (1 - s) * s * c + s ** 2 * q
    tan = 2 * (q - c)
    tan /= np.hypot(*tan)
    base = q - head * tan
    keep = np.hypot(*(pts - q).T) >= head
    shaft = np.vstack([pts[keep], base]) if keep.any() else np.vstack([p, base])
    ax.plot(shaft[:, 0], shaft[:, 1], color=color, lw=lw or _sz("axis") * 1.6, ls=ls,
            solid_capstyle="butt", zorder=1.5)
    nrm = np.array([-tan[1], tan[0]]) * width / 2
    ax.add_patch(Polygon([q, base + nrm, base - nrm], closed=True, fc=color, ec="none",
                         zorder=1.6))


def _canvas(height_cm, width_cm=WIDTH_CM):
    fig, ax = new_figure(width_cm / 2.54, aspect=height_cm / width_cm)
    ax.set_xlim(0, width_cm)
    ax.set_ylim(0, height_cm)
    ax.set_axis_off()
    return fig, ax


def _save(fig, name):
    """FIGSTYLE save (SVG + 600 dpi PNG) plus a 200-dpi copy for embedding in the Word document
    (the 600-dpi file is 3900 px wide and some renderers drop it)."""
    out = save_figure(fig, name, outdir=FIG_DIR)
    doc_dir = os.path.join(FIG_DIR, "doc")
    os.makedirs(doc_dir, exist_ok=True)
    fig.savefig(os.path.join(doc_dir, f"{name}.png"), dpi=200)
    return out


def _tag(ax, x, y, s, color=C_MODEL):
    """A small right-hand note saying which model input the step closes."""
    return _text(ax, x, y, s, _sz("small"), ha="left", va="center", color=color)


# ---------------------------------------------------------------------------
# 1. when to sample
# ---------------------------------------------------------------------------
STAGES = [("이앙", 0.0), ("분얼\n중기", 1.0), ("유수\n형성기", 2.0), ("출수기\n(50 %)", 3.0),
          ("등숙\n10일", 4.0), ("등숙\n20일", 5.0), ("등숙\n30일", 6.0), ("성숙기\n수확", 7.0)]

LANES = [
    ("식물 전 기관  S1–S5", C_PLANT, [1, 2, 3, 5, 7], "뿌리·잎몸·잎집+稈·이삭, 생중량+건물중"),
    ("이삭 기관 분리  P1–P4", C_PANICLE, [4, 5, 6, 7], "왕겨 / 현미 / 이삭축 각각 PFAS"),
    ("뿌리 3분획  R1–R2", C_ROOT, [2, 7], "표면 / 세포벽 / 막, 질량 수지"),
    ("논물·공극수  W", C_WATER, "every", "7–10일 간격 + 관개·낙수 전후"),
    ("토양 깊이별  G1–G3", MUTED, [0, 2.5, 7], "이앙 전 · 중간낙수 전 · 수확 후"),
]


def fig_timeline():
    H = 10.2
    fig, ax = _canvas(H)
    x0, x1 = 4.35, WIDTH_CM - 0.25
    def X(s):
        return x0 + (x1 - x0) * s / 7.0

    # stage axis
    y_ax = H - 1.55
    ax.plot([x0, x1], [y_ax, y_ax], color=INK, lw=_sz("axis"), zorder=1)
    for name, s in STAGES:
        ax.plot([X(s), X(s)], [y_ax, y_ax + 0.16], color=INK, lw=_sz("axis"), zorder=1)
        _text(ax, X(s), y_ax + 0.30, name, _sz("small"), ha="center", va="bottom")
    _text(ax, x0 - 0.2, y_ax, "생육단계", _sz("base"), ha="right", va="center",
          fontweight="bold")

    # lanes
    top = y_ax - 0.75
    lane_h = 1.18
    for i, (label, color, marks, note) in enumerate(LANES):
        yc = top - i * lane_h
        ax.add_patch(Rectangle((x0 - 0.12, yc - 0.42), x1 - x0 + 0.24, 0.84,
                               fc=FILL_OUT if i % 2 == 0 else "white", ec="none", zorder=0))
        _text(ax, x0 - 0.3, yc + 0.17, label, _sz("small"), ha="right", va="center",
              fontweight="bold", color=color)
        _text(ax, x0 - 0.3, yc - 0.21, note, _sz("small"), ha="right", va="center",
              color=MUTED)
        if marks == "every":
            xs = np.linspace(X(0.15), X(6.9), 14)
            ax.plot(xs, [yc] * len(xs), ls="none", marker="|", ms=_sz("marker") * 1.5,
                    mew=_sz("axis") * 1.6, color=color, zorder=2)
        else:
            for s in marks:
                ax.plot([X(s)], [yc], ls="none", marker="o", ms=_sz("marker"),
                        mfc=color, mec=color, zorder=2)

    # water events
    y_ev = top - len(LANES) * lane_h - 0.18
    for s, name in ((2.6, "중간낙수"), (6.5, "낙수")):
        ax.plot([X(s), X(s)], [y_ev + 0.18, y_ax], color=MUTED, lw=_sz("axis"),
                ls=LINESTYLES[3], zorder=0)
        _text(ax, X(s), y_ev, name, _sz("small"), ha="center", va="top", color=MUTED)

    _text(ax, 0.1, 0.95, "회차 기호(S1–S5, P1–P4, R1–R2, W, G1–G3)는 기록지의 시료 번호에 그대로 쓴다. "
                         "날짜는 생육단계 이름과 따로 적는다 (SOP 5.1).",
          _sz("small"), ha="left", va="center")
    _text(ax, 0.1, 0.42, "반복은 회차마다 독립 3반복 이상(소구 다른 위치). 보호구 포기는 제외하고, "
                         "채취 자리는 보호구 예비 포기로 보식한다.",
          _sz("small"), ha="left", va="center")
    return _save(fig, "sop_timeline")


# ---------------------------------------------------------------------------
# 2. one hill: digging to the mill
# ---------------------------------------------------------------------------
def fig_plant_flow():
    H = 12.2
    fig, ax = _canvas(H)
    w, h = 5.0, 1.30
    xl, xr = 0.55, WIDTH_CM - 5.55
    xc = (xl + xr) / 2

    y = H - 1.45
    _box(ax, xc, y, w, h, "① 포기 굴취",
         "흙 블록 폭 × 길이 × 깊이를 기록\n(예: 30 × 17.5 × 20 cm)")
    y2 = y - 1.95
    _box(ax, xl, y2, w, h, "② 뿌리", "흙 블록에서 분리", fill=FILL_STEP, ec=C_ROOT)
    _box(ax, xr, y2, w, h, "② 지상부", "높이 구간 절단(그림 5) 뒤 기관 분리", ec=C_PLANT)
    _arrow(ax, (xc + 0.25, y), (xl + w / 2 + 0.9, y2 + h))
    _arrow(ax, (xc + w - 0.25, y), (xr + w / 2 - 0.9, y2 + h))

    y3 = y2 - 1.95
    _box(ax, xl, y3, w, h, "③ 세척", "흐르는 물 → 체 눈금·횟수 기록\n물기 처리 방법도 적는다",
         ec=C_ROOT)
    _box(ax, xr, y3, w, h, "③ 기관 분리",
         "잎몸(녹색/고사/탈락) · 잎집+稈 · 이삭\n이삭은 그림 3으로", ec=C_PLANT)
    _arrow(ax, (xl + w / 2, y2), (xl + w / 2, y3 + h))
    _arrow(ax, (xr + w / 2, y2), (xr + w / 2, y3 + h))

    y4 = y3 - 1.75
    _box(ax, xl, y4, xr + w - xl, 1.15, "④ 생중량 즉시 칭량  (기관마다)",
         "분리 직후 10분 안에. 저울 정밀도와 채취 시각을 함께 적는다", fill="#EAF3FA")
    _arrow(ax, (xl + w / 2, y3), (xl + w / 2, y4 + 1.15))
    _arrow(ax, (xr + w / 2, y3), (xr + w / 2, y4 + 1.15))

    y5 = y4 - 1.75
    _box(ax, xl, y5, xr + w - xl, 1.15, "⑤ 건조 → 건물중 칭량",
         "PFAS용: 동결건조 (-80 °C) · 생장용: 오븐 80 °C 항량까지. 하나로 정해 기록")
    _arrow(ax, (xc + w / 2, y4), (xc + w / 2, y5 + 1.15))

    y6 = y5 - 1.70
    _box(ax, xl, y6, w * 1.12, 1.10, "⑥ θ_fw 계산",
         "(생중량 - 건물중) / 생중량", fill="#EAF3FA")
    _box(ax, xr - 0.45, y6, w * 1.12, 1.10, "⑥ 분쇄 → 분석",
         "PFAS (동결건조 분말) · 질소/조성", fill="#EAF3FA")
    _arrow(ax, (xl + w * 0.56, y5), (xl + w * 0.56, y6 + 1.10))
    _arrow(ax, (xr + w * 0.56 - 0.45, y5), (xr + w * 0.56 - 0.45, y6 + 1.10))

    # right-hand model tags
    xt = xr + w + 0.30
    _tag(ax, xt, y2 + h / 2, "뿌리 질량의\n채취 깊이 기록")
    _tag(ax, xt, y3 + h / 2, "고사·탈락 잎몸\n→ 수확 연산자")
    _tag(ax, xt, y4 + 0.58, "θ_fw 앵커")
    _tag(ax, xt, y6 + 0.55, "기관 조성 f_prot")

    _text(ax, 0.55, 0.42, "④와 ⑤는 같은 시료 번호로 묶어야 θ_fw가 그 생육단계의 값이 된다. "
                          "한쪽만 있으면 모델에 쓸 수 없다.",
          _sz("small"), ha="left", va="center")
    return _save(fig, "sop_plant_flow")


# ---------------------------------------------------------------------------
# 3. the panicle, split step by step
# ---------------------------------------------------------------------------
def fig_panicle_split():
    H = 10.6
    fig, ax = _canvas(H)
    w, h = 4.25, 1.22
    xa, xb = 0.5, 5.35
    xc = 10.2

    y1 = H - 1.35
    _box(ax, xa, y1, w, h, "이삭 (전체)", "채취 직후 생중량", ec=C_PANICLE)

    y2 = y1 - 1.85
    _box(ax, xa, y2, w, h, "이삭축 (rachis)", "따로 칭량 — 필수", fill="#FDF1E3", ec=C_PANICLE)
    _box(ax, xb, y2, w, h, "정조 (rough rice)", "임실 / 불임을 세어 따로", ec=C_PANICLE)
    _arrow(ax, (xa + w / 2, y1), (xa + w / 2, y2 + h), color=C_PANICLE)
    _arrow(ax, (xa + w - 0.35, y1 + 0.25), (xb + w / 2 - 0.6, y2 + h), color=C_PANICLE, rad=-0.08)

    y3 = y2 - 1.85
    _box(ax, xb, y3, w, h, "왕겨 (husk)", "칭량 + PFAS 분석", fill="#FDF1E3", ec=C_PANICLE)
    _box(ax, xc, y3, w, h, "현미 (brown rice)", "칭량 + PFAS 분석", fill="#EAF3FA", ec=C_PANICLE)
    _arrow(ax, (xb + w / 2 - 0.8, y2), (xb + w / 2, y3 + h), color=C_PANICLE, rad=0.05)
    _arrow(ax, (xb + w / 2 + 0.8, y2), (xc + w / 2, y3 + h), color=C_PANICLE, rad=-0.07)

    y4 = y3 - 1.85
    _box(ax, xc, y4, w, h, "백미 + 쌀겨", "제현·도정 조건과 무게를 둘 다", ec=C_PANICLE)
    _arrow(ax, (xc + w / 2, y3), (xc + w / 2, y4 + h), color=C_PANICLE)

    # model tags
    _tag(ax, xa, y2 - 0.52, "→ 이삭축 비율 (출처 없음)")
    _tag(ax, xb - 0.1, y3 - 0.52, "→ 왕겨 비율 h(t)")
    _text(ax, xc + w / 2, y3 + h + 0.48, "→ 모델의 낟알", _sz("small"), ha="center",
          va="bottom", color=C_MODEL)
    _tag(ax, xc - 0.1, y4 - 0.52, "→ 백미 : 현미 (0.88 가정)")

    _box(ax, xa, 0.45, w * 2.05, 2.15, "단계마다 반드시 남기는 것",
         "· 건물중 (기관마다 따로)\n· 채취 회차 P1–P4와 생육단계\n"
         "· 도정 기계·시간·수분", fill=FILL_NOTE, bold=True)
    _text(ax, xb + w + 0.75, 1.52,
          "왕겨·이삭축은 모델에서 물관이 실어 온 PFAS가 머무는 말단 풀이고,\n"
          "현미는 사부로만 채워진다. 그래서 왕겨를 버리면 이 구조를\n"
          "시험할 수 없다. 등숙 중 3-4회(P1-P4) 반복해야 시기가 잡힌다.\n\n"
          "이삭축은 지금 물리적 범위 0-1을 그대로 돌리고 있다.\n"
          "따로 칭량하는 것만으로 레포에서 가장 넓은 미출처 범위가 닫힌다.",
          _sz("small"), ha="left", va="center")
    return _save(fig, "sop_panicle_split")


# ---------------------------------------------------------------------------
# 4. root: washing and the mass-balanced 3-way fractionation
# ---------------------------------------------------------------------------
def fig_root_fraction():
    H = 10.3
    fig, ax = _canvas(H)
    w, h = 4.6, 1.25

    y1 = H - 1.3
    _box(ax, 0.6, y1, w * 1.25, h, "세척한 뿌리 시료", "생중량 W0 기록", ec=C_ROOT)
    _box(ax, 10.3, y1, w * 1.3, h, "대조: 미분획 뿌리", "같은 포기의 절반을 그대로 분석",
         fill=FILL_NOTE, ec=MUTED, ls=LINESTYLES[1])
    _arrow(ax, (0.6 + w * 1.25, y1 + h / 2), (10.3, y1 + h / 2), color=MUTED,
           ls=LINESTYLES[1])
    _text(ax, 8.4, y1 + h / 2 + 0.38, "둘로 나눔", _sz("small"), ha="center", va="bottom",
          color=MUTED)

    xs = [0.6, 5.9, 11.2]
    y2 = y1 - 2.6
    top2 = y2 + h * 1.35
    specs = [
        ("① 표면 흡착", "탈착액로 벗겨낸 분획\n(시약·시간은 팀이 정해 기록)", "#FDF1E3", "→ K_surf"),
        ("② 세포벽", "알코올 불용성 잔사 (AIR)", "#E9F6F0", "→ K_cw"),
        ("③ 막 · 세포내", "남은 심플라스트 분획", "#EAF3FA", "→ K_PL"),
    ]
    # distribution bus: one stem down from the root box, then a short arrow into each fraction
    y_bus = top2 + 0.55
    ax.plot([0.6 + w * 0.62, 0.6 + w * 0.62], [y1, y_bus], color=C_ROOT,
            lw=_sz("axis") * 1.6, zorder=1.5)
    ax.plot([xs[0] + w / 2, xs[-1] + w / 2], [y_bus, y_bus], color=C_ROOT,
            lw=_sz("axis") * 1.6, zorder=1.5)
    for x, (t, s, fc, tagtxt) in zip(xs, specs):
        _box(ax, x, y2, w, h * 1.35, t, s, fill=fc, ec=C_ROOT)
        _arrow(ax, (x + w / 2, y_bus), (x + w / 2, top2), color=C_ROOT, head=0.20)
        _text(ax, x + w - 0.1, y2 - 0.45, tagtxt, _sz("small"), ha="right", va="center",
              color=C_MODEL, fontweight="bold")

    y3 = y2 - 2.35
    _box(ax, 0.6, y3, WIDTH_CM - 1.2, h * 1.2,
         "분획마다 질량과 PFAS 양을 둘 다 단다",
         "질량 수지: W1 + W2 + W3 = W0, 손실은 기록    ·    "
         "물질 수지: PFAS1 + PFAS2 + PFAS3 = 미분획 뿌리의 PFAS",
         fill="#EAF3FA")
    for x in xs:
        _arrow(ax, (x + w / 2, y2), (x + w / 2, y3 + h * 1.2), color=C_ROOT)

    _text(ax, 0.6, 3.00,
          "왜 수지를 맞춰야 하는가: 지금 모델이 뿌리 PFAS 가운데 세포벽에 두는 몫은 0.003–0.11인데,\n"
          "발표된 세포 하 분획 자료는 0.29–0.72다 (5–200배). 세포벽을 과소평가한 것인지,\n"
          "분획할 때 표면·막의 PFAS가 세포벽에 섞인 것인지 수지 없이는 구분되지 않는다.",
          _sz("small"), ha="left", va="center")
    _text(ax, 0.6, 1.25,
          "철·망간 피막은 어느 기존 연구도 제거하지 않았다. 제거 전후를 모두 분석하면 기존 자료와도 비교된다.",
          _sz("small"), ha="left", va="center", color=MUTED)
    return _save(fig, "sop_root_fraction")


# ---------------------------------------------------------------------------
# 5. the shoot's four height bands
# ---------------------------------------------------------------------------
def fig_height_bands():
    H = 9.6
    fig, ax = _canvas(H)
    xg = 3.1                      # ground level x of the culm
    y0 = 1.25                     # ground level
    scale = (H - 2.6) / 90.0      # cm of figure per cm of plant height

    def Y(cm):
        return y0 + cm * scale

    # ground
    ax.plot([0.6, 7.2], [y0, y0], color=INK, lw=_sz("axis") * 1.8, zorder=1)
    _text(ax, 0.7, y0 - 0.33, "지면", _sz("small"), ha="left", va="top", color=MUTED)

    # culm + leaves (schematic)
    for dx in (-0.22, 0.0, 0.22):
        ax.plot([xg + dx, xg + dx * 2.2], [y0, Y(78)], color=C_PLANT, lw=_sz("axis") * 1.5,
                zorder=2)
    rng = np.random.default_rng(3)
    for hcm in (14, 26, 34, 46, 54, 64, 70):
        side = 1 if hcm % 4 else -1
        tip = np.array([xg + side * (0.9 + 0.35 * rng.random()), Y(hcm + 9)])
        ax.plot([xg, tip[0]], [Y(hcm), tip[1]], color=C_PLANT, lw=_sz("axis") * 1.2, zorder=2)
    # panicle
    ax.plot([xg + 0.45, xg + 0.62], [Y(78), Y(88)], color=C_PANICLE, lw=_sz("axis") * 1.8,
            zorder=2)
    for k in range(6):
        ax.plot([xg + 0.47 + 0.03 * k, xg + 0.47 + 0.03 * k + (0.3 if k % 2 else -0.26)],
                [Y(79 + 1.6 * k), Y(82 + 1.6 * k)], color=C_PANICLE, lw=_sz("axis"), zorder=2)
    _text(ax, xg + 1.15, Y(86), "이삭 → 그림 3", _sz("small"), inside=True, ha="left",
          va="center", color=C_PANICLE)

    # bands
    edges = [0, 20, 40, 60, 90]
    names = ["0-20 cm", "20-40 cm", "40-60 cm", "60 cm 이상"]
    for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
        ax.add_patch(Rectangle((0.6, Y(lo)), 6.6, Y(hi) - Y(lo), fc=FILL_OUT if i % 2 == 0
                               else "white", ec=MUTED, lw=_sz("axis") * 0.7, zorder=0))
        _text(ax, 1.0, (Y(lo) + Y(hi)) / 2, names[i], _sz("small"), inside=True,
              ha="left", va="center", fontweight="bold")
        _text(ax, 5.0, (Y(lo) + Y(hi)) / 2, f"B{i + 1}", _sz("small"), inside=True,
              ha="left", va="center", color=C_PLANT, fontweight="bold")

    # what to record
    _box(ax, 8.0, 5.05, WIDTH_CM - 8.6, 3.90, "구간마다 기록하는 것",
         "· 절단 높이 (지면 기준, 실제 절단한 값)\n"
         "· 구간 건물중  ← 짚 농도의 가중치\n"
         "· 구간 생중량\n"
         "· 잎몸을 구간에 포함했는지 여부\n"
         "· 구간별 PFAS 농도", fill=FILL_NOTE)
    _box(ax, 8.0, 0.95, WIDTH_CM - 8.6, 3.60, "모델이 쓰는 방식",
         "짚 농도 = Σ(구간 농도 × 구간 건물중) / Σ 구간 건물중\n\n"
         "지금은 구간 무게가 없어 다른 논문의\n층별 프로파일을 빌려 쓴다. 이 표가 그것을 대체한다.",
         fill="#EAF3FA")
    return _save(fig, "sop_height_bands")


# ---------------------------------------------------------------------------
# 6. the exposure side: water and soil
# ---------------------------------------------------------------------------
def fig_exposure():
    H = 9.8
    fig, ax = _canvas(H)
    xl, xr = 0.6, 9.5
    y_surf = H - 2.0            # water surface
    y_soil = y_surf - 1.05      # soil surface
    y_pan = y_soil - 3.05       # plough pan top
    y_bot = 1.0

    # layers
    ax.add_patch(Rectangle((xl, y_soil), xr - xl, y_surf - y_soil, fc="#EAF3FA",
                           ec=MUTED, lw=_sz("axis") * 0.8, zorder=0))
    ax.add_patch(Rectangle((xl, y_pan), xr - xl, y_soil - y_pan, fc="#F4EFE6",
                           ec=MUTED, lw=_sz("axis") * 0.8, zorder=0))
    ax.add_patch(Rectangle((xl, y_pan - 0.42), xr - xl, 0.42, fc="#DCD3C4",
                           ec=MUTED, lw=_sz("axis") * 0.8, zorder=0))
    ax.add_patch(Rectangle((xl, y_bot), xr - xl, y_pan - 0.42 - y_bot, fc="#F8F5F0",
                           ec=MUTED, lw=_sz("axis") * 0.8, zorder=0))

    _text(ax, xl + 0.18, (y_surf + y_soil) / 2, "담수 (논물)", _sz("small"), inside=True,
          ha="left", va="center", color=C_WATER, fontweight="bold")
    _text(ax, xl + 0.18, y_soil - 0.45, "작토층", _sz("small"), inside=True, ha="left",
          va="center", fontweight="bold")
    _text(ax, xl + 0.18, y_pan - 0.21, "쟁기바닥층", _sz("small"), inside=True, ha="left",
          va="center", fontweight="bold")
    _text(ax, xl + 0.18, (y_pan - 0.42 + y_bot) / 2, "그 아래", _sz("small"), inside=True,
          ha="left", va="center", fontweight="bold")

    # 1) ponded water grab
    _arrow(ax, (3.0, y_surf + 1.15), (3.0, y_surf - 0.25), color=C_WATER)
    _text(ax, 3.0, y_surf + 1.25, "① 논물 채수", _sz("small"), ha="center", va="bottom",
          color=C_WATER, fontweight="bold")

    # 2) pore-water cylinder
    cx = 5.4
    for dx in (-0.42, 0.42):
        ax.plot([cx + dx, cx + dx], [y_surf + 0.85, y_soil - 1.35], color=INK,
                lw=_sz("axis") * 1.4, zorder=2)
    ax.plot([cx - 0.42, cx + 0.42], [y_surf + 0.85, y_surf + 0.85], color=INK,
            lw=_sz("axis") * 1.4, zorder=2)
    _text(ax, cx, y_surf + 1.25, "② 공극수", _sz("small"), ha="center", va="bottom",
          color=C_WATER, fontweight="bold")

    # 3) depth cores
    for i, (yc, lab) in enumerate(((y_soil - 0.5, "G-a"), (y_pan - 0.21, "G-b"),
                                   (y_pan - 1.25, "G-c"))):
        ax.plot([7.6, 8.9], [yc, yc], color=INK, lw=_sz("axis") * 1.4, zorder=2)
        _text(ax, 8.98, yc, lab, _sz("small"), inside=True, ha="left", va="center",
              fontweight="bold")
    _text(ax, 8.25, y_soil + 0.30, "③ 깊이별 토양", _sz("small"), inside=True,
          ha="center", va="bottom", fontweight="bold")

    # 4) percolation
    for dx in (0.0, 0.7):
        _arrow(ax, (1.55 + dx, y_soil - 0.25), (1.55 + dx, y_pan - 0.75), color=MUTED,
               ls=LINESTYLES[1], head=0.18, width=0.12)
    _text(ax, 1.9, y_pan - 0.95, "④ 침투", _sz("small"), inside=True, ha="center",
          va="top", color=MUTED, fontweight="bold")

    # right-hand panel
    _box(ax, 10.2, 2.75, WIDTH_CM - 10.8, H - 3.1, "채취 항목과 이유",
         "① 논물: 7–10일 간격, 관개·낙수 전후.\n"
         "    관개수 유입도 같이 (유입이 노출원)\n\n"
         "② 공극수: PVC 원통을 박고 2일 뒤 고인 물\n"
         "    500 mL를 0.45 μm로 여과\n\n"
         "③ 토양: 작토층 / 쟁기바닥층 / 그 아래.\n"
         "    이앙 전 · 중간낙수 전 · 수확 후 (G1–G3)\n\n"
         "④ 침투: 일 단위 감수심 (논물 수위 기록)\n\n"
         "⑤ 전구물질: 토양·물에서 TOP assay 1회",
         fill=FILL_NOTE)

    _text(ax, 0.6, 0.45,
          "단쇄 5물질(PFBA, PFHxA, PFHpA, PFOA, PFBS)은 현장 토양이 허용하는 어떤 Kd로도 "
          "수확 후 토양 농도가 설명되지 않는다.\n①–⑤가 그 판정을 가능하게 하는 자료다. "
          "식물만 채취하면 닫히지 않는다.",
          _sz("small"), ha="left", va="center")
    return _save(fig, "sop_exposure")


def main():
    apply_style(MEDIUM)
    name = use_korean_font()
    print(f"[sop_figures] Korean font: {name}")
    for fn in (fig_timeline, fig_plant_flow, fig_panicle_split, fig_root_fraction,
               fig_height_bands, fig_exposure):
        fn()


if __name__ == "__main__":
    main()
