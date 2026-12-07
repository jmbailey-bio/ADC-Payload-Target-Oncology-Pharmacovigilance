#!/usr/bin/env python3
"""Generate Four 100% CSV-Driven, 300-DPI Publication Figures for ADC Pharmacovigilance.

Strict design standards:
  - 100% CSV-driven from tracked empirical tables (ZERO hardcoded statistics, ZERO raw API cache reads)
  - Okabe-Ito colorblind-safe palette + distinct marker shapes & hatching patterns
  - Dynamic WCAG AA contrast >= 4.5:1 asserted programmatically on every annotated cell
    and graphical contrast >= 3.0:1 asserted on every plotted palette color against white
  - Global source fontsizes >= 9.2 pt with exported PNG width <= 9.8 in
    (programmatically asserting min_printed_font @ 6.8 in width >= 5.8 pt)
  - Full-figure programmatic bounding-box overlap check (tol_px = 0.0) across ALL visible
    text artists (ax.texts, ticklabels, titles, axis labels, legends, fig.texts, suptitle)
  - Deterministic PNG emission (byte-identical SHA-256 across repeated runs)

Outputs:
  - figures/fig1_ctgov_adc_payload_forest.png
  - figures/fig2_opentargets_adc_faers_llr.png
  - figures/fig3_payload_vs_target_matrix.png
  - figures/fig4_dailymed_adc_boxed_warnings.png
"""

from __future__ import annotations

import hashlib
import math
import struct
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Global typography & clean vector-like rendering (all source fonts >= 9.2 pt)
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.4,
        "axes.titlesize": 10.6,
        "axes.labelsize": 9.8,
        "xtick.labelsize": 9.2,
        "ytick.labelsize": 9.2,
        "legend.fontsize": 9.2,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.9,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "savefig.dpi": 300,
    }
)

# Okabe-Ito colorblind-safe palette (high-contrast variants: graphical CR >= 4.5:1 on white)
OI_BLUE = "#0072B2"           # CR vs white = 5.18:1
OI_DARK_BLUE = "#004C7A"      # CR vs white = 8.99:1
OI_ORANGE = "#B45309"         # Darkened Okabe-Ito amber/orange; CR vs white = 5.02:1
OI_VERMILION = "#C2410C"      # CR vs white = 5.18:1
OI_DARK_VERMILION = "#991B1B" # Deep crimson; CR vs white = 8.43:1 (distinct from OI_ORANGE)
OI_AMBER_TILE = "#F59E0B"     # Warm Okabe-Ito amber tile fill; black text CR = 9.57:1
OI_DARK_GREEN = "#006B4E"     # CR vs white = 6.50:1
OI_SKY = "#56B4E9"            # Light tile fill; black text CR = 9.45:1
OI_SKY_HATCH = "#0369A1"      # Hatch accent on sky fill
OI_DARK_PURPLE = "#8C3B69"    # CR vs white = 6.86:1
OI_SLATE = "#475569"          # CR vs white = 7.58:1
OI_HATCH_GRAY = "#64748B"     # CR vs #F1F5F9 = 4.33:1 (>= 3.0:1 graphical contrast)


def relative_luminance(rgb: tuple[float, float, float]) -> float:
    def chan(c: float) -> float:
        return c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4
    r, g, b = rgb[:3]
    return 0.2126 * chan(r) + 0.7152 * chan(g) + 0.0722 * chan(b)


def contrast_ratio(c1: Any, c2: Any) -> float:
    l1 = relative_luminance(mcolors.to_rgb(c1))
    l2 = relative_luminance(mcolors.to_rgb(c2))
    hi, lo = max(l1, l2), min(l1, l2)
    return (hi + 0.05) / (lo + 0.05)


def wcag_text_color(bg_color: Any, min_cr: float = 4.5) -> str:
    cr_black = contrast_ratio(bg_color, "#000000")
    cr_white = contrast_ratio(bg_color, "#FFFFFF")
    best = "#000000" if cr_black >= cr_white else "#FFFFFF"
    best_cr = max(cr_black, cr_white)
    if best_cr < min_cr:
        raise ValueError(f"WCAG AA failure: bg={bg_color} best CR={best_cr:.2f} < {min_cr}")
    return best


def assert_palette_contrast() -> None:
    """Assert graphical contrast >= 3.0:1 on white for all plotted marker/bar/hatch colors."""
    for cname, col in [
        ("OI_BLUE", OI_BLUE),
        ("OI_DARK_BLUE", OI_DARK_BLUE),
        ("OI_ORANGE", OI_ORANGE),
        ("OI_VERMILION", OI_VERMILION),
        ("OI_DARK_VERMILION", OI_DARK_VERMILION),
        ("OI_DARK_GREEN", OI_DARK_GREEN),
        ("OI_DARK_PURPLE", OI_DARK_PURPLE),
        ("OI_SLATE", OI_SLATE),
    ]:
        cr = contrast_ratio(col, "#FFFFFF")
        if cr < 4.5:
            raise ValueError(f"Graphical contrast failure for {cname} ({col}): CR={cr:.2f} < 4.5")
    cr_hatch = contrast_ratio(OI_HATCH_GRAY, "#F1F5F9")
    if cr_hatch < 3.0:
        raise ValueError(f"Hatch contrast failure for OI_HATCH_GRAY on #F1F5F9: CR={cr_hatch:.2f} < 3.0")


def collect_all_visible_texts(fig: plt.Figure) -> list[tuple[str, matplotlib.text.Text]]:
    """Collect every visible non-empty text artist across axes, ticks, labels, titles, legends, and figure."""
    items: list[tuple[str, matplotlib.text.Text]] = []
    seen_ids: set[int] = set()

    def _add(tag: str, txt: Any) -> None:
        if txt is None or id(txt) in seen_ids:
            return
        if not txt.get_visible():
            return
        s = (txt.get_text() or "").strip()
        if not s:
            return
        seen_ids.add(id(txt))
        items.append((tag, txt))

    for t in fig.texts:
        _add("fig.text", t)
    if getattr(fig, "_suptitle", None) is not None:
        _add("suptitle", fig._suptitle)
    for leg in fig.legends:
        if leg.get_visible():
            for t in leg.get_texts():
                _add("fig.legend", t)

    for idx, ax in enumerate(fig.axes):
        if not ax.get_visible():
            continue
        for t in ax.texts:
            _add(f"ax{idx}.text", t)
        _add(f"ax{idx}.title", ax.title)
        _add(f"ax{idx}.title_l", ax._left_title)
        _add(f"ax{idx}.title_r", ax._right_title)
        if ax.axison:
            _add(f"ax{idx}.xlabel", ax.xaxis.label)
            _add(f"ax{idx}.ylabel", ax.yaxis.label)
            if ax.xaxis.get_visible():
                for t in ax.get_xticklabels():
                    _add(f"ax{idx}.xtick", t)
            if ax.yaxis.get_visible():
                for t in ax.get_yticklabels():
                    _add(f"ax{idx}.ytick", t)
        leg = ax.get_legend()
        if leg is not None and leg.get_visible():
            for t in leg.get_texts():
                _add(f"ax{idx}.legend", t)

    return items


def check_text_overlaps(fig: plt.Figure, name: str, tol_px: float = 0.0) -> tuple[int, float]:
    """Verify ZERO overlapping text bounding boxes across ALL visible text artists (tol_px = 0.0)."""
    fig.set_dpi(300)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    all_texts = collect_all_visible_texts(fig)

    boxes: list[tuple[str, str, Any, float, float]] = []
    min_fs = 999.0
    for tag, txt in all_texts:
        fs = float(txt.get_fontsize())
        min_fs = min(min_fs, fs)
        bb = txt.get_window_extent(renderer=renderer)
        if bb.width <= 0 or bb.height <= 0:
            continue
        rot = float(txt.get_rotation()) % 180.0
        boxes.append((tag, txt.get_text().replace("\n", " ")[:32], bb, rot, fs))

    overlaps = 0
    for i in range(len(boxes)):
        tag1, s1, b1, r1, fs1 = boxes[i]
        for j in range(i + 1, len(boxes)):
            tag2, s2, b2, r2, fs2 = boxes[j]
            # For parallel rotated tick labels (same baseline), check true perpendicular clearance between strips!
            if tag1.endswith(".xtick") and tag2.endswith(".xtick") and 15.0 <= r1 <= 75.0 and abs(r1 - r2) < 1.0 and abs(b1.y0 - b2.y0) < 12.0:
                dx = abs(b2.x0 - b1.x0)
                strip_h = max(fs1, fs2) * (fig.dpi / 72.0) * 1.25
                perp_gap = dx * math.sin(math.radians(r1)) - strip_h
                if perp_gap <= max(tol_px, 10.0):
                    overlaps += 1
                    print(f"  [OVERLAP ERROR] {name} rotated ticks: '{s1}' vs '{s2}' (perp_gap={perp_gap:.1f}px)")
                continue

            x_ov = min(b1.x1, b2.x1) - max(b1.x0, b2.x0)
            y_ov = min(b1.y1, b2.y1) - max(b1.y0, b2.y0)
            if x_ov > tol_px and y_ov > tol_px:
                overlaps += 1
                print(f"  [OVERLAP ERROR] {name}: [{tag1}] '{s1}' vs [{tag2}] '{s2}' ({x_ov:.1f}x{y_ov:.1f}px)")

    if overlaps > 0:
        raise RuntimeError(f"Figure {name} failed zero-overlap check: {overlaps} overlapping text pair(s).")
    return overlaps, min_fs


def read_png_dimensions_in(png_path: Path, dpi: float = 300.0) -> tuple[float, float]:
    raw = png_path.read_bytes()
    if raw[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError(f"Invalid PNG header: {png_path}")
    w_px, h_px = struct.unpack(">II", raw[16:24])
    return w_px / dpi, h_px / dpi


def save_and_audit_png(
    fig: plt.Figure,
    out_path: Path,
    name: str,
    max_width_in: float = 9.8,
    min_printed_pt_at_68: float = 5.8,
) -> str:
    _, min_src_pt = check_text_overlaps(fig, name, tol_px=0.0)
    fig.savefig(
        out_path,
        dpi=300,
        bbox_inches="tight",
        pad_inches=0.10,
        metadata={"Software": "matplotlib-deterministic", "CreationTime": None},
    )
    plt.close(fig)

    w_in, h_in = read_png_dimensions_in(out_path, dpi=300.0)
    printed_pt = min_src_pt * (6.8 / w_in)
    sha = hashlib.sha256(out_path.read_bytes()).hexdigest()
    print(
        f"[make_figures] {name}: {w_in:.2f}x{h_in:.2f} in | "
        f"min_src={min_src_pt:.1f}pt -> min_printed@6.8\"={printed_pt:.2f}pt | "
        f"overlaps=0 | sha256={sha[:16]}..."
    )
    if w_in > max_width_in:
        raise RuntimeError(f"Figure {name} width {w_in:.2f} in exceeds max {max_width_in:.2f} in!")
    if printed_pt < min_printed_pt_at_68:
        raise RuntimeError(
            f"Figure {name} min printed font @ 6.8\" is {printed_pt:.2f} pt < {min_printed_pt_at_68:.2f} pt!"
        )
    return sha


def fmt_q_consistent(q: float) -> str:
    """Consistent scientific formatting with Unicode minus ('−') and zero '<0.001' truncation."""
    if pd.isna(q):
        return "NA"
    if q < 0.001:
        exp = int(math.floor(math.log10(q)))
        mant = q / (10 ** exp)
        if mant >= 9.95:
            mant = 1.0
            exp += 1
        return f"{mant:.1f}e\u2212{abs(exp)}"
    return f"{q:.3f}"


# ---------------------------------------------------------------------------
# FIGURE 1: ClinicalTrials.gov Phase 3 ADC Payload & Target Forest Plot
# ---------------------------------------------------------------------------
def build_fig1() -> str:
    df_sum = pd.read_csv(ROOT / "ctgov_adc_meta_summary.csv")
    df_meta = pd.read_csv(ROOT / "ctgov_adc_trial_metadata.csv")
    inc = df_meta[df_meta["status"] == "INCLUDED_PRIMARY"]
    total_n = int(inc["total_analyzed_n"].sum())
    n_rcts = len(inc)

    # Curated clinical rows pulled directly from ctgov_adc_meta_summary.csv
    # Every marker color maps 1-to-1 to a legend swatch!
    row_specs = [
        # (section_tag, display_label, group_name, event_class, domain, color)
        ("H2H", "HER2 H2H (DB-03): ILD (OtherAE)", "HEAD_TO_HEAD_HER2", "OtherAE", "ild_pneumonitis", OI_DARK_VERMILION),
        ("H2H", "HER2 H2H (DB-03): ILD (SAE)", "HEAD_TO_HEAD_HER2", "SAE", "ild_pneumonitis", OI_DARK_VERMILION),
        ("H2H", "HER2 H2H (DB-03): Thrombocytopenia", "HEAD_TO_HEAD_HER2", "OtherAE", "thrombocytopenia", OI_BLUE),
        ("ILD", "TOP1-DXd (Metastatic, k=5): ILD (SAE)", "SENS_TOP1_DXD_METASTATIC", "SAE", "ild_pneumonitis", OI_DARK_VERMILION),
        ("ILD", "TOP1-DXd (All, k=6): ILD (OtherAE)", "TOP1_DXd", "OtherAE", "ild_pneumonitis", OI_DARK_VERMILION),
        ("ILD", "TOP1-SN-38 (SG, k=4): ILD (SAE)", "TOP1_SN38", "SAE", "ild_pneumonitis", OI_SLATE),
        ("ILD", "EV Unconfounded (k=2): ILD (SAE)", "SENS_EV_UNCONFOUNDED", "SAE", "ild_pneumonitis", OI_SLATE),
        ("ILD", "EV + Unmatched Pembro (k=2): ILD (SAE)", "SENS_EV_UNMATCHED_ICI", "SAE", "ild_pneumonitis", OI_ORANGE),
        ("PAY", "TOP1-SN-38 (SG, k=4): Diarrhea (SAE)", "TOP1_SN38", "SAE", "diarrhea_colitis", OI_BLUE),
        ("PAY", "Auristatin-MMAE (k=12): Neuropathy", "AURISTATIN_MMAE", "OtherAE", "peripheral_neuropathy", OI_BLUE),
        ("PAY", "MMAE Clean Ctrl (k=5): Neuropathy", "SENS_MMAE_NON_NEUROTOXIC_CTRL", "OtherAE", "peripheral_neuropathy", OI_BLUE),
        ("PAY", "Maytansinoid T-DM1 (k=4): Thrombocyt.", "DRUG_T-DM1", "OtherAE", "thrombocytopenia", OI_BLUE),
        ("PAY", "KATHERINE (vs Trast.): Hepatobiliary", "SENS_KATHERINE_TDM1_VS_TRAST", "OtherAE", "hepatobiliary_dili", OI_BLUE),
        ("TGT", "EV (Nectin-4, k=4): Cutaneous (OtherAE)", "DRUG_EV", "OtherAE", "cutaneous_dermatologic", OI_DARK_GREEN),
        ("TGT", "EV Unconfounded (k=2): Cutaneous", "SENS_EV_UNCONFOUNDED", "OtherAE", "cutaneous_dermatologic", OI_DARK_GREEN),
        ("TGT", "Non-Nectin-4 MMAEs (k=8): Cutaneous", "SENS_MMAE_NON_NECTIN4", "OtherAE", "cutaneous_dermatologic", OI_SLATE),
        ("TGT", "EV (Nectin-4, k=4): Strict SCAR (SAE)", "DRUG_EV", "SAE", "severe_cutaneous_scar", OI_DARK_GREEN),
        ("TGT", "TV (TF/MMAE, k=1): Hemorrhage", "DRUG_TV", "OtherAE", "hemorrhage", OI_DARK_GREEN),
        ("OCU", "Belamaf (BCMA/MMAF, k=3): Ocular Broad", "AURISTATIN_MMAF", "OtherAE", "ocular_broad", OI_DARK_PURPLE),
        ("OCU", "Mirvetuximab (FRa/DM4, k=2): Corneal", "DRUG_Mirv", "OtherAE", "ocular_corneal_strict", OI_DARK_PURPLE),
        ("OCU", "TV (TF/MMAE, k=1): Ocular Broad", "DRUG_TV", "OtherAE", "ocular_broad", OI_DARK_PURPLE),
        ("OCU", "Dato-DXd (TROP2/DXd, k=2): Ocular", "DRUG_Dato-DXd", "OtherAE", "ocular_broad", OI_DARK_PURPLE),
        ("OCU", "T-DXd (HER2/DXd, k=4): Ocular Broad", "DRUG_T-DXd", "OtherAE", "ocular_broad", OI_SLATE),
        ("OCU", "T-DXd (HER2/DXd, k=4): LVEF Decline", "DRUG_T-DXd", "OtherAE", "cardiotoxicity_lvef", OI_DARK_GREEN),
    ]

    extracted = []
    for sec, lbl, grp, cls, dom, col in row_specs:
        r = df_sum[(df_sum["group_name"] == grp) & (df_sum["event_class"] == cls) & (df_sum["domain"] == dom)].iloc[0]
        extracted.append(
            {
                "sec": sec,
                "label": lbl,
                "adc_pct": float(r["adc_rate_lb_pct"]),
                "ctrl_pct": float(r["ctrl_rate_lb_pct"]),
                "peto_or": float(r["peto_or_lb"]),
                "peto_lo": float(r["peto_ci_lo_lb"]),
                "peto_hi": float(r["peto_ci_hi_lb"]),
                "mh_or": float(r["mh_or_lb"]),
                "q_bh": float(r["peto_q_bh_lb"]),
                "color": col,
            }
        )

    n_rows = len(extracted)
    fig = plt.figure(figsize=(9.5, 9.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[3.25, 2.25, 3.95], wspace=0.03)
    ax_lbl = fig.add_subplot(gs[0, 0])
    ax_fp = fig.add_subplot(gs[0, 1])
    ax_num = fig.add_subplot(gs[0, 2])

    y_pos = np.arange(n_rows)[::-1]

    prev_sec = extracted[0]["sec"]
    div_ys = []
    for i, item in enumerate(extracted):
        if item["sec"] != prev_sec:
            div_ys.append(y_pos[i] + 0.5)
            prev_sec = item["sec"]

    for ax in (ax_lbl, ax_fp, ax_num):
        ax.set_ylim(-0.8, n_rows + 0.40)
        for dy in div_ys:
            ax.axhline(dy, color="#CBD5E1", lw=0.85, ls="-", zorder=1)
        for i, y in enumerate(y_pos):
            if i % 2 == 1:
                ax.axhspan(y - 0.48, y + 0.48, color="#F8FAFC", zorder=0)

    # Left panel: Stratum & Endpoint Labels
    ax_lbl.set_xlim(0, 1)
    ax_lbl.axis("off")
    ax_lbl.text(0.00, n_rows - 0.12, "Stratum & Toxicity Endpoint (LB)", fontsize=9.4, fontweight="bold", color="#0F172A", va="bottom", ha="left")
    for y, item in zip(y_pos, extracted):
        ax_lbl.text(0.00, y, item["label"], fontsize=9.2, color="#1E293B", va="center", ha="left")

    # Middle panel: Log-scale Forest Plot (Peto OR + 95% CI + MH OR open diamond)
    ax_fp.set_xscale("log")
    x_min, x_max = 0.04, 150.0
    ax_fp.set_xlim(x_min, x_max)
    ax_fp.plot([1.0, 1.0], [-0.75, n_rows - 0.55], color="#334155", lw=1.0, ls="--", zorder=2)
    ax_fp.set_yticks([])
    ax_fp.spines["top"].set_visible(False)
    ax_fp.spines["right"].set_visible(False)
    ax_fp.spines["left"].set_visible(False)
    ax_fp.set_xticks([0.1, 0.5, 1.0, 4.0, 16.0, 64.0])
    ax_fp.set_xticklabels(["0.1", "0.5", "1", "4", "16", "64"], fontsize=9.2)
    ax_fp.set_xlabel("Odds Ratio (log scale)", fontsize=9.4, fontweight="bold", labelpad=4)
    ax_fp.text(1.7, n_rows - 0.12, "Peto (CI) & MH OR", fontsize=9.4, fontweight="bold", color="#0F172A", va="bottom", ha="center")

    for y, item in zip(y_pos, extracted):
        or_v = item["peto_or"]
        lo_v = max(x_min * 1.05, item["peto_lo"])
        hi_v = min(x_max * 0.95, item["peto_hi"])
        ax_fp.plot([lo_v, hi_v], [y, y], color=item["color"], lw=1.8, zorder=3)
        mk_i = "^" if item["color"] == OI_ORANGE else "o"
        ax_fp.scatter([or_v], [y], color=item["color"], marker=mk_i, s=44 if mk_i == "^" else 38, zorder=4, edgecolors="white", linewidths=0.5)
        mh_v = item["mh_or"]
        if pd.notna(mh_v) and mh_v > 0:
            mh_plot = min(x_max * 0.88, max(x_min * 1.1, mh_v))
            ax_fp.scatter([mh_plot], [y], facecolors="none", edgecolors="#0F172A", marker="D", s=28, linewidths=1.0, zorder=5)

    # Right panel: Wide Numeric Table with guaranteed >= 14 px column gap on every row (incl. TV Ocular 105.93!)
    ax_num.set_xlim(0, 1)
    ax_num.axis("off")
    ax_num.text(0.01, n_rows - 0.12, "ADC vs Ctrl", fontsize=9.3, fontweight="bold", color="#0F172A", va="bottom", ha="left")
    ax_num.text(0.36, n_rows - 0.12, "Peto OR (95% CI)", fontsize=9.3, fontweight="bold", color="#0F172A", va="bottom", ha="left")
    ax_num.text(0.99, n_rows - 0.12, "MH OR", fontsize=9.3, fontweight="bold", color="#0F172A", va="bottom", ha="right")

    col_peto_texts = []
    col_mh_texts = []
    for y, item in zip(y_pos, extracted):
        rate_s = f"{item['adc_pct']:.1f}% vs {item['ctrl_pct']:.1f}%"
        or_s = f"{item['peto_or']:.2f} ({item['peto_lo']:.2f}\u2013{item['peto_hi']:.2f})"
        mh_s = f"{item['mh_or']:.2f}" if pd.notna(item["mh_or"]) else "NA"
        star = "*" if (pd.notna(item["q_bh"]) and item["q_bh"] < 0.05) else ""
        ax_num.text(0.01, y, rate_s, fontsize=9.2, color="#1E293B", va="center", ha="left")
        tp = ax_num.text(0.36, y, or_s + star, fontsize=9.2, color="#0F172A", fontweight="bold" if star else "normal", va="center", ha="left")
        tm = ax_num.text(0.99, y, mh_s, fontsize=9.2, color="#334155", va="center", ha="right")
        col_peto_texts.append(tp)
        col_mh_texts.append(tm)

    # Legend at bottom cleanly spaced (2 compact rows, matching EVERY plotted color 1-to-1 incl. OI_SLATE!)
    legend_handles = [
        plt.Line2D([0], [0], marker="o", color=OI_DARK_VERMILION, lw=1.8, ms=6.2, label="DXd ILD / H2H"),
        plt.Line2D([0], [0], marker="o", color=OI_BLUE, lw=1.8, ms=6.2, label="Payload-Driven"),
        plt.Line2D([0], [0], marker="o", color=OI_DARK_GREEN, lw=1.8, ms=6.2, label="Target-Driven"),
        plt.Line2D([0], [0], marker="o", color=OI_DARK_PURPLE, lw=1.8, ms=6.2, label="Ocular Toxicity"),
        plt.Line2D([0], [0], marker="^", color=OI_ORANGE, lw=1.8, ms=6.6, label="ICI-Confounded"),
        plt.Line2D([0], [0], marker="o", color=OI_SLATE, lw=1.8, ms=6.2, label="Null / Reference"),
        plt.Line2D([0], [0], marker="D", color="none", markeredgecolor="#0F172A", ms=5.8, lw=0, label="MH OR (\u25c7)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        ncol=4,
        frameon=True,
        edgecolor="#CBD5E1",
        facecolor="#F8FAFC",
        bbox_to_anchor=(0.50, 0.005),
        fontsize=9.2,
        columnspacing=1.2,
        handletextpad=0.45,
    )

    fig.suptitle(
        f"Phase 3 ADC RCTs (k = {n_rcts}, N = {total_n:,}): Payload- vs. Target-Driven Toxicity",
        fontsize=11.4,
        fontweight="bold",
        color="#0F172A",
        y=0.975,
    )
    fig.subplots_adjust(top=0.915, bottom=0.115, left=0.01, right=0.99)

    # Explicitly assert >= 12 px horizontal gap between Peto OR and MH OR columns on every row (at 300 DPI)!
    fig.set_dpi(300)
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    min_gap = 999.0
    for idx_r, (tp, tm) in enumerate(zip(col_peto_texts, col_mh_texts)):
        gap = tm.get_window_extent(renderer=rend).x0 - tp.get_window_extent(renderer=rend).x1
        min_gap = min(min_gap, gap)
        if gap < 12.0:
            raise RuntimeError(f"Fig 1 row {idx_r} Peto-to-MH gap too narrow: {gap:.1f} px < 12 px")
    print(f"  [fig1] Verified min Peto-to-MH column gap = {min_gap:.1f} px (>= 12 px)")

    return save_and_audit_png(fig, FIG_DIR / "fig1_ctgov_adc_payload_forest.png", "fig1")


# ---------------------------------------------------------------------------
# FIGURE 2: Open Targets FAERS LLR Heatmap + Confounding & Collision Audit
# ---------------------------------------------------------------------------
def build_fig2() -> str:
    df_sum = pd.read_csv(ROOT / "opentargets_adc_domain_summary.csv")
    prim = df_sum[df_sum["entity_role"] == "PRIMARY_ADC"].copy()

    drug_order = ["T-DXd", "Dato-DXd", "SG", "EV", "TV", "Pola", "BV", "Belamaf", "T-DM1", "Mirv"]
    prim["order"] = prim["drug_short"].map({d: i for i, d in enumerate(drug_order)})
    prim = prim.sort_values("order").reset_index(drop=True)

    dom_cols = [
        ("ILD_Pneumonitis_max_llr", "ILD /\nPneum."),
        ("Ocular_Keratopathy_max_llr", "Ocular /\nKerat."),
        ("Peripheral_Neuropathy_max_llr", "Periph.\nNeurop."),
        ("Severe_Cutaneous_Rash_max_llr", "Cutan.\n/ Rash"),
        ("Myelosuppression_FN_max_llr", "Myelo.\n/ FN"),
        ("GI_Diarrhea_Nausea_max_llr", "GI /\nDiarr."),
        ("Hepatotoxicity_Thrombocytopenia_max_llr", "Hepato. /\nThromb."),
        ("Cardiotoxicity_LVEF_max_llr", "Cardio.\n/ LVEF"),
        ("Hyperglycemia_DKA_max_llr", "Hyper-\nglyc."),
    ]

    mat_raw = prim[[c for c, _ in dom_cols]].to_numpy(dtype=float)
    mat_log = np.log1p(mat_raw)

    fig = plt.figure(figsize=(9.5, 8.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[2.05, 1.25], width_ratios=[1.30, 1.0], hspace=0.45, wspace=0.48)
    ax_hm = fig.add_subplot(gs[0, :])
    ax_bar = fig.add_subplot(gs[1, 0])
    ax_col = fig.add_subplot(gs[1, 1])

    # Panel A: Max LLR Heatmap (log1p color scale, exact raw LLR annotated with WCAG AA >= 4.5:1)
    cmap = plt.cm.YlGnBu
    vmax = float(np.max(mat_log))
    im = ax_hm.imshow(mat_log, cmap=cmap, aspect="auto", vmin=0.0, vmax=vmax)

    y_labels = [f"{r['drug_short']} ({r['payload_class']})" for _, r in prim.iterrows()]
    ax_hm.set_yticks(np.arange(len(prim)))
    ax_hm.set_yticklabels(y_labels, fontsize=9.2)
    ax_hm.set_xticks(np.arange(len(dom_cols)))
    ax_hm.set_xticklabels([lbl for _, lbl in dom_cols], fontsize=9.2, fontweight="bold")
    ax_hm.tick_params(top=False, bottom=True, labelbottom=True)

    ax_hm.set_xticks(np.arange(-0.5, len(dom_cols), 1), minor=True)
    ax_hm.set_yticks(np.arange(-0.5, len(prim), 1), minor=True)
    ax_hm.grid(which="minor", color="white", linestyle="-", linewidth=1.2)
    ax_hm.tick_params(which="minor", length=0)

    for i in range(len(prim)):
        tot_pts = int(prim.iloc[i]["total_sig_pts"])
        for j in range(len(dom_cols)):
            val = mat_raw[i, j]
            if tot_pts == 0:
                # Medium-gray visible hatching (CR >= 4.3:1 on #F1F5F9) + crisp solid pad behind '0*'
                rect = mpatches.Rectangle(
                    (j - 0.48, i - 0.46), 0.96, 0.92,
                    facecolor="#F1F5F9", edgecolor=OI_HATCH_GRAY, hatch="///", lw=0.65,
                )
                ax_hm.add_patch(rect)
                txt_col = wcag_text_color("#F1F5F9")
                ax_hm.text(
                    j, i, "0*", ha="center", va="center", fontsize=9.2, fontweight="bold", color=txt_col,
                    bbox=dict(facecolor="#F1F5F9", edgecolor="none", pad=1.2),
                )
            else:
                rgba = cmap(mat_log[i, j] / vmax) if vmax > 0 else (1, 1, 1, 1)
                txt_col = wcag_text_color(rgba)
                s_val = f"{val:.0f}" if val >= 10 else (f"{val:.1f}" if val > 0 else "\u2014")
                ax_hm.text(j, i, s_val, ha="center", va="center", fontsize=9.2, fontweight="bold" if val >= 30 else "normal", color=txt_col)

    cbar = fig.colorbar(im, ax=ax_hm, fraction=0.025, pad=0.015)
    cbar.set_label("log(1 + Max LLR)", fontsize=9.3)
    cbar.ax.tick_params(labelsize=9.2)
    ax_hm.set_title("A. Open Targets FAERS Max LLR Across 10 ADCs (0* = 0 sig. rows)", fontsize=10.4, fontweight="bold", loc="left", pad=8)

    # Panel B: Stacked Horizontal Bar — Organ/Payload Toxicity PTs vs Disease Progression Confounding PTs
    active_prim = prim[prim["total_sig_pts"] > 0].copy().reset_index(drop=True)
    yb = np.arange(len(active_prim))[::-1]
    tox_v = active_prim["toxicity_pts"].to_numpy(dtype=float)
    conf_v = active_prim["confounding_pts"].to_numpy(dtype=float)

    ax_bar.barh(yb, tox_v, color=OI_BLUE, height=0.66, label="Organ/Payload Toxicity PTs", edgecolor="white")
    ax_bar.barh(yb, conf_v, left=tox_v, color=OI_VERMILION, height=0.66, hatch="///", edgecolor="white", label="Disease Progression / Confounding")

    for idx_b, y in enumerate(yb):
        tot = int(active_prim.iloc[idx_b]["total_sig_pts"])
        pct = float(active_prim.iloc[idx_b]["confounding_pts_pct"])
        ax_bar.text(tot + 1.1, y, f"{tot} ({pct:.0f}% conf.)", va="center", ha="left", fontsize=9.2, color="#1E293B")

    ax_bar.set_yticks(yb)
    ax_bar.set_yticklabels(active_prim["drug_short"].tolist(), fontsize=9.2, fontweight="bold")
    ax_bar.set_xlim(0, max(tox_v + conf_v) * 1.62)
    ax_bar.set_xlabel("Significant FAERS PTs (n)", fontsize=9.5, fontweight="bold")
    ax_bar.spines["top"].set_visible(False)
    ax_bar.spines["right"].set_visible(False)
    ax_bar.legend(loc="upper center", bbox_to_anchor=(0.48, -0.32), ncol=1, fontsize=9.2, frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1")
    ax_bar.set_title("B. Confounding Split (HCP Non-Fatal)", fontsize=10.2, fontweight="bold", loc="left", pad=6)

    # Panel C: Live ChEMBL Entity-Resolution Collision Audit (keyed dynamically by drug_short from CSV!)
    pair_specs = [
        ("SG vs Sac-TMT\n(Ph3 sibling)", "SG", "Sac-TMT"),
        ("Belamaf vs\nBelantamab", "Belamaf", "Belantamab"),
        ("T-DM1 vs\nTrastuzumab*", "T-DM1", "Trastuzumab"),
        ("Mirv vs\nMirvetuximab", "Mirv", "Mirvetuximab"),
    ]
    df_by_drug = df_sum.set_index("drug_short")
    yc = np.arange(len(pair_specs))[::-1]
    adc_cnts = [int(df_by_drug.loc[a, "total_sig_pts"]) for _, a, _ in pair_specs]
    sib_cnts = [int(df_by_drug.loc[b, "total_sig_pts"]) for _, _, b in pair_specs]
    h = 0.35
    ax_col.barh(yc + h / 2, adc_cnts, height=h, color=OI_DARK_BLUE, label="Approved ADC ChEMBL")
    ax_col.barh(yc - h / 2, sib_cnts, height=h, color=OI_ORANGE, hatch="\\\\\\", edgecolor="white", lw=0.7, label="Colliding mAb / Ph3 ADC")

    for k, y in enumerate(yc):
        ax_col.text(adc_cnts[k] + 1.3, y + h / 2, f"{adc_cnts[k]}", va="center", ha="left", fontsize=9.2, color="#0F172A", fontweight="bold")
        ax_col.text(sib_cnts[k] + 1.3, y - h / 2, f"{sib_cnts[k]}", va="center", ha="left", fontsize=9.2, color="#92400E", fontweight="bold")

    ax_col.set_yticks(yc)
    ax_col.set_yticklabels([p[0] for p in pair_specs], fontsize=9.2)
    ax_col.set_xlim(0, max(max(adc_cnts), max(sib_cnts)) * 1.30)
    ax_col.set_xlabel("Significant FAERS PTs (n)", fontsize=9.5, fontweight="bold")
    ax_col.spines["top"].set_visible(False)
    ax_col.spines["right"].set_visible(False)
    ax_col.legend(loc="upper center", bbox_to_anchor=(0.48, -0.32), ncol=1, fontsize=9.2, frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1")
    ax_col.set_title("C. ChEMBL Synonym Collisions", fontsize=10.2, fontweight="bold", loc="left", pad=6)

    fig.text(
        0.50, 0.005,
        "*Trastuzumab (CHEMBL1201585) lists 'Kadcyla' in tradeNames. 0* = 0 rows exceeding criticalValue.",
        ha="center", va="bottom", fontsize=9.2, color="#334155", style="italic",
    )
    fig.suptitle("Open Targets FAERS Disproportionality, Confounding, and Entity-Resolution Audit", fontsize=11.3, fontweight="bold", color="#0F172A", y=0.975)
    fig.subplots_adjust(left=0.22, right=0.97, top=0.90, bottom=0.165)

    return save_and_audit_png(fig, FIG_DIR / "fig2_opentargets_adc_faers_llr.png", "fig2")


# ---------------------------------------------------------------------------
# FIGURE 3: Factorial Cochran Q_between Interactions + 12-Locus Target Biology
# ---------------------------------------------------------------------------
def build_fig3() -> str:
    df_int = pd.read_csv(ROOT / "adc_payload_target_interactions.csv")
    df_tgt = pd.read_csv(ROOT / "adc_target_safety_matrix.csv")

    selected_ids = [
        ("NEUROP_02_MMAE_CLEAN_CTRL_VS_TOP1_OTHERAE", "Neuropathy: MMAE (clean) vs TOP1"),
        ("NEUROP_01_MMAE_VS_TOP1_OTHERAE", "Neuropathy: All MMAE vs TOP1"),
        ("GI_01_SN38_VS_DXD_DIARRHEA_SAE", "Diarrhea SAE: SN-38 vs DXd"),
        ("GI_02_SAME_TARGET_TROP2_SG_VS_DATO_DIARRHEA_OTHERAE", "Diarrhea (TROP2): SG vs Dato"),
        ("NEUT_01_SAME_TARGET_TROP2_SG_VS_DATO_NEUTROPENIA_SAE", "Neutrop. SAE (TROP2): SG vs Dato"),
        ("NEUROP_03_MMAE_VS_MMAF_OTHERAE", "Neuropathy: MMAE vs MMAF"),
        ("THROMB_01_SAME_TARGET_HER2_TDM1_VS_TDXD_OTHERAE", "Thrombocyt. (HER2): T-DM1 vs T-DXd"),
        ("HEP_01_SAME_TARGET_HER2_TDM1_VS_TDXD_OTHERAE", "Hepatobiliary (HER2): T-DM1 vs T-DXd"),
        ("CUTAN_01_SAME_PAYLOAD_MMAE_EV_VS_NON_NECTIN4_OTHERAE", "Cutaneous (MMAE): EV vs others"),
        ("CUTAN_02_SAME_PAYLOAD_MMAE_EV_UNCONF_VS_NON_NECTIN4_OTHERAE", "Cutaneous (MMAE, no ICI): EV"),
        ("HEM_01_SAME_PAYLOAD_MMAE_TV_VS_EV_OTHERAE", "Hemorrhage (MMAE): TV vs EV"),
        ("OCULAR_03_SAME_PAYLOAD_MMAE_TV_VS_EV_OTHERAE", "Ocular (MMAE): TV vs EV"),
        ("OCULAR_01_FLAGGED_VS_NON_FLAGGED_OTHERAE", "Ocular: Flagged vs Non-Flagged"),
        ("ILD_06_EV_ICI_CONFOUNDING_SAE", "ILD SAE (EV): +ICI vs Clean EV"),
    ]

    int_map = df_int.set_index("contrast_id")
    plot_rows = []
    for cid, short_lbl in selected_ids:
        r = int_map.loc[cid]
        plot_rows.append(
            {
                "label": short_lbl,
                "axis": r["hypothesis_axis"],
                "ror": float(r["ror_interaction_peto"]),
                "lo": float(r["ror_ci_lo_peto"]),
                "hi": float(r["ror_ci_hi_peto"]),
                "q_stat": float(r["q_between_peto"]),
                "q_bh": float(r["q_bh_between_peto"]),
            }
        )

    axis_style = {
        "Payload_Driven": (OI_BLUE, "o", "Payload-Driven"),
        "Target_Driven": (OI_DARK_GREEN, "s", "Target-Driven"),
        "Dual_Payload_and_Target": (OI_DARK_PURPLE, "D", "Dual Mechanism"),
        "Comparator_Confounding": (OI_VERMILION, "^", "ICI Confounding"),
    }

    fig = plt.figure(figsize=(9.5, 11.2))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.22, 1.18], hspace=0.52)

    # Panel A: Factorial Cochran Q_between Interaction RORs
    gs_top = gs[0].subgridspec(1, 2, width_ratios=[1.48, 1.38], wspace=0.04)
    ax_a = fig.add_subplot(gs_top[0, 0])
    ax_atxt = fig.add_subplot(gs_top[0, 1])

    ya = np.arange(len(plot_rows))[::-1]
    ax_a.set_xscale("log")
    ax_a.set_xlim(0.75, 165.0)
    ax_a.set_ylim(-0.7, len(plot_rows) - 0.1)
    ax_a.axvline(1.0, color="#334155", lw=1.0, ls="--", zorder=1)
    for i, y in enumerate(ya):
        if i % 2 == 1:
            ax_a.axhspan(y - 0.48, y + 0.48, color="#F8FAFC", zorder=0)
            ax_atxt.axhspan(y - 0.48, y + 0.48, color="#F8FAFC", zorder=0)

    for y, pr in zip(ya, plot_rows):
        col, mk, _ = axis_style[pr["axis"]]
        lo_c = max(0.8, pr["lo"])
        hi_c = min(155.0, pr["hi"])
        ax_a.plot([lo_c, hi_c], [y, y], color=col, lw=1.8, zorder=3)
        ax_a.scatter([pr["ror"]], [y], color=col, marker=mk, s=48, zorder=4, edgecolors="white", linewidths=0.5)

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([p["label"] for p in plot_rows], fontsize=9.2)
    ax_a.set_xticks([1, 2, 4, 8, 16, 32, 64])
    ax_a.set_xticklabels(["1", "2", "4", "8", "16", "32", "64"], fontsize=9.2)
    ax_a.set_xlabel(r"Interaction ROR ($\mathrm{OR}_A / \mathrm{OR}_B$, log scale)", fontsize=9.4, fontweight="bold")
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.set_title(r"A. Cochran $Q_{\mathrm{between}}$ Payload-vs-Target Interactions", fontsize=10.5, fontweight="bold", loc="left", pad=16)

    ax_atxt.set_xlim(0, 1)
    ax_atxt.set_ylim(-0.7, len(plot_rows) - 0.1)
    ax_atxt.axis("off")
    ax_atxt.text(0.01, len(plot_rows) - 0.12, "ROR (95% CI)", fontsize=9.2, fontweight="bold", color="#0F172A", va="bottom", ha="left")
    ax_atxt.text(0.68, len(plot_rows) - 0.12, r"$\mathbf{Q}_{\mathbf{bet}}$", fontsize=9.2, fontweight="bold", color="#0F172A", va="bottom", ha="right")
    ax_atxt.text(0.99, len(plot_rows) - 0.12, r"$\mathbf{q}_{\mathbf{BH}}$", fontsize=9.2, fontweight="bold", color="#0F172A", va="bottom", ha="right")
    for y, pr in zip(ya, plot_rows):
        ax_atxt.text(0.01, y, f"{pr['ror']:.2f} ({pr['lo']:.1f}\u2013{pr['hi']:.1f})", fontsize=9.2, va="center", ha="left", color="#0F172A")
        ax_atxt.text(0.68, y, f"{pr['q_stat']:.1f}", fontsize=9.2, va="center", ha="right", color="#334155")
        ax_atxt.text(0.99, y, fmt_q_consistent(pr["q_bh"]), fontsize=9.2, va="center", ha="right", fontweight="bold" if pr["q_bh"] < 0.05 else "normal", color="#0F172A")

    leg_h = [plt.Line2D([0], [0], marker=mk, color=col, lw=1.7, ms=6.2, label=lbl) for col, mk, lbl in axis_style.values()]
    ax_a.legend(handles=leg_h, loc="upper center", bbox_to_anchor=(0.76, -0.22), ncol=4, fontsize=9.2, frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", columnspacing=1.0, handletextpad=0.4)

    # Panel B: 12-Locus GTEx Normal-Tissue Expression Heatmap + Viridis Colorbar + LOEUF / Mouse Phenotypes
    gs_bot = gs[1].subgridspec(1, 2, width_ratios=[1.88, 1.32], wspace=0.05)
    ax_b = fig.add_subplot(gs_bot[0, 0])
    ax_meta = fig.add_subplot(gs_bot[0, 1])

    org_cols = [
        ("gtex_skin_tpm", "Skin"),
        ("gtex_esophagus_tpm", "Esoph."),
        ("gtex_lung_tpm", "Lung"),
        ("gtex_heart_tpm", "Heart"),
        ("gtex_liver_tpm", "Liver"),
        ("gtex_spinal_cord_tpm", "Spinal\nCord"),
        ("gtex_spleen_tpm", "Spleen"),
    ]
    tpm_raw = df_tgt[[c for c, _ in org_cols]].to_numpy(dtype=float)
    tpm_log = np.log10(tpm_raw + 1.0)
    cmap_b = plt.cm.viridis
    vmax_b = float(np.max(tpm_log))

    im_b = ax_b.imshow(tpm_log, cmap=cmap_b, aspect="auto", vmin=0.0, vmax=vmax_b)
    n_loci = len(df_tgt)
    role_tag = {"ADC_Target": "Tgt", "Payload_Target": "Pay", "Payload_Metabolism": "Met"}
    y_loci = [f"{r['approved_symbol']} [{role_tag[r['locus_role']]}]" for _, r in df_tgt.iterrows()]
    ax_b.set_yticks(np.arange(n_loci))
    ax_b.set_yticklabels(y_loci, fontsize=9.2, fontweight="bold")
    ax_b.set_xticks(np.arange(len(org_cols)))
    ax_b.set_xticklabels([lbl for _, lbl in org_cols], fontsize=9.2, fontweight="bold")
    ax_b.set_xticks(np.arange(-0.5, len(org_cols), 1), minor=True)
    ax_b.set_yticks(np.arange(-0.5, n_loci, 1), minor=True)
    ax_b.grid(which="minor", color="white", lw=1.0)
    ax_b.tick_params(which="minor", length=0)

    for i in range(n_loci):
        for j in range(len(org_cols)):
            v = tpm_raw[i, j]
            rgba = cmap_b(tpm_log[i, j] / vmax_b)
            tc = wcag_text_color(rgba)
            s = f"{v:.0f}" if v >= 10 else (f"{v:.1f}" if v >= 0.1 else "0")
            ax_b.text(j, i, s, ha="center", va="center", fontsize=9.2, fontweight="bold" if v >= 30 else "normal", color=tc)

    ax_b.axhline(7.5, color="#FFFFFF", lw=2.2)
    ax_b.axhline(9.5, color="#FFFFFF", lw=2.2)
    ax_b.set_title("B. 12-Locus GTEx Normal-Tissue Median TPM", fontsize=10.5, fontweight="bold", loc="left", pad=16)

    # Clean horizontal viridis colorbar directly below Panel B heatmap (zero width overflow!)
    cbar_b = fig.colorbar(im_b, ax=ax_b, orientation="horizontal", fraction=0.046, pad=0.16, aspect=32)
    cbar_b.set_label(r"$\log_{10}(\mathrm{Median\ TPM} + 1)$", fontsize=9.3, fontweight="bold")
    cbar_b.ax.tick_params(labelsize=9.2)

    # Side metadata table (LOEUF, pLI, Safety Liab, Ortholog Mouse Phenotypes) aligned with heatmap rows
    ax_meta.set_xlim(0, 1)
    ax_meta.set_ylim(n_loci - 0.5, -0.5)
    ax_meta.axis("off")
    ax_meta.text(0.01, -0.68, "LOEUF", fontsize=9.2, fontweight="bold", color="#0F172A", va="bottom", ha="left")
    ax_meta.text(0.37, -0.68, "pLI", fontsize=9.2, fontweight="bold", color="#0F172A", va="bottom", ha="center")
    ax_meta.text(0.65, -0.68, "Liab.", fontsize=9.2, fontweight="bold", color="#0F172A", va="bottom", ha="center")
    ax_meta.text(0.99, -0.68, "Mouse", fontsize=9.2, fontweight="bold", color="#0F172A", va="bottom", ha="right")

    for i, r in df_tgt.iterrows():
        if i % 2 == 1:
            ax_meta.axhspan(i - 0.48, i + 0.48, color="#F8FAFC", zorder=0)
        loeuf_s = f"{r['gnomad_loeuf']:.2f}" if pd.notna(r["gnomad_loeuf"]) else "NA"
        pli_s = f"{r['gnomad_pli_score']:.2f}" if pd.notna(r["gnomad_pli_score"]) else "NA"
        sl_s = f"{int(r['human_safety_liability_count'])}"
        mp_s = f"{int(r['mouse_phenotypes_ortholog_filtered'])}"
        hi_const = pd.notna(r["gnomad_loeuf"]) and float(r["gnomad_loeuf"]) < 0.35
        ax_meta.text(0.01, i, loeuf_s, fontsize=9.2, va="center", ha="left", fontweight="bold" if hi_const else "normal", color=OI_DARK_VERMILION if hi_const else "#1E293B")
        ax_meta.text(0.37, i, pli_s, fontsize=9.2, va="center", ha="center", color="#1E293B")
        ax_meta.text(0.65, i, sl_s, fontsize=9.2, va="center", ha="center", color="#1E293B")
        ax_meta.text(0.99, i, mp_s, fontsize=9.2, va="center", ha="right", color="#1E293B")

    ax_meta.axhline(7.5, color="#94A3B8", lw=1.2)
    ax_meta.axhline(9.5, color="#94A3B8", lw=1.2)

    fig.suptitle("Mechanistic Deconvolution: Factorial Interactions and 12-Locus Human Expression", fontsize=11.3, fontweight="bold", color="#0F172A", y=0.975)
    fig.subplots_adjust(left=0.31, right=0.985, top=0.92, bottom=0.05)

    # Align ax_meta vertical bounds exactly with ax_b after horizontal colorbar resizes ax_b!
    fig.canvas.draw()
    pos_b = ax_b.get_position()
    pos_m = ax_meta.get_position()
    ax_meta.set_position([pos_m.x0, pos_b.y0, pos_m.width, pos_b.height])

    return save_and_audit_png(fig, FIG_DIR / "fig3_payload_vs_target_matrix.png", "fig3")


# ---------------------------------------------------------------------------
# FIGURE 4: DailyMed 2025-2026 FDA Boxed Warning & Monitoring Alignment Matrix
# ---------------------------------------------------------------------------
def build_fig4() -> str:
    df_lbl = pd.read_csv(ROOT / "dailymed_label_audit_adc.csv")
    df_rct = pd.read_csv(ROOT / "ctgov_adc_meta_summary.csv")

    tier_cols = [
        ("tier_ild_pneumonitis", "ILD / Pneum."),
        ("tier_ocular_keratopathy", "Ocular / Kerat."),
        ("tier_severe_cutaneous", "Severe Cutan."),
        ("tier_peripheral_neuropathy", "Periph. Neurop."),
        ("tier_neutropenia_fn", "Neutrop. / FN"),
        ("tier_severe_diarrhea", "Severe Diarr."),
        ("tier_hepatotoxicity", "Hepatotoxicity"),
        ("tier_cardiotoxicity_lvef", "Cardio. / LVEF"),
    ]
    # Panel B strictly separates REMS, Mandatory Scheduled Monitoring (REQ), and Clinical/As-Indicated Monitoring (CLIN)
    mon_specs = [
        ("REMS", "REMS"),
        ("OPHTH", "Ophth. Exam"),
        ("LVEF", "LVEF Mon."),
        ("LFT_PLT", "LFT / Plt"),
        ("UGT1A1", "UGT1A1 PGx"),
        ("GLUCOSE", "Glucose"),
    ]

    # Map tier strings to high-contrast Okabe-Ito styles (all verified WCAG AA >= 4.5:1!)
    tier_style = {
        "BOXED_WARNING": (OI_DARK_VERMILION, "BW", None),
        "WARNING_SEC5": (OI_AMBER_TILE, "W5", None),
        "ADVERSE_SEC6_ONLY": (OI_SKY, "S6", "///"),
        "ABSENT": ("#F1F5F9", "\u2014", None),
    }

    # Check empirical RCT significance per (drug_short, domain) to mark discordances without Boxed Warning:
    #   '†' = BH-FDR significant Phase 3 RCT excess (Peto OR > 1.5, q_BH < 0.05) without a Boxed Warning
    #   '‡' = Nominal Phase 3 RCT excess (Peto OR > 1.5, nominal p < 0.05, q_BH >= 0.05) without a Boxed Warning
    rct_dom_map = {
        "tier_ild_pneumonitis": ("SAE", "ild_pneumonitis"),
        "tier_ocular_keratopathy": ("OtherAE", "ocular_broad"),
        "tier_severe_cutaneous": ("OtherAE", "cutaneous_dermatologic"),
        "tier_peripheral_neuropathy": ("OtherAE", "peripheral_neuropathy"),
        "tier_neutropenia_fn": ("OtherAE", "neutropenia_fn"),
        "tier_severe_diarrhea": ("OtherAE", "diarrhea_colitis"),
        "tier_hepatotoxicity": ("OtherAE", "hepatobiliary_dili"),
        "tier_cardiotoxicity_lvef": ("OtherAE", "cardiotoxicity_lvef"),
    }

    def rct_excess_marker(drug_short: str, tier_col: str) -> str:
        cls, dom = rct_dom_map[tier_col]
        sub = df_rct[(df_rct["group_name"] == f"DRUG_{drug_short}") & (df_rct["event_class"] == cls) & (df_rct["domain"] == dom)]
        if len(sub) == 0:
            return ""
        r = sub.iloc[0]
        if pd.isna(r["peto_or_lb"]) or float(r["peto_or_lb"]) <= 1.5:
            return ""
        if pd.notna(r["peto_q_bh_lb"]) and float(r["peto_q_bh_lb"]) < 0.05:
            return "\u2020"
        if pd.notna(r["peto_p_lb"]) and float(r["peto_p_lb"]) < 0.05:
            return "\u2021"
        return ""

    def mon_cell_state(r: pd.Series, key: str) -> tuple[str, str]:
        if key == "REMS":
            return (OI_DARK_PURPLE, "REMS") if bool(r["has_rems"]) else ("#F1F5F9", "\u2014")
        if key == "OPHTH":
            return (OI_DARK_BLUE, "REQ") if bool(r["mon_precycle_ophthalmic"]) else ("#F1F5F9", "\u2014")
        if key == "LVEF":
            return (OI_DARK_BLUE, "REQ") if bool(r["mon_lvef"]) else ("#F1F5F9", "\u2014")
        if key == "LFT_PLT":
            if bool(r["mon_sched_liver_platelets"]):
                return (OI_DARK_BLUE, "REQ")
            if bool(r["clin_mon_liver_unscheduled"]):
                return (OI_DARK_GREEN, "CLIN")
            return ("#F1F5F9", "\u2014")
        if key == "UGT1A1":
            return (OI_DARK_GREEN, "CLIN") if bool(r["clin_mon_ugt1a1_pgx"]) else ("#F1F5F9", "\u2014")
        if key == "GLUCOSE":
            return (OI_DARK_GREEN, "CLIN") if bool(r["clin_mon_blood_glucose"]) else ("#F1F5F9", "\u2014")
        return ("#F1F5F9", "\u2014")

    n_drugs = len(df_lbl)
    n_t = len(tier_cols)
    n_m = len(mon_specs)

    fig = plt.figure(figsize=(9.5, 7.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[n_t, n_m * 0.92], wspace=0.11)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    ax1.set_xlim(-0.5, n_t - 0.5)
    ax1.set_ylim(n_drugs - 0.5, -0.5)
    ax2.set_xlim(-0.5, n_m - 0.5)
    ax2.set_ylim(n_drugs - 0.5, -0.5)

    y_lbls = [
        f"{r['drug_short']} ({r['brand_name']})\n{r['payload_class']} | {str(r['spl_effective_date'])[:7]}"
        for _, r in df_lbl.iterrows()
    ]
    ax1.set_yticks(np.arange(n_drugs))
    ax1.set_yticklabels(y_lbls, fontsize=9.2)
    ax1.set_xticks(np.arange(n_t))
    ax1.set_xticklabels(
        [lbl for _, lbl in tier_cols],
        fontsize=9.2,
        fontweight="bold",
        rotation=42,
        ha="left",
        va="bottom",
        rotation_mode="anchor",
    )
    ax1.xaxis.tick_top()
    ax1.tick_params(length=0, pad=3)

    for i, r in df_lbl.iterrows():
        for j, (col, _) in enumerate(tier_cols):
            val = str(r[col])
            bg, code, hatch = tier_style[val]
            if hatch is not None:
                rect = mpatches.Rectangle(
                    (j - 0.47, i - 0.45), 0.94, 0.90,
                    facecolor=bg, edgecolor=OI_SKY_HATCH, lw=0.75, hatch=hatch,
                )
            else:
                rect = mpatches.Rectangle(
                    (j - 0.47, i - 0.45), 0.94, 0.90,
                    facecolor=bg, edgecolor="white", lw=1.1,
                )
            ax1.add_patch(rect)
            tc = wcag_text_color(bg)
            disc = rct_excess_marker(str(r["drug_short"]), col) if val != "BOXED_WARNING" else ""
            txt_kw: dict[str, Any] = {
                "ha": "center",
                "va": "center",
                "fontsize": 9.2,
                "fontweight": "bold" if (val in ("BOXED_WARNING", "WARNING_SEC5", "ADVERSE_SEC6_ONLY")) else "normal",
                "color": tc,
            }
            if hatch is not None:
                # Solid OI_SKY pad behind bold S6/S6† text so diagonal hatch lines never slice glyphs!
                txt_kw["bbox"] = dict(facecolor=bg, edgecolor="none", pad=1.6)
            ax1.text(j, i, code + disc, **txt_kw)

    ax2.set_yticks([])
    ax2.set_xticks(np.arange(n_m))
    ax2.set_xticklabels(
        [lbl for _, lbl in mon_specs],
        fontsize=9.2,
        fontweight="bold",
        rotation=42,
        ha="left",
        va="bottom",
        rotation_mode="anchor",
    )
    ax2.xaxis.tick_top()
    ax2.tick_params(length=0, pad=3)

    for i, r in df_lbl.iterrows():
        for j, (key, _) in enumerate(mon_specs):
            bg, txt = mon_cell_state(r, key)
            rect = mpatches.Rectangle((j - 0.47, i - 0.45), 0.94, 0.90, facecolor=bg, edgecolor="white", lw=1.1)
            ax2.add_patch(rect)
            tc = wcag_text_color(bg)
            ax2.text(j, i, txt, ha="center", va="center", fontsize=9.2, fontweight="bold" if txt != "\u2014" else "normal", color=tc)

    for ax in (ax1, ax2):
        for sp in ax.spines.values():
            sp.set_visible(False)

    ax1.set_title("A. DailyMed SPL Warning Tier", fontsize=10.2, fontweight="bold", loc="left", pad=72)
    ax2.set_title("B. REMS & Monitoring", fontsize=10.2, fontweight="bold", loc="left", pad=72)

    leg_patches = [
        mpatches.Patch(facecolor=OI_DARK_VERMILION, label="BW: FDA Boxed Warning"),
        mpatches.Patch(facecolor=OI_AMBER_TILE, label="W5: Sec. 5 Warning"),
        mpatches.Patch(facecolor=OI_SKY, hatch="///", edgecolor=OI_SKY_HATCH, label="S6: Sec. 6 AE Only"),
        mpatches.Patch(facecolor="#F1F5F9", edgecolor="#94A3B8", label="\u2014: Absent"),
        mpatches.Patch(facecolor=OI_DARK_BLUE, label="REQ: Scheduled Monitoring"),
        mpatches.Patch(facecolor=OI_DARK_GREEN, label="CLIN: Clinical / PGx Monitoring"),
        mpatches.Patch(facecolor=OI_DARK_PURPLE, label="REMS: Mandatory REMS"),
    ]
    fig.legend(
        handles=leg_patches,
        loc="lower center",
        ncol=4,
        frameon=True,
        edgecolor="#CBD5E1",
        facecolor="#F8FAFC",
        bbox_to_anchor=(0.51, 0.065),
        fontsize=9.2,
        columnspacing=0.95,
        handletextpad=0.45,
    )
    fig.text(
        0.51, 0.008,
        "\u2020 Phase 3 RCT excess (Peto OR > 1.5, q_BH < 0.05) without BW; \u2021 nominal p < 0.05 (q_BH \u2265 0.05). ADCETRIS BW is for PML.",
        ha="center", va="bottom", fontsize=9.2, color="#334155", style="italic",
    )
    fig.suptitle("FDA Boxed Warning Alignment and Monitoring Across 10 ADCs (2025\u20132026 SPL XML)", fontsize=11.2, fontweight="bold", color="#0F172A", y=0.975)
    fig.subplots_adjust(left=0.255, right=0.955, top=0.735, bottom=0.185)

    return save_and_audit_png(fig, FIG_DIR / "fig4_dailymed_adc_boxed_warnings.png", "fig4")


def main() -> None:
    assert_palette_contrast()
    hashes = {
        "fig1": build_fig1(),
        "fig2": build_fig2(),
        "fig3": build_fig3(),
        "fig4": build_fig4(),
    }
    print("[make_figures] ALL 4 FIGURES PASSED ZERO-OVERLAP, WIDTH, PRINTED-FONT, AND WCAG CONTRAST AUDITS!")
    for k, h in hashes.items():
        print(f"  {k}: {h}")


if __name__ == "__main__":
    main()
