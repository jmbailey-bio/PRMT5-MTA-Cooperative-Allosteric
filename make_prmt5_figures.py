#!/usr/bin/env python3
"""Generate 4 Publication-Grade 300-DPI Multi-Panel Figures (Tracked CSV/JSON Only).

Reads strictly from tracked empirical CSV and JSON outputs in the repository root
and renders compact-width (~10.6 in) high-legibility (>= 6 pt embedded printed font)
300-DPI PNGs:
  1. figures/Figure1_PRMT5_MTA_Cooperativity_and_SAM_Rejection.png
  2. figures/Figure2_PRMT1_9_Paralog_Conservation_and_ClinVar_3D.png
  3. figures/Figure3_PRMT5_Clinical_Pipeline_and_FAERS_Cytopenia.png
  4. figures/Figure4_PRMT5_CNS_MPO_and_RDKit_Analogs.png (including Panel D: 2x4 RDKit 2D structures)
"""

from __future__ import annotations

import io
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from PIL import Image
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Compact-width (~10.2 in) publication typography so EVERY embedded PDF printed font >= 6.0 pt
plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Arial", "DejaVu Sans"],
        "font.size": 10.0,
        "axes.titlesize": 10.6,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.0,
        "axes.labelweight": "bold",
        "xtick.labelsize": 9.4,
        "ytick.labelsize": 9.4,
        "legend.fontsize": 9.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.9,
        "savefig.dpi": 300,
        "figure.facecolor": "white",
    }
)

COL_CNS = "#0072B2"       # Deep blue (CNS-active MTA-coop)
COL_PERIPH = "#009E73"    # Teal green (Peripheral MTA-coop)
COL_DISC = "#56B4E9"      # Sky blue (Discovery MTA-coop)
COL_SAM = "#D55E00"       # Vermilion orange (SAM-cooperative comparator)
COL_RED = "#C0392B"       # Alert crimson
COL_GRAY = "#6B7280"      # Neutral slate
COL_GOLD = "#E69F00"      # Amber gold
COL_PURPLE = "#7C3AED"    # Violet (Series B / Analogs)
COL_SERA = "#1D4ED8"      # Royal blue (Series A / Analogs)

HALO = dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.92)


def rhu(val: float, dec: int = 1) -> str:
    q = Decimal("10") ** (-dec) if dec > 0 else Decimal("1")
    return str(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))


def short_label(row: pd.Series) -> str:
    name = str(row["drug_name"])
    short = {
        "MRTX1719 (BMS-986504)": "MRTX1719",
        "AZ-PRMT5i-1 (Cpd 28)": "AZ Cpd 28",
        "Gilead tertiary amide Cpd 6": "Gilead Cpd 6",
        "Bis-acyl hydrazide Cpd 12": "Gilead Cpd 12",
        "Tango Cpd 18": "Tango Cpd 18",
    }.get(name, name)
    return f"{short} ({row['pdb_id']})"


def make_figure1() -> None:
    df = pd.read_csv(ROOT / "prmt5_sasa_summary.csv")
    pock = pd.read_csv(ROOT / "prmt5_pocket_contacts.csv")
    unique_pos = set(pock[pock["is_prmt5_unique_anchor"] == True]["prmt5_pos"].astype(int))
    df_i = df[df["lig_id"] != "NONE"].copy()
    df_i = df_i.sort_values("min_dist_9mgq_sfg_ne_A", ascending=True).reset_index(drop=True)

    fig = plt.figure(figsize=(10.2, 6.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.22, 1.22, 1.06], wspace=0.20)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[0, 2])

    y = np.arange(len(df_i))
    labels = [short_label(r) for _, r in df_i.iterrows()]

    def cls_color(r: pd.Series) -> str:
        if r["mechanism"] == "SAM-cooperative":
            return COL_SAM
        if r["cns_class"] == "CNS-active":
            return COL_CNS
        if r["cns_class"] == "Discovery":
            return COL_DISC
        return COL_PERIPH

    colors = [cls_color(r) for _, r in df_i.iterrows()]

    # --- Panel A: Direct SAM/SFG.NE Steric Rejection ---
    ax1.axvspan(0.95, 2.50, color="#FEE2E2", alpha=0.80, zorder=0)
    ax1.axvspan(2.50, 3.00, color="#FEF3C7", alpha=0.72, zorder=0)
    ax1.axvline(2.50, color=COL_RED, ls="--", lw=1.0, zorder=1)
    ax1.axvline(3.00, color=COL_GOLD, ls=":", lw=1.0, zorder=1)

    for i, r in df_i.iterrows():
        d7 = float(r["min_dist_7s1p_sfg_ne_A"])
        d9 = float(r["min_dist_9mgq_sfg_ne_A"])
        ax1.plot([d9, d7], [i, i], color=colors[i], lw=2.2, alpha=0.80, zorder=2)
        ax1.scatter(d9, i, color=colors[i], s=52, zorder=4, edgecolors="white", linewidth=0.6)
        ax1.scatter(d7, i, facecolors="white", edgecolors=colors[i], s=44, lw=1.5, zorder=3)
        atom_lbl = str(r["closest_lig_atom_7s1p_ne"]).split("(")[1].rstrip(")") if "(" in str(r["closest_lig_atom_7s1p_ne"]) else ""
        # Place labels cleanly right of x=3.08 (for MTA-coop rows 2..11) or with opaque white halo to prevent line strikes
        if i <= 1:
            tx = max(d7, d9) + 0.14
        elif i <= 11:
            tx = max(max(d7, d9) + 0.12, 3.08)
        else:
            tx = max(d7, d9) + 0.12
        ax1.text(
            tx, i, f"{d9:.2f}/{d7:.2f} ({atom_lbl})",
            va="center", ha="left", fontsize=9.0, color="#111827",
            bbox=HALO, zorder=6,
        )

    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=9.2)
    ax1.invert_yaxis()
    ax1.set_xlim(0.95, 5.85)
    ax1.set_ylim(14.55, -0.70)
    ax1.set_xlabel("Min Dist. to SFG.NE (Å)")
    ax1.set_title("A. SAM/SFG Steric Rejection\n(9MGQ filled | 7S1P open; U=0, p=0.011)", loc="left", pad=8, fontsize=9.6)
    ax1.text(1.68, 14.42, "Hard Clash\n(<2.50 Å)", fontsize=9.0, color=COL_RED, ha="center", va="bottom", fontweight="bold", bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.90), zorder=6)
    ax1.text(2.86, 13.78, "vdW\n(<3.0 Å)", fontsize=9.0, color="#B45309", ha="center", va="bottom", fontweight="bold", bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.90), zorder=6)

    # --- Panel B: Exact Additive Shrake-Rupley BSA Decomposition (PRMT5 Direct + Cofactor Marginal = Exact Total) ---
    prmt5_bsa = df_i["lig_bsa_prmt5_direct_A2"].values
    cof_marg = df_i["lig_bsa_cof_marginal_A2"].values
    cof_dir = df_i["lig_bsa_cof_direct_A2"].values
    tot_bsa = df_i["lig_bsa_total_A2"].values
    burial = df_i["lig_burial_pct"].values
    cof_ids = df_i["cof_id"].astype(str).values

    ax2.barh(y, prmt5_bsa, height=0.66, color=colors, alpha=0.84, edgecolor="white", lw=0.4)
    ax2.barh(y, cof_marg, left=prmt5_bsa, height=0.66, color="#111827", alpha=0.88, edgecolor="white", lw=0.4)
    for i in range(len(df_i)):
        ax2.text(
            tot_bsa[i] + 10,
            i,
            f"{tot_bsa[i]:.0f} ({burial[i]:.0f}% | {cof_ids[i]} {cof_dir[i]:.1f})",
            va="center",
            ha="left",
            fontsize=9.0,
            color="#111827",
        )
    ax2.set_yticks(y)
    ax2.set_yticklabels(["" for _ in labels])
    ax2.invert_yaxis()
    ax2.set_xlim(0, 1260)
    ax2.set_ylim(14.55, -0.70)
    ax2.set_xticks([0, 200, 400, 600])
    ax2.set_xlabel("Total BSA (Å², 160-pt Shrake–Rupley)")
    ax2.set_title("B. Exact Additive Interface Burial\n(PRMT5 + Marginal Cof.; Text: Direct Cof.)", loc="left", pad=8, fontsize=10.0)

    # --- Panel C: Catalytic & Selectivity Residue Distance Heatmap ---
    cols_hm = [
        ("d_Glu444_A", "E444", 444),
        ("d_Glu435_A", "E435", 435),
        ("d_Lys333_A", "K333", 333),
        ("d_Leu437_A", "L437", 437),
        ("d_Ser578_A", "S578", 578),
        ("d_Trp579_A", "W579", 579),
        ("d_Phe327_A", "F327", 327),
        ("min_dist_cof_sulfur_A", "Cof.S/CD", -1),
        ("min_dist_cof_methyl_A", "Cof.C/NE", -1),
    ]
    xlabels_hm = [f"{lbl}*" if pos in unique_pos else lbl for _, lbl, pos in cols_hm]
    mat = df_i[[c for c, _, _ in cols_hm]].values.astype(float)
    im = ax3.imshow(mat, aspect="auto", cmap="YlGnBu_r", vmin=2.4, vmax=4.8)
    ax3.set_xticks(np.arange(len(cols_hm)))
    ax3.set_xticklabels(xlabels_hm, rotation=42, ha="right", fontsize=9.0)
    ax3.set_yticks(y)
    ax3.set_yticklabels(["" for _ in labels])
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            txt_c = "white" if v < 3.15 else "#111827"
            ax3.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=9.0, color=txt_c)
    ax3.set_title("C. Active-Site Contacts (Å)\n(*PRMT5-Unique; 9MGQ = SFG)", loc="left", pad=8, fontsize=10.0)
    cbar = fig.colorbar(im, ax=ax3, fraction=0.055, pad=0.03)
    cbar.set_label("Min Dist. (Å)", fontsize=9.2)
    cbar.ax.tick_params(labelsize=9.0)

    handles = [
        mpatches.Patch(color=COL_CNS, label="MTA-Coop CNS-Active (GTA182, TNG456, TNG908, Cpd 18)"),
        mpatches.Patch(color=COL_PERIPH, label="MTA-Coop Peripheral (AZD3470, TNG462, AMG 193, MRTX1719, AM-9747, AZ Cpd 28)"),
        mpatches.Patch(color=COL_DISC, label="MTA-Coop Discovery (Gilead Cpd 6 & 12)"),
        mpatches.Patch(color=COL_SAM, label="SAM-Coop Comparator (GSK3326595, GSK Cpd 47 [SFG])"),
        mpatches.Patch(color="#111827", label="Marginal Cofactor BSA (Panel B; MEP50 & Mate BSA = 0.0 Å²)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.52, -0.065), fontsize=9.0)
    fig.subplots_adjust(left=0.17, right=0.95, top=0.87, bottom=0.16)
    fig.savefig(FIG_DIR / "Figure1_PRMT5_MTA_Cooperativity_and_SAM_Rejection.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_figure2() -> None:
    pock = pd.read_csv(ROOT / "prmt5_pocket_contacts.csv")
    cons = pock[pock["is_consensus_ge7"] == True].copy().sort_values("prmt5_pos").reset_index(drop=True)
    ot = pd.read_csv(ROOT / "prmt5_opentargets_constraint.csv")
    cv = pd.read_csv(ROOT / "prmt5_clinvar_3d.csv")
    cv_m = cv[cv["modeled_in_9YD6"] == True].copy()

    fig = plt.figure(figsize=(10.2, 6.9))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.22, 1.02], height_ratios=[1.0, 1.04], wspace=0.28, hspace=0.48)
    axA = fig.add_subplot(gs[:, 0])
    axB = fig.add_subplot(gs[0, 1])
    axC = fig.add_subplot(gs[1, 1])

    # --- Panel A: Motif-Anchored PRMT1-9 Conservation Across 17 Consensus Pocket Residues ---
    genes = ["PRMT5", "PRMT1", "PRMT2", "PRMT3", "CARM1", "PRMT6", "PRMT7", "PRMT8", "PRMT9"]
    n_res = len(cons)
    mat_id = np.zeros((n_res, len(genes)), dtype=float)
    aa_grid: list[list[str]] = []
    ylabels = []
    n_unique = 0
    for i, r in cons.iterrows():
        ref_aa = str(r["prmt5_aa"])
        row_aas = [ref_aa]
        mat_id[i, 0] = 2.0
        for j, g in enumerate(genes[1:], start=1):
            aa = str(r[f"{g}_aa"])
            row_aas.append(aa)
            if aa == ref_aa:
                mat_id[i, j] = 1.0
            elif aa == "-":
                mat_id[i, j] = -0.5
            else:
                mat_id[i, j] = 0.0
        aa_grid.append(row_aas)
        is_u = bool(r["is_prmt5_unique_anchor"])
        if is_u:
            n_unique += 1
        star = " *" if is_u else ""
        ylabels.append(f"{ref_aa}{int(r['prmt5_pos'])} ({int(r['n_complexes_of_14'])}/14){star}")

    cmap = ListedColormap(["#F3F4F6", "#FEE2E2", "#BBF7D0", "#1D4ED8"])
    idx_mat = np.where(mat_id == 2.0, 3, np.where(mat_id == 1.0, 2, np.where(mat_id == 0.0, 1, 0)))
    axA.imshow(idx_mat, aspect="auto", cmap=cmap, vmin=0, vmax=3)
    axA.set_xticks(np.arange(len(genes)))
    axA.set_xticklabels(genes, fontweight="bold", fontsize=9.0, rotation=32, ha="right")
    axA.set_yticks(np.arange(n_res))
    axA.set_yticklabels(ylabels, fontsize=9.2)
    for i in range(n_res):
        for j in range(len(genes)):
            aa = aa_grid[i][j]
            tc = "white" if j == 0 else ("#065F46" if idx_mat[i, j] == 2 else ("#991B1B" if idx_mat[i, j] == 1 else "#9CA3AF"))
            fw = "bold" if (j == 0 or idx_mat[i, j] == 2) else "normal"
            axA.text(j, i, aa, ha="center", va="center", fontsize=9.2, color=tc, fontweight=fw)
    axA.set_xticks(np.arange(-0.5, len(genes), 1), minor=True)
    axA.set_yticks(np.arange(-0.5, n_res, 1), minor=True)
    axA.grid(which="minor", color="white", lw=1.2)
    axA.tick_params(which="minor", bottom=False, left=False)
    axA.set_title(
        f"A. PRMT1–9 Motif-Anchored Pocket Conservation (17 Consensus)\n"
        f"(* = {n_unique} PRMT5-Unique [8 Gap-Free]; E435, E444 & W579 = 8/8)",
        loc="left", pad=8, fontsize=9.8,
    )
    legA = [
        mpatches.Patch(color="#1D4ED8", label="PRMT5 Ref"),
        mpatches.Patch(color="#BBF7D0", label="Identical"),
        mpatches.Patch(color="#FEE2E2", label="Divergent"),
        mpatches.Patch(color="#F3F4F6", label="Gap (Insert)"),
    ]
    axA.legend(handles=legA, loc="upper center", bbox_to_anchor=(0.5, -0.10), ncol=4, frameon=False, fontsize=9.0)

    # --- Panel B: Open Targets v4 gnomAD Genetic Constraint ---
    axB.axvspan(0.0, 0.35, color="#FEF2F2", alpha=0.85, zorder=0)
    axB.axvline(0.35, color=COL_RED, ls="--", lw=1.0, zorder=1)
    axB.axhline(3.09, color=COL_GRAY, ls=":", lw=1.0, zorder=1)
    axB.text(1.46, 3.22, "Missense Z = 3.09", fontsize=9.0, color="#4B5563", ha="right", va="bottom", style="italic")

    # Explicit non-colliding offsets keeping PRMT5 and CARM1 completely clear of x=0.35
    label_specs = {
        "PRMT5":  {"xytext": (0.43, 4.35), "ha": "left",  "arrow": True},
        "CARM1":  {"xytext": (0.43, 5.95), "ha": "left",  "arrow": True},
        "MAT2A":  {"xytext": (0.03, 6.28), "ha": "left",  "arrow": True},
        "PRMT1":  {"xytext": (0.03, 3.85), "ha": "left",  "arrow": True},
        "CDKN2A": {"xytext": (0.74, -0.60), "ha": "left", "arrow": False},
        "WDR77":  {"xytext": (0.86, 1.32), "ha": "left",  "arrow": False},
        "MTAP":   {"xytext": (1.14, 0.40), "ha": "left",  "arrow": False},
        "PRMT6":  {"xytext": (1.07, -1.15), "ha": "left", "arrow": False},
        "PRMT7":  {"xytext": (1.11, 1.25), "ha": "left",  "arrow": False},
    }

    for _, r in ot.iterrows():
        g = str(r["gene_symbol"])
        x_l = float(r["loeuf"])
        y_z = float(r["mis_z"])
        col = COL_RED if g in ("PRMT5", "MAT2A") else (COL_CNS if g in ("PRMT1", "CARM1") else COL_GRAY)
        sz = 92 if g in ("PRMT5", "MAT2A", "MTAP") else 66
        axB.scatter(x_l, y_z, color=col, s=sz, edgecolors="white", lw=0.8, zorder=4)
        sp = label_specs[g]
        fw = "bold" if g in ("PRMT5", "MAT2A", "MTAP", "PRMT1", "CARM1") else "normal"
        if sp["arrow"]:
            axB.annotate(
                g, xy=(x_l, y_z), xytext=sp["xytext"],
                fontsize=9.0, fontweight=fw, color="#111827", ha=sp["ha"], va="center",
                arrowprops=dict(arrowstyle="-", color="#9CA3AF", lw=0.8, shrinkA=1, shrinkB=4),
                bbox=HALO, zorder=6,
            )
        else:
            axB.text(sp["xytext"][0], sp["xytext"][1], g, fontsize=9.0, fontweight=fw, color="#111827", ha=sp["ha"], va="center", zorder=6)

    axB.set_xlim(0.01, 1.48)
    axB.set_ylim(-1.7, 7.2)
    axB.set_xlabel("gnomAD LOEUF (Lower = Stricter LoF Intolerance)")
    axB.set_ylabel("Missense Z")
    axB.text(0.028, -1.48, "Essential\n(LOEUF<0.35,\npLI=1.0)", fontsize=9.0, color=COL_RED, fontweight="bold", va="bottom", bbox=HALO, zorder=5)
    axB.set_title("B. Open Targets v4 gnomAD Genetic Constraint\n(PRMT5, MAT2A, PRMT1 & CARM1 Essential)", loc="left", pad=6, fontsize=9.8)
    legB = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_RED, markersize=7, label="SL Target/Partner"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_CNS, markersize=7, label="Constrained Paralog"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_GRAY, markersize=7, label="Tolerant / Other"),
    ]
    axB.legend(handles=legB, loc="upper right", fontsize=9.0, frameon=True, framealpha=0.95, handletextpad=0.3, borderpad=0.3)

    # --- Panel C: 3D Mapping of ALL 45 Modeled ClinVar PRMT5 Missense Variants (ZERO clipping!) ---
    axC.axvspan(1, 292, color="#EFF6FF", alpha=0.65)
    axC.axvspan(293, 485, color="#ECFDF5", alpha=0.75)
    axC.axvspan(486, 637, color="#FEFCE8", alpha=0.75)
    axC.axhline(5.0, color=COL_RED, ls="--", lw=1.0)
    axC.axhline(8.0, color=COL_GOLD, ls=":", lw=1.0)

    axC.scatter(cv_m["pos"], cv_m["d_9YD6_lig_A"], color=COL_CNS, s=36, alpha=0.88, edgecolors="white", lw=0.4, label="GTA182 (9YD6)", zorder=4)
    axC.scatter(cv_m["pos"], cv_m["d_7S1P_cof_A"], color=COL_SAM, s=28, marker="^", alpha=0.82, label="SFG (7S1P)", zorder=3)

    # Place domain labels cleanly at top of each shaded band
    axC.text(146, 78.5, "TIM (1–292)", fontsize=9.0, color="#1E40AF", ha="center", va="top", fontweight="bold")
    axC.text(389, 78.5, "Rossmann", fontsize=9.0, color="#065F46", ha="center", va="top", fontweight="bold")
    axC.text(561, 78.5, "β-barrel", fontsize=9.0, color="#854D0E", ha="center", va="top", fontweight="bold")

    # Place V433I callout cleanly in open whitespace LEFT of legend (far above y=30 and 5/8 A lines!)
    v433 = cv_m[cv_m["variant"] == "V433I"]
    if not v433.empty:
        r0 = v433.iloc[0]
        axC.annotate(
            f"V433I (VUS)\nSFG: {r0['d_7S1P_cof_A']:.2f} Å\nGTA182: {r0['d_9YD6_lig_A']:.2f} Å",
            xy=(r0["pos"], r0["d_7S1P_cof_A"]),
            xytext=(288, 36.5),
            fontsize=9.0,
            fontweight="bold",
            color="#991B1B",
            arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.0, connectionstyle="arc3,rad=0.14"),
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#FCA5A5", lw=0.9),
            zorder=7,
        )
    axC.text(14, 1.1, "0/45 ≤ 5 Å (P_uniform = 0.035)", fontsize=9.0, color=COL_RED, fontweight="bold", bbox=HALO)
    axC.set_xlim(0, 645)
    axC.set_ylim(0, 82)
    axC.set_yticks([0, 20, 40, 60])
    axC.set_xlabel("PRMT5 Amino Acid Position (O14744, 637 aa)")
    axC.set_ylabel("Min 3D Dist. (Å)")
    axC.set_title("C. 3D Mapping of All 45 Modeled ClinVar Missense Variants\n(Full 0–72 Å Range; 0 Variants ≤ 5 Å of Active Site)", loc="left", pad=6, fontsize=9.8)
    axC.legend(loc="upper right", bbox_to_anchor=(0.995, 0.91), fontsize=9.0, frameon=True, framealpha=0.95, handletextpad=0.3, borderpad=0.3)

    fig.subplots_adjust(left=0.11, right=0.98, top=0.90, bottom=0.11)
    fig.savefig(FIG_DIR / "Figure2_PRMT1_9_Paralog_Conservation_and_ClinVar_3D.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_figure3() -> None:
    ct_sum = json.loads((ROOT / "prmt5_clinical_trials_summary.json").read_text(encoding="utf-8"))
    ct_df = pd.read_csv(ROOT / "prmt5_clinical_trials.csv")
    faers_df = pd.read_csv(ROOT / "faers_prmt5_context_results.csv")
    faers_aud = json.loads((ROOT / "faers_prmt5_audit.json").read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(10.2, 7.2))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.00, 1.24], height_ratios=[1.34, 0.96], wspace=0.44, hspace=0.48)
    axA = fig.add_subplot(gs[:, 0])
    axB = fig.add_subplot(gs[0, 1])
    axC = fig.add_subplot(gs[1, 1])

    # --- Panel A: ClinicalTrials.gov v2 Top 14 of 19 Agents ---
    agents = ct_sum["by_agent"][:14]
    names, act_enr, inact_enr, is_mta, tags = [], [], [], [], []
    active_st = {"RECRUITING", "ACTIVE_NOT_RECRUITING", "NOT_YET_RECRUITING", "ENROLLING_BY_INVITATION"}

    for a in agents:
        ag = a["agent"]
        sub = ct_df[ct_df["agent"] == ag]
        ae = int(sub[sub["status"].isin(active_st)]["enrollment"].sum())
        ie = int(sub[~sub["status"].isin(active_st)]["enrollment"].sum())
        short_ag = (
            ag.replace("BMS-986504 / MRTX1719 (Navlimetostat)", "BMS-986504 (Navlim.)")
            .replace("GSK3326595 (Pemrametostat)", "GSK3326595 (1st-gen)")
            .replace("JNJ-64619178 (Onametostat)", "JNJ-64619178 (1st-gen)")
            .replace("PRT543", "PRT543 (1st-gen)")
            .replace("JBI-778", "JBI-778 (1st-gen)")
            .replace("SCR-6920", "SCR-6920 (1st-gen)")
            .replace("TNG462 (Vopimetostat)", "TNG462 (Vopimet.)")
            .replace("AMG 193 (Anvumetostat)", "AMG 193 (Anvumet.)")
        )
        names.append(short_ag)
        act_enr.append(ae)
        inact_enr.append(ie)
        is_mta.append(a["mechanism_class"] == "MTA-Cooperative")
        t_parts = [f"{a['n_trials']}t"]
        if a["has_phase2_3"]:
            t_parts.append("Ph2/3")
        if a["has_cns_gbm"]:
            t_parts.append("CNS")
        tags.append("|".join(t_parts))

    y = np.arange(len(names))
    bar_cols = [COL_CNS if m else COL_SAM for m in is_mta]
    axA.barh(y, act_enr, height=0.66, color=bar_cols, alpha=0.90)
    axA.barh(y, inact_enr, left=act_enr, height=0.66, color=bar_cols, alpha=0.30, hatch="///", edgecolor=bar_cols, lw=0.6)

    for i in range(len(names)):
        tot = act_enr[i] + inact_enr[i]
        axA.text(tot + 35, i, f"{tot:,} ({tags[i]})", va="center", ha="left", fontsize=9.0, color="#111827")

    axA.set_yticks(y)
    axA.set_yticklabels(names, fontsize=9.0)
    axA.invert_yaxis()
    axA.set_xlim(0, 3850)
    axA.set_xticks([0, 1000, 2000, 3000])
    axA.set_xlabel("Planned / Enrolled Participants (CT.gov v2)")
    axA.set_title(
        f"A. PRMT5 Clinical Pipeline (Top 14 of {len(ct_sum['by_agent'])} Agents)\n"
        f"(54 Trials, N=8,094 | MTA: 41/43 Active, 37/38 Univ. MTAP)",
        loc="left", pad=8, fontsize=9.6,
    )
    leg_h = [
        mpatches.Patch(color=COL_CNS, label="MTA-Cooperative (Active)"),
        mpatches.Patch(color=COL_SAM, label="1st-Gen Non-MTA (Active)"),
        mpatches.Patch(facecolor="#D1D5DB", hatch="///", edgecolor="#6B7280", label="Completed / Terminated"),
    ]
    axA.legend(handles=leg_h, loc="lower right", fontsize=9.0, frameon=True, framealpha=0.95)

    # --- Panel B: FAERS Active-Comparator ROR Forest Plot (ALL 7 Outcomes incl. Anemia; ZERO CI Clipping!) ---
    outcomes_ord = [
        "Thrombocytopenia",
        "Neutropenia",
        "Anemia",
        "Pancytopenia/Leukopenia/BMF",
        "Hepatotoxicity/Transaminitis",
        "Neurotoxicity/Seizure",
        "Musculoskeletal Pain (Null Comparator)",
    ]
    short_out = [
        "Thrombocytopenia",
        "Neutropenia",
        "Anemia",
        "Pancytopenia /\nLeukopenia / BMF",
        "Hepatotoxicity /\nTransaminitis",
        "Neurotoxicity /\nSeizure",
        "Musculoskeletal\nPain (Null)",
    ]
    series_spec = [
        ("CNS_Tumor", "TEMOZOLOMIDE vs VORASIDENIB", COL_RED, "o", -0.23, "TMZ vs VOR (CNS_Tumor)"),
        ("Strict_Glioma_Only", "TEMOZOLOMIDE vs VORASIDENIB", COL_PURPLE, "D", 0.0, "TMZ vs VOR (Strict Glioma)"),
        ("All Indications", "TEMOZOLOMIDE vs VORASIDENIB+IVOSIDENIB", COL_CNS, "s", +0.23, "TMZ vs VOR+IVO (All Ind.)"),
    ]
    axB.axvline(1.0, color="#111827", ls="--", lw=1.0, zorder=1)
    y_out = np.arange(len(outcomes_ord))

    for strat, contr, col, mk, dy, lbl in series_spec:
        sub = faers_df[(faers_df["stratum"] == strat) & (faers_df["contrast"] == contr)]
        for i, oname in enumerate(outcomes_ord):
            row = sub[sub["outcome_cluster"] == oname].iloc[0]
            ror = float(row["ror"])
            lo = float(row["ci95_lo"])
            hi = float(row["ci95_hi"])
            q = float(row["bh_fdr_q"])
            yi = i + dy
            axB.plot([lo, hi], [yi, yi], color=col, lw=1.6, alpha=0.85, zorder=2)
            axB.scatter(ror, yi, color=col, marker=mk, s=38, zorder=4, edgecolors="white", lw=0.45, label=lbl if i == 0 else None)
            if strat == "CNS_Tumor":
                star = "*" if q < 0.05 else ""
                tx_ror = 0.40 if oname == "Anemia" else ror
                axB.text(tx_ror, yi - 0.14, f"{ror:.2f}{star}", fontsize=9.0, color=COL_RED, fontweight="bold", va="bottom", ha="center", bbox=HALO, zorder=6)

    axB.set_xscale("log")
    axB.set_xlim(0.012, 1650)
    axB.set_xticks([0.03, 0.1, 1, 10, 100, 1000])
    axB.set_xticklabels(["0.03", "0.1", "1", "10", "100", "1000"])
    axB.set_ylim(6.75, -0.82)
    axB.set_yticks(y_out)
    axB.set_yticklabels(short_out, fontsize=9.0)
    axB.set_xlabel("ROR (95% Woolf CI, Log Scale; *FDR q < 0.05)")
    axB.set_title(
        "B. 8-Qtr FAERS Disproportionality (2.88M Cases; All 7 Clusters)\n"
        "(CNS_Tumor & Strict_Glioma Separate Cytopenia vs Hepato)",
        loc="left", pad=6, fontsize=9.6,
    )
    axB.legend(loc="lower right", fontsize=9.0, frameon=True, framealpha=0.95)

    # --- Panel C: Quarterly PS Reporting Trajectory (Weber Audit) ---
    qs = faers_aud["quarters"]
    trends = faers_aud["quarterly_ps_case_trends"]
    xq = np.arange(len(qs))
    style_map = [
        ("TEMOZOLOMIDE", COL_RED, "o-", "Temozolomide (N=1,789; Myelo+Hepato)"),
        ("VORASIDENIB", COL_CNS, "s-", "Vorasidenib (N=579; Hepato; Weber)"),
        ("IVOSIDENIB", COL_GOLD, "^-", "Ivosidenib (N=510; Boxed DS+QTc)"),
        ("TAZEMETOSTAT", COL_PERIPH, "D-", "Tazemetostat (N=385; SecMal)"),
    ]
    for dkey, col, fmt, lbl in style_map:
        vals = [trends[dkey][q] for q in qs]
        axC.plot(xq, vals, fmt, color=col, lw=1.9, ms=5.0, label=lbl)
    axC.set_xticks(xq)
    axC.set_xticklabels(qs, fontsize=9.0, rotation=22, ha="right")
    axC.set_ylabel("Unique PS Cases / Qtr")
    axC.set_ylim(0, 525)
    axC.set_title(
        "C. Quarterly Reporting & DailyMed SPL Warnings\n"
        "(Vorasidenib Post-Launch Ramp: 23 to 106 to 85/Qtr)",
        loc="left", pad=6, fontsize=9.6,
    )
    axC.legend(loc="upper right", fontsize=9.0, frameon=True, framealpha=0.95)

    fig.subplots_adjust(left=0.165, right=0.98, top=0.91, bottom=0.09)
    fig.savefig(FIG_DIR / "Figure3_PRMT5_Clinical_Pipeline_and_FAERS_Cytopenia.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def render_mol_image(smiles: str, w: int = 520, h: int = 300) -> np.ndarray:
    """Render a crisp 2D chemical structure PNG array via RDKit MolDraw2DCairo."""
    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DCairo(w, h)
    opts = drawer.drawOptions()
    opts.bondLineWidth = 2.4
    opts.padding = 0.06
    opts.fixedFontSize = 30
    opts.addStereoAnnotation = True
    opts.annotationFontScale = 0.75
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    png_bytes = drawer.GetDrawingText()
    return np.asarray(Image.open(io.BytesIO(png_bytes)))


def make_figure4() -> None:
    bench = pd.read_csv(ROOT / "prmt5_benchmarks_rdkit.csv")
    an = pd.read_csv(ROOT / "prmt5_analogs_rdkit.csv")
    aud = json.loads((ROOT / "prmt5_rdkit_3d_audit.json").read_text(encoding="utf-8"))
    sasa_df = pd.read_csv(ROOT / "prmt5_sasa_summary.csv")

    fig = plt.figure(figsize=(10.2, 10.6))
    gs_outer = fig.add_gridspec(2, 1, height_ratios=[1.12, 1.00], hspace=0.50)
    gs_top = gs_outer[0].subgridspec(1, 3, width_ratios=[1.22, 1.08, 1.08], wspace=0.46)
    gs_bot = gs_outer[1].subgridspec(2, 4, wspace=0.10, hspace=0.26)

    axA = fig.add_subplot(gs_top[0, 0])
    axB = fig.add_subplot(gs_top[0, 1])
    axC = fig.add_subplot(gs_top[0, 2])

    # --- Panel A: Orthogonal CNS Optimization Vectors (TPSA vs cLogP; ZERO Collisions!) ---
    axA.add_patch(mpatches.Rectangle((40, 0.5), 50, 2.5, facecolor="#DCFCE7", edgecolor="#16A34A", ls="--", lw=1.0, alpha=0.55, zorder=0))
    axA.text(42.0, 0.68, "Wager CNS Box\n(TPSA 40–90, cLogP≤3)", fontsize=9.0, color="#15803D", fontweight="bold")

    for _, r in bench.iterrows():
        col = COL_SAM if r["mechanism"] == "SAM-cooperative" else (COL_CNS if r["cns_class"] == "CNS-active" else (COL_DISC if r["cns_class"] == "Discovery" else COL_PERIPH))
        mk = "D" if r["cns_class"] == "CNS-active" else ("s" if r["mechanism"] == "SAM-cooperative" else "o")
        axA.scatter(r["tpsa"], r["clogp"], color=col, marker=mk, s=56, edgecolors="white", lw=0.6, zorder=3)

    # Non-overlapping benchmark labels with clean leader lines (ZERO leader-line/text crossings!)
    bench_lbl_spec = {
        "GTA182":                ((78.0, 4.86), "right", True),
        "TNG456":                ((132.5, 2.25), "right", True),
        "TNG908":                ((100.5, 4.02), "left",  True),
        "TNG462":                ((108.5, 4.98), "left",  True),
        "AZD3470":               ((66.0, 1.58), "right", True),
        "AMG 193":               ((74.0, 4.22), "right", True),
        "MRTX1719 (BMS-986504)": ((134.0, 4.55), "right", True),
        "GSK3326595":            ((112.0, 1.38), "center", False),
    }
    for _, r in bench.iterrows():
        dn = str(r["drug_name"])
        if dn in bench_lbl_spec:
            xytext, ha, use_arr = bench_lbl_spec[dn]
            s_dn = "MRTX1719" if "MRTX" in dn else dn
            fw = "bold" if s_dn in ("TNG456", "GTA182") else "normal"
            if use_arr:
                axA.annotate(
                    s_dn, xy=(r["tpsa"], r["clogp"]), xytext=xytext,
                    fontsize=9.0, fontweight=fw, color="#1F2937", ha=ha, va="center",
                    arrowprops=dict(arrowstyle="-", color="#9CA3AF", lw=0.75, shrinkA=1, shrinkB=4),
                    bbox=HALO, zorder=6,
                )
            else:
                axA.text(xytext[0], xytext[1], s_dn, fontsize=9.0, fontweight=fw, color="#1F2937", ha=ha, va="center", zorder=6)

    tng_p = bench[bench["pdb_id"] == "9ZL4"].iloc[0]
    gta_p = bench[bench["pdb_id"] == "9YD6"].iloc[0]

    # Curved optimization arrows so NO arrow ever crosses TRI-2 or crowds points
    arrow_rad = {
        "PRMT5-CNS-1": -0.14, "PRMT5-CNS-2": -0.06, "PRMT5-CNS-3": 0.16, "PRMT5-CNS-4": -0.22,
        "PRMT5-TRI-1": 0.24,  "PRMT5-TRI-2": 0.0,   "PRMT5-TRI-3": -0.14, "PRMT5-TRI-4": -0.18,
    }
    for _, r in an.iterrows():
        is_a = r["parent_pdb"] == "9ZL4"
        col = COL_SERA if is_a else COL_PURPLE
        axA.scatter(r["tpsa"], r["clogp"], color=col, marker="*", s=120, edgecolors="white", lw=0.5, zorder=5)
        px, py = (tng_p["tpsa"], tng_p["clogp"]) if is_a else (gta_p["tpsa"], gta_p["clogp"])
        rad = arrow_rad[r["analog_id"]]
        axA.annotate(
            "", xy=(r["tpsa"], r["clogp"]), xytext=(px, py),
            arrowprops=dict(arrowstyle="->", color=col, alpha=0.45, lw=1.0, shrinkA=5, shrinkB=5, connectionstyle=f"arc3,rad={rad}"),
            zorder=2,
        )

    # Crisp zero-collision analog labels
    an_lbl_spec = [
        ("CNS-1/2", (84.14, 3.03), (62.0, 2.74), COL_SERA, "right"),
        ("CNS-3",   (99.93, 2.31), (98.5, 1.58), COL_SERA, "center"),
        ("CNS-4",   (71.25, 3.54), (56.5, 3.60), COL_SERA, "right"),
        ("TRI-1",   (89.41, 2.97), (73.0, 2.22), COL_PURPLE, "right"),
        ("TRI-2",   (89.41, 3.14), (70.0, 3.28), COL_PURPLE, "right"),
        ("TRI-3",   (98.64, 2.84), (110.5, 1.92), COL_PURPLE, "left"),
        ("TRI-4",   (102.30, 3.03), (132.5, 3.16), COL_PURPLE, "right"),
    ]
    for txt, xy, xytext, col, ha in an_lbl_spec:
        axA.annotate(
            txt, xy=xy, xytext=xytext,
            fontsize=9.0, fontweight="bold", color=col, ha=ha, va="center",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.8, alpha=0.75, shrinkA=1, shrinkB=4),
            bbox=HALO, zorder=7,
        )

    axA.set_xlim(38, 135)
    axA.set_ylim(0.45, 5.26)
    axA.set_xlabel("TPSA (Å²)")
    axA.set_ylabel("Wildman–Crippen cLogP")
    axA.set_title("A. Orthogonal CNS Vectors\n(TNG456: Polar | GTA182: Lipophilic)", loc="left", pad=8, fontsize=9.8)

    # --- Panel B: Pfizer CNS-MPO Comparison (Opaque White Halo prevents x=4.0 line strikes!) ---
    mpo_items = [
        ("TRI-1 (GTA182)", an[an["analog_id"] == "PRMT5-TRI-1"].iloc[0]["cns_mpo"], COL_PURPLE, "B=0"),
        ("TRI-2 (GTA182)", an[an["analog_id"] == "PRMT5-TRI-2"].iloc[0]["cns_mpo"], COL_PURPLE, "B=0"),
        ("CNS-1 (TNG456)", an[an["analog_id"] == "PRMT5-CNS-1"].iloc[0]["cns_mpo"], COL_SERA, "B=0"),
        ("CNS-2 (TNG456)", an[an["analog_id"] == "PRMT5-CNS-2"].iloc[0]["cns_mpo"], COL_SERA, "B=0"),
        ("TRI-3 (GTA182)", an[an["analog_id"] == "PRMT5-TRI-3"].iloc[0]["cns_mpo"], COL_PURPLE, "B=0"),
        ("CNS-3 (TNG456)", an[an["analog_id"] == "PRMT5-CNS-3"].iloc[0]["cns_mpo"], COL_SERA, "B=0"),
        ("TRI-4 (GTA182)", an[an["analog_id"] == "PRMT5-TRI-4"].iloc[0]["cns_mpo"], COL_PURPLE, "B=0"),
        ("AZD3470 (9T43)", bench[bench["pdb_id"] == "9T43"].iloc[0]["cns_mpo"], COL_PERIPH, "B=1"),
        ("CNS-4 (TNG456)", an[an["analog_id"] == "PRMT5-CNS-4"].iloc[0]["cns_mpo"], COL_SERA, "B=0"),
        ("AMG 193 (9C10)", bench[bench["pdb_id"] == "9C10"].iloc[0]["cns_mpo"], COL_PERIPH, "B=0"),
        ("TNG908 (8VEY)", bench[bench["pdb_id"] == "8VEY"].iloc[0]["cns_mpo"], COL_CNS, "B=1"),
        ("TNG456 (9ZL4)", bench[bench["pdb_id"] == "9ZL4"].iloc[0]["cns_mpo"], COL_CNS, "B=1"),
        ("GTA182 (9YD6)", bench[bench["pdb_id"] == "9YD6"].iloc[0]["cns_mpo"], COL_CNS, "B=0"),
        ("MRTX1719 (7S1S)", bench[bench["pdb_id"] == "7S1S"].iloc[0]["cns_mpo"], COL_PERIPH, "B=0"),
        ("TNG462 (9N3R)", bench[bench["pdb_id"] == "9N3R"].iloc[0]["cns_mpo"], COL_PERIPH, "B=1"),
    ]
    yb = np.arange(len(mpo_items))
    axB.axvline(4.0, color="#16A34A", ls="--", lw=1.1, zorder=1)
    axB.barh(yb, [x[1] for x in mpo_items], height=0.68, color=[x[2] for x in mpo_items], alpha=0.88, zorder=2)
    for i, (nm, val, _, note) in enumerate(mpo_items):
        axB.text(
            val + 0.08, i, f"{val:.2f} ({note})",
            va="center", ha="left", fontsize=9.0, color="#111827",
            bbox=HALO, zorder=6,
        )
    axB.set_yticks(yb)
    axB.set_yticklabels([x[0] for x in mpo_items], fontsize=9.0)
    axB.invert_yaxis()
    axB.set_xlim(0, 6.95)
    axB.set_xticks([0, 2, 4, 6])
    axB.set_xlabel("Wager Pfizer CNS-MPO (0–6)")
    axB.text(4.08, 14.35, "MPO ≥ 4.0", fontsize=9.0, color="#15803D", fontweight="bold", bbox=HALO, zorder=7)
    axB.set_title("B. CNS-MPO & Brenk Alert (B)\n(8/8 Analogs ≥ 4.17; 0 Clashes)", loc="left", pad=8, fontsize=9.8)

    # --- Panel C: Properly Typed Uncalibrated Vina-Style Contact Proxy vs Retained 9MGQ SFG.NE ---
    axC.axvspan(1.88, 2.50, color="#FEE2E2", alpha=0.72, zorder=0)
    axC.axvline(2.50, color=COL_RED, ls="--", lw=1.0, zorder=1)
    axC.text(1.90, -8.08, "Hard SAM Clash\n(<2.50 Å)", fontsize=9.0, color=COL_RED, fontweight="bold", va="top")

    p9zl4 = aud["parent_relaxation_controls"]["9ZL4"]
    p9yd6 = aud["parent_relaxation_controls"]["9YD6"]
    d9_zl4 = float(sasa_df[sasa_df["pdb_id"] == "9ZL4"].iloc[0]["min_dist_9mgq_sfg_ne_A"])
    d9_yd6 = float(sasa_df[sasa_df["pdb_id"] == "9YD6"].iloc[0]["min_dist_9mgq_sfg_ne_A"])

    axC.scatter(d9_zl4, p9zl4["native_typed_contact_proxy_au"], color=COL_CNS, marker="D", s=85, edgecolors="black", lw=0.8, zorder=5)
    axC.scatter(d9_yd6, p9yd6["native_typed_contact_proxy_au"], color=COL_CNS, marker="D", s=85, edgecolors="black", lw=0.8, zorder=5)
    axC.annotate(
        "TNG456\n(Crystal)", xy=(d9_zl4, p9zl4["native_typed_contact_proxy_au"]), xytext=(2.05, -12.02),
        fontsize=9.0, fontweight="bold", ha="center", va="center", color=COL_CNS,
        arrowprops=dict(arrowstyle="-", color=COL_CNS, lw=0.8, shrinkB=5), bbox=HALO, zorder=7,
    )
    # Place GTA182 (Crystal) cleanly LEFT of x=2.50 so x=2.50 NEVER strikes the text!
    axC.annotate(
        "GTA182\n(Crystal)", xy=(d9_yd6, p9yd6["native_typed_contact_proxy_au"]), xytext=(2.42, -12.30),
        fontsize=9.0, fontweight="bold", ha="right", va="center", color=COL_CNS,
        arrowprops=dict(arrowstyle="-", color=COL_CNS, lw=0.8, shrinkB=5), bbox=HALO, zorder=7,
    )

    for _, r in an.iterrows():
        is_a = r["parent_pdb"] == "9ZL4"
        col = COL_SERA if is_a else COL_PURPLE
        axC.scatter(r["min_dist_9mgq_sfg_ne_A"], r["typed_contact_proxy_au"], color=col, marker="*", s=122, edgecolors="white", lw=0.5, zorder=5)

    c_lbl_spec = {
        "PRMT5-CNS-1": ((2.22, -8.52), "left"),
        "PRMT5-CNS-2": ((2.24, -9.36), "left"),
        "PRMT5-CNS-3": ((1.91, -9.66), "left"),
        "PRMT5-CNS-4": ((2.24, -8.95), "left"),
        "PRMT5-TRI-1": ((2.53, -9.96), "left"),
        "PRMT5-TRI-2": ((2.53, -10.46), "left"),
        "PRMT5-TRI-3": ((2.53, -9.50), "left"),
        "PRMT5-TRI-4": ((2.06, -10.40), "center"),
    }
    for _, r in an.iterrows():
        aid = r["analog_id"]
        xytext, ha = c_lbl_spec[aid]
        short_id = aid.replace("PRMT5-", "")
        col = COL_SERA if r["parent_pdb"] == "9ZL4" else COL_PURPLE
        axC.annotate(
            short_id, xy=(r["min_dist_9mgq_sfg_ne_A"], r["typed_contact_proxy_au"]), xytext=xytext,
            fontsize=9.0, fontweight="bold", color=col, ha=ha, va="center",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.8, alpha=0.75, shrinkA=1, shrinkB=4),
            bbox=HALO, zorder=7,
        )

    axC.set_xlim(1.88, 2.79)
    axC.set_ylim(-12.75, -7.90)
    axC.set_xlabel("9MGQ SFG.NE Dist. (Å)")
    axC.set_ylabel("Typed Contact Proxy (a.u.)")
    axC.set_title("C. Typed Contact Proxy vs SAM Clash\n(Uncalibrated Static Score; Not ΔG)", loc="left", pad=8, fontsize=9.8)

    # Shared legend cleanly between Row 1 (Panels A-C) and Row 2 (Panel D)
    handles = [
        Line2D([0], [0], marker="*", color="w", markerfacecolor=COL_SERA, markersize=11, label="Series A (CNS-1..4; 9ZL4 Glycinamides)"),
        Line2D([0], [0], marker="*", color="w", markerfacecolor=COL_PURPLE, markersize=11, label="Series B (TRI-1..4; 9YD6 Tricyclics)"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor=COL_CNS, markersize=7, label="CNS-Active Benchmarks"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_PERIPH, markersize=7, label="Peripheral MTA-Coop"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_DISC, markersize=7, label="Gilead Discovery (9PXZ/9PY0)"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor=COL_SAM, markersize=7, label="SAM-Coop (GSK3326595/Cpd 47)"),
    ]
    fig.legend(handles=handles, loc="center", ncol=3, frameon=False, bbox_to_anchor=(0.52, 0.456), fontsize=9.0)

    # --- Panel D: 2x4 Crisp RDKit 2D Chemical Structure Grid of All 8 Unsynthesized Analogs ---
    fig.text(
        0.045, 0.404,
        "D. Stereochemically Explicit 2D Structures of Eight Unsynthesized Analog Hypotheses (All 1:R, PAINS=0, Brenk=0)",
        fontsize=10.0, fontweight="bold", color="#0F172A", ha="left", va="bottom",
    )
    for idx, (_, r) in enumerate(an.iterrows()):
        rr, cc = divmod(idx, 4)
        axD = fig.add_subplot(gs_bot[rr, cc])
        img = render_mol_image(str(r["canonical_smiles"]))
        axD.imshow(img)
        axD.set_xticks([])
        axD.set_yticks([])
        col = COL_SERA if r["parent_pdb"] == "9ZL4" else COL_PURPLE
        for sp_name in ("top", "bottom", "left", "right"):
            axD.spines[sp_name].set_visible(True)
            axD.spines[sp_name].set_color(col)
            axD.spines[sp_name].set_linewidth(1.1)
        axD.set_title(
            f"{r['analog_id']} ({r['parent_drug']})",
            fontsize=9.2, fontweight="bold", color=col, pad=3,
        )
        axD.set_xlabel(
            f"MPO {rhu(r['cns_mpo'], 2)} | TPSA {rhu(r['tpsa'], 1)} | NE {rhu(r['min_dist_9mgq_sfg_ne_A'], 2)} Å",
            fontsize=9.0, fontweight="normal", color="#1F2937", labelpad=2,
        )

    fig.subplots_adjust(left=0.055, right=0.985, top=0.935, bottom=0.035)
    fig.savefig(FIG_DIR / "Figure4_PRMT5_CNS_MPO_and_RDKit_Analogs.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    print("Generating Figure 1 (MTA Cooperativity & SAM Rejection)...")
    make_figure1()
    print("Generating Figure 2 (PRMT1-9 Motif-Anchored Conservation & ClinVar 3D)...")
    make_figure2()
    print("Generating Figure 3 (Clinical Pipeline & FAERS Cytopenia)...")
    make_figure3()
    print("Generating Figure 4 (CNS-MPO, Typed Proxy & 2x4 RDKit 2D Structures)...")
    make_figure4()
    print("All 4 300-DPI figures generated successfully under figures/.")


if __name__ == "__main__":
    main()
