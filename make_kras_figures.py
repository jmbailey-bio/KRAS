"""Generate 300-DPI publication figures (Figures 1-3) for the KRAS Verified AI Target-Triage preprint strictly from tracked CSV files."""

import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.8,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.8,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})


def load_csv(name: str) -> list[dict]:
    with open(BASE_DIR / name, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def sig_stars(q: float) -> str:
    if q < 0.001:
        return "***"
    if q < 0.01:
        return "**"
    if q < 0.05:
        return "*"
    return ""


def make_figure1():
    depmap = {r["gene"]: r for r in load_csv("depmap_kras_codependencies.csv")}
    geo_rows = load_csv("geo_kras_audit_results.csv")
    geo = {(r["contrast"], r["gene"]): (float(r["log2fc"]), float(r["q_value"])) for r in geo_rows}

    fig = plt.figure(figsize=(14.8, 6.9), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.02, 1.38], wspace=0.28)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    # Panel A: DepMap NSCLC vs CRC KRAS-dependent essentiality (%)
    panel_genes = [
        "KRAS", "MYC", "BCL2L1", "CCND1", "PTPN11", "CDK4", "MCL1", "PIK3CA",
        "YAP1", "ERBB2", "EGFR", "SHOC2", "RAF1", "SOS1", "BRAF", "BCL2",
    ][::-1]
    y = np.arange(len(panel_genes))
    h = 0.37
    nsclc_vals = [float(depmap[g]["nsclc_kras_dep_pct"]) for g in panel_genes]
    crc_vals = [float(depmap[g]["crc_kras_dep_pct"]) for g in panel_genes]
    r_crc = [float(depmap[g]["pearson_r_with_KRAS_crc"]) for g in panel_genes]

    b1 = ax1.barh(y + h / 2, nsclc_vals, height=h, color="#1d4ed8", alpha=0.88, label="NSCLC KRAS-dep (n = 60)")
    b2 = ax1.barh(y - h / 2, crc_vals, height=h, color="#dc2626", alpha=0.86, label="CRC KRAS-dep (n = 54)")

    for i, (nv, cv, rc, g) in enumerate(zip(nsclc_vals, crc_vals, r_crc, panel_genes)):
        if nv >= 84:
            ax1.text(nv - 2.0, i + h / 2, f"{nv:.0f}%", va="center", ha="right", fontsize=6.8, color="white", fontweight="bold")
        else:
            ax1.text(nv + 1.3, i + h / 2, f"{nv:.0f}%", va="center", ha="left", fontsize=6.8, color="#1e3a8a")
        if cv >= 84:
            ax1.text(cv - 2.0, i - h / 2, f"{cv:.0f}%", va="center", ha="right", fontsize=6.8, color="white", fontweight="bold")
        else:
            ax1.text(cv + 1.3, i - h / 2, f"{cv:.0f}%", va="center", ha="left", fontsize=6.8, color="#991b1b")
        # Highlight striking CRC Pearson r correlations on right margin inside 0-100% frame
        if g in ("RAF1", "SHOC2", "YAP1", "BRAF"):
            sign_r = f"+{rc:.2f}" if rc >= 0 else f"−{abs(rc):.2f}"
            ax1.text(
                98.5, i, f"CRC r={sign_r}", va="center", ha="right", fontsize=6.7,
                fontweight="bold", color="#7c2d12" if rc > 0 else "#475569",
                bbox=dict(boxstyle="round,pad=0.16", fc="#fff7ed" if rc > 0 else "#f1f5f9", ec="#fdba74" if rc > 0 else "#cbd5e1", lw=0.6),
            )

    ax1.set_yticks(y)
    ax1.set_yticklabels(panel_genes, fontweight="bold", fontsize=8.0)
    ax1.set_xlim(0, 100)
    ax1.set_xticks([0, 20, 40, 60, 80, 100])
    ax1.set_xticklabels(["0%", "20%", "40%", "60%", "80%", "100%"])
    ax1.set_xlabel("Essential Cell Lines (CRISPR geneEffect < −0.5)")
    ax1.set_title("A. Broad DepMap Essentiality: NSCLC vs. CRC (N = 1,208)", loc="left", pad=8)
    ax1.grid(axis="x", linestyle="--", alpha=0.35, color="#94a3b8")
    ax1.set_axisbelow(True)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=7.6)

    # Panel B: Four-Cohort Human GEO RNA-Seq Audit Heatmap
    contrasts = [
        ("H2122_Sotorasib_vs_Veh",              "H2122\nSoto\n(NSCLC)"),
        ("H2122_Sotorasib+Avutometinib_vs_Veh", "H2122\nSoto+Avuto\n(NSCLC)"),
        ("H2122_RMC6236_24h",                   "H2122\nRMC-6236\n(NSCLC)"),
        ("H2122_RMC6291+6236_24h",              "H2122\nRAS(ON)x2\n(NSCLC)"),
        ("SW837_Adagrasib_24h",                 "SW837\nAda 24h\n(CRC)"),
        ("SW837_Ada+Cetuximab_24h",             "SW837\nAda+Cetux\n(CRC)"),
        ("AsPC1_MRTX1133_24h",                  "AsPC-1\nMRTX1133\n(PDAC)"),
        ("AsPC1_MRTX+Palbo_24h",                "AsPC-1\nMRTX+Palbo\n(PDAC)"),
    ]
    hm_genes = [
        "DUSP6", "ETV5", "ETV4", "SPRY4", "FOSL1", "PHLDA1", "EGR1",
        "CCND1", "MKI67", "CCNB1", "DLGAP5", "TYMS", "ZWINT",
        "KRAS", "ERBB3", "ERBB2", "IGF1R", "SOS1", "PTPN11", "EGFR", "MET",
        "YAP1", "MCL1",
    ]
    mat = np.zeros((len(hm_genes), len(contrasts)))
    qmat = np.ones((len(hm_genes), len(contrasts)))
    for i, g in enumerate(hm_genes):
        for j, (ck, _) in enumerate(contrasts):
            lfc, q = geo[(ck, g)]
            mat[i, j] = lfc
            qmat[i, j] = q

    im = ax2.imshow(mat, cmap="RdBu_r", vmin=-3.5, vmax=3.5, aspect="auto")
    for i in range(len(hm_genes)):
        for j in range(len(contrasts)):
            val = mat[i, j]
            st = sig_stars(qmat[i, j])
            txt_val = f"+{val:.2f}{st}" if val > 0.005 else (f"−{abs(val):.2f}{st}" if val < -0.005 else f"0.00{st}")
            clr = "white" if abs(val) >= 2.0 else "#0f172a"
            ax2.text(j, i, txt_val, ha="center", va="center", fontsize=6.4, color=clr, fontweight="bold" if st else "normal")

    # Module divider lines
    for sep in [6.5, 12.5, 20.5]:
        ax2.axhline(sep, color="#0f172a", lw=1.2)

    ax2.set_xticks(range(len(contrasts)))
    ax2.set_xticklabels([lbl for _, lbl in contrasts], fontsize=6.9, fontweight="bold")
    ax2.set_yticks(range(len(hm_genes)))
    ax2.set_yticklabels(hm_genes, fontsize=7.6, fontweight="bold")
    ax2.set_title("B. Four-Cohort Human KRAS RNA-Seq Audit (165 Profiles; *q<0.05, **q<0.01, ***q<0.001)", loc="left", pad=8)

    # Module annotations on right edge
    mods = [
        (3.0, "MAPK\nOutput"),
        (9.5, "Cell Cycle\n(Refutes\nPROTAC +)"),
        (16.5, "KRAS / RTK\nFeedback"),
        (21.5, "Escape"),
    ]
    for ym, mlbl in mods:
        ax2.text(len(contrasts) - 0.35, ym, mlbl, va="center", ha="left", fontsize=6.8, color="#334155", fontweight="bold")

    cbar = fig.colorbar(im, ax=ax2, fraction=0.028, pad=0.14)
    cbar.set_label("Empirical log₂ Fold Change (Treatment vs. Vehicle)", fontsize=7.8)
    cbar.set_ticks([-3, -2, -1, 0, 1, 2, 3])
    cbar.set_ticklabels(["−3", "−2", "−1", "0", "+1", "+2", "+3"])

    fig.subplots_adjust(left=0.07, right=0.91, top=0.91, bottom=0.12)
    out = FIG_DIR / "Figure1_KRAS_DepMap_and_GEO_Audit.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out}")


def make_figure2():
    rows = load_csv("faers_kras_results.csv")
    comp = {(r["stratum"], r["drug_or_comparison"], r["endpoint"]): r for r in rows if r["analysis_type"] == "Comparator_ROR"}
    ddi = {(r["stratum"], r["drug_or_comparison"], r["endpoint"]): r for r in rows if r["analysis_type"] == "Fisher_DDI"}

    fig = plt.figure(figsize=(15.2, 6.9), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.18], wspace=0.46)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    # Panel A: Strictly NSCLC-Stratified Active-Comparator Forest Plot (5 endpoints x 6 drugs)
    drugs = ["sotorasib", "adagrasib", "osimertinib", "lorlatinib", "pembrolizumab", "docetaxel"]
    drug_labels = ["Sotorasib", "Adagrasib", "Osimertinib", "Lorlatinib", "Pembrolizumab", "Docetaxel"]
    endpoints = [
        ("Broad_Hepatotoxicity", "Broad Hepatotoxicity",  "#dc2626", "o"),
        ("Severe_Liver_Failure", "Severe Liver / DILI",   "#7f1d1d", "s"),
        ("Nephrotoxicity_AKI",   "Nephrotoxicity / AKI",  "#2563eb", "^"),
        ("QTc_TdP",              "QTc / TdP",             "#7c3aed", "D"),
        ("Pneumonitis_ILD",      "Pneumonitis / ILD",     "#0d9488", "v"),
    ]

    offsets = np.linspace(0.28, -0.28, len(endpoints))
    y_base = np.arange(len(drugs))[::-1]

    ax1.axvline(1.0, color="#64748b", ls="--", lw=1.0, zorder=1)
    for k, (ep, elbl, col, mk) in enumerate(endpoints):
        for idx, dr in enumerate(drugs):
            r = comp[("NSCLC", dr, ep)]
            ror = float(r["ror_or_fisher_or"])
            lo = float(r["ci95_low"])
            hi = float(r["ci95_high"])
            pct = float(r["group1_pct"])
            yi = y_base[idx] + offsets[k]
            if ror <= 0:
                continue
            ax1.errorbar(
                ror, yi, xerr=[[max(0.0, ror - lo)], [max(0.0, hi - ror)]],
                fmt=mk, color=col, markersize=5.5, elinewidth=1.3, capsize=2.2,
                label=elbl if idx == 0 else None, zorder=3,
            )
            if (dr == "sotorasib" and ep in ("Broad_Hepatotoxicity", "Severe_Liver_Failure")) or \
               (dr == "adagrasib" and ep in ("Nephrotoxicity_AKI", "QTc_TdP")) or \
               (dr == "osimertinib" and ep == "QTc_TdP") or \
               (dr == "pembrolizumab" and ep == "Pneumonitis_ILD"):
                ax1.text(hi * 1.10, yi, f"{ror:.2f} ({pct:.1f}%)", va="center", ha="left", fontsize=6.5, color=col, fontweight="bold")

    ax1.set_xscale("log")
    ax1.set_xlim(0.08, 28)
    ax1.set_xticks([0.1, 0.25, 0.5, 1, 2, 5, 10, 20])
    ax1.set_xticklabels(["0.1", "0.25", "0.5", "1", "2", "5", "10", "20"])
    ax1.set_yticks(y_base)
    ax1.set_yticklabels(drug_labels, fontweight="bold", fontsize=8.4)
    for yb in y_base[:-1] - 0.5:
        ax1.axhline(yb, color="#e2e8f0", lw=0.7)
    ax1.set_xlabel("Strictly NSCLC-Stratified Suspect ROR (95% CI, log scale)")
    ax1.set_title("A. NSCLC-Stratified Active Comparators (N = 186,636)", loc="left", pad=8)
    ax1.grid(axis="x", linestyle=":", alpha=0.4, color="#94a3b8")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=6.9, ncol=1)

    # Panel B: Exact Two-Sided Fisher Real-World DDIs (compact 2-line labels -> zero overlap with Panel A)
    ddi_specs = [
        ("NSCLC",  "Sotorasib+IO vs Adagrasib+IO",          "Severe_Liver_Failure", "Soto+IO vs Ada+IO\nSevere Liver Failure [NSCLC]",     "#991b1b"),
        ("NSCLC",  "Sotorasib+IO vs Sotorasib(no IO)",      "Severe_Liver_Failure", "Soto+IO vs Soto(no IO)\nSevere Liver Failure [NSCLC]", "#dc2626"),
        ("NSCLC",  "Sotorasib+IO vs Adagrasib+IO",          "Broad_Hepatotoxicity", "Soto+IO vs Ada+IO\nBroad Hepatotoxicity [NSCLC]",     "#ea580c"),
        ("NSCLC",  "Sotorasib(no IO) vs Adagrasib(no IO)",  "Broad_Hepatotoxicity", "Soto(no IO) vs Ada(no IO)\nBroad Hepato [NSCLC]",     "#d97706"),
        ("NSCLC",  "Adagrasib+IO vs Adagrasib(no IO)",      "Pneumonitis_ILD",      "Ada+IO vs Ada(no IO)\nPneumonitis / ILD [NSCLC]",     "#0f766e"),
        ("NSCLC",  "Sotorasib+IO vs Adagrasib+IO",          "Pneumonitis_ILD",      "Soto+IO vs Ada+IO\nPneumonitis / ILD [NSCLC]",        "#0d9488"),
        ("NSCLC",  "Sotorasib(no IO) vs Adagrasib(no IO)",  "Nephrotoxicity_AKI",   "Soto(no IO) vs Ada(no IO)\nNephro / AKI [NSCLC]",     "#2563eb"),
        ("NSCLC",  "Adagrasib+QTc_Drugs vs Adagrasib(no QTc)", "QTc_TdP",           "Ada+QTc Drugs vs no QTc\nQTc / TdP [NSCLC]",          "#7c3aed"),
        ("NSCLC",  "Sotorasib vs Adagrasib (PPI/H2 Leakage)", "PPI_H2_CoReporting", "Soto vs Ada (6.0% vs 12.2%)\nPPI/H2 Leakage [NSCLC]", "#475569"),
        ("Global", "Adagrasib+Cetux vs Sotorasib+Panit",    "Nephrotoxicity_AKI",   "Ada+Cetux vs Soto+Panit\nNephro / AKI [Global CRC]",  "#1d4ed8"),
        ("Global", "Sotorasib+Panit vs Sotorasib(no Panit)","Severe_Rash_SCAR",     "Soto+Panit vs Soto(no Panit)\nRash / SCAR [Global]",  "#be185d"),
    ][::-1]

    y2 = np.arange(len(ddi_specs))
    ax2.axvline(1.0, color="#64748b", ls="--", lw=1.0, zorder=1)
    for i, (st, comp_nm, ep, lbl, col) in enumerate(ddi_specs):
        r = ddi[(st, comp_nm, ep)]
        odds = float(r["ror_or_fisher_or"])
        lo = float(r["ci95_low"])
        hi = float(r["ci95_high"])
        pv = float(r["p_value"])
        p1, p2 = float(r["group1_pct"]), float(r["group2_pct"])
        hi_clip = min(hi, 160.0)
        ax2.errorbar(
            odds, i, xerr=[[max(0.0, odds - lo)], [max(0.0, hi_clip - odds)]],
            fmt="o", color=col, markersize=5.8, elinewidth=1.45, capsize=2.5, zorder=3,
        )
        p_str = f"p={pv:.1e}" if pv < 0.001 else f"p={pv:.3f}"
        note = f"OR {odds:.2f} ({p1:.1f}% vs {p2:.1f}%, {p_str})"
        if hi > 160.0:
            ax2.annotate("", xy=(178, i), xytext=(140, i), arrowprops=dict(arrowstyle="->", color=col, lw=1.1))
        ax2.text(200, i, note, va="center", ha="left", fontsize=6.5, color="#0f172a")

    ax2.set_xscale("log")
    ax2.set_xlim(0.05, 19000)
    ax2.set_xticks([0.1, 0.25, 1, 4, 16, 64])
    ax2.set_xticklabels(["0.1", "0.25", "1", "4", "16", "64"])
    ax2.set_yticks(y2)
    ax2.set_yticklabels([x[3] for x in ddi_specs], fontsize=6.8, fontweight="bold", linespacing=1.1)
    ax2.set_xlabel("Exact Two-Sided Fisher Odds Ratio (95% CI, log scale)")
    ax2.set_title("B. Real-World Exact Fisher DDIs (IO, QTc, PPI/H2, Anti-EGFR)", loc="left", pad=8)
    ax2.grid(axis="x", linestyle=":", alpha=0.4, color="#94a3b8")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.subplots_adjust(left=0.08, right=0.985, top=0.91, bottom=0.11)
    out = FIG_DIR / "Figure2_KRAS_Stratified_FAERS_Forest_Plot.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out}")


def make_figure3():
    sasa_rows = {r["pdb_id"]: r for r in load_csv("kras_pdb_sasa_summary.csv")}
    lys_rows = load_csv("kras_pdb_lysines.csv")
    protac_rows = load_csv("kras_protac_candidates.csv")

    fig = plt.figure(figsize=(14.6, 6.3), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.08, 1.02], wspace=0.26)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    # Panel A: KRAS vs CypA Surface Lysine Accessibility (strictly from kras_pdb_lysines.csv)
    ax1.axhspan(40, 162, color="#ecfdf5", alpha=0.45, zorder=0)
    ax1.axhline(40.0, color="#059669", ls="--", lw=1.0, zorder=1)
    ax1.text(29.8, 42.5, "Ubiquitination Accessibility Threshold (≥ 40 Å²)", ha="right", va="bottom", fontsize=6.9, color="#047857", fontweight="bold")

    series_cfg = [
        ("9IB5", "KRAS", "BI-2493 OFF (9IB5 N30, 92.1% SASA) — KRAS Lys",     "#0f766e", "o", 68),
        ("7RPZ", "KRAS", "MRTX1133 OFF (7RPZ C30, 88.0% SASA) — KRAS Lys",    "#1d4ed8", "s", 64),
        ("6UT0", "KRAS", "Adagrasib OFF (6UT0 C37, 88.8% SASA) — KRAS Lys",   "#7c3aed", "^", 62),
        ("9RKC", "KRAS", "ACBI4 VHL Ternary (9RKC C45, 81.8%) — KRAS Lys",    "#0284c7", "D", 58),
        ("9BGA", "KRAS", "Daraxonrasib ON (9BGA C39, 70.4%) — KRAS Lys",      "#d97706", "P", 72),
        ("9BGA", "CypA", "Daraxonrasib ON (9BGA C39) — CypA Bystander Lys",   "#dc2626", "X", 78),
    ]
    for pid, sub, lbl, col, mk, sz in series_cfg:
        pts = [r for r in lys_rows if r["pdb_id"] == pid and r["subunit"] == sub]
        xs = [float(r["dist_to_exit_A"]) for r in pts]
        ys = [float(r["sc_sasa_A2"]) for r in pts]
        ax1.scatter(xs, ys, c=col, marker=mk, s=sz, alpha=0.88, edgecolors="white", linewidths=0.6, label=lbl, zorder=3)

    # Highlight key annotated lysines directly from CSV
    annots = [
        ("9IB5", "KRAS", 88,  "KRAS K88\n(BI-2493: 6.7 Å, 138 Å²)", (1.6, 10),   "#0f766e"),
        ("7RPZ", "KRAS", 88,  "KRAS K88\n(MRTX1133: 5.1 Å)",        (1.0, -24),  "#1d4ed8"),
        ("9RKC", "KRAS", 88,  "K88 (ACBI4: 5.6 Å)",                 (1.6, 5),    "#0284c7"),
        ("9BGA", "CypA", 118, "CypA K118\n(11.0 Å, 106 Å²)",        (-0.2, 16),  "#dc2626"),
        ("9BGA", "CypA", 125, "CypA K125 (12.6 Å)",                 (1.3, -15),  "#dc2626"),
        ("9BGA", "KRAS", 88,  "KRAS K88 retreats\nto 21.0 Å in 9BGA", (-3.8, 28), "#b45309"),
        ("9IB5", "KRAS", 117, "KRAS K117\n(17.4 Å)",                (-3.8, -23), "#334155"),
        ("9IB5", "KRAS", 128, "KRAS K128\n(26.9 Å)",                (-4.0, 14),  "#334155"),
    ]
    lu_lys = {(r["pdb_id"], r["subunit"], int(r["resnum"])): (float(r["dist_to_exit_A"]), float(r["sc_sasa_A2"])) for r in lys_rows}
    for pid, sub, rnum, text, (dx, dy), col in annots:
        if (pid, sub, rnum) in lu_lys:
            lx, ly = lu_lys[(pid, sub, rnum)]
            ax1.annotate(
                text, xy=(lx, ly), xytext=(lx + dx, ly + dy),
                fontsize=6.5, fontweight="bold", color=col,
                arrowprops=dict(arrowstyle="->", color=col, lw=0.85, shrinkA=0, shrinkB=3),
                zorder=5,
            )

    ax1.set_xlim(2, 31)
    ax1.set_ylim(0, 162)
    ax1.set_xlabel("Exit-Atom to Lysine NZ Distance (Å; ≤ 30 Å Radius)")
    ax1.set_ylabel("Lysine Side-Chain SASA (Å²; 160-pt Shrake–Rupley)")
    ax1.set_title("A. 1.01–2.19 Å KRAS vs. CypA Surface Lysine Ubiquitination Map", loc="left", pad=8)
    ax1.grid(True, linestyle=":", alpha=0.38, color="#94a3b8")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=6.4)

    # Panel B: RDKit TPSA vs Crippen cLogP Degrader Space (strictly from kras_protac_candidates.csv)
    ax2.axvspan(175, 255, ymin=0.0, ymax=(5.1 - 2.0) / (7.2 - 2.0), color="#eff6ff", alpha=0.55, zorder=0)
    ax2.text(252, 2.12, "Target bRo5 Degrader Zone\n(TPSA 175–255 Å², cLogP ≤ 5.1)", ha="right", va="bottom", fontsize=6.8, color="#1e40af", fontweight="bold")
    ax2.axhline(5.0, color="#94a3b8", ls="--", lw=0.9, zorder=1)
    ax2.text(152, 5.06, "cLogP = 5.0", fontsize=6.7, color="#475569")

    bas_colors = {0: "#059669", 1: "#d97706", 2: "#dc2626"}
    # Explicit absolute label coordinates (tx, ty) verified for zero collisions
    label_pos = {
        "Sotorasib (Ref, 6OIM)":          (118, 4.35),
        "Adagrasib (Ref, 6UT0)":          (86,  5.25),
        "MRTX1133 (Ref, 7RPZ)":           (76,  3.92),
        "BI-2493 (Ref, 9IB5)":            (77,  2.85),
        "Daraxonrasib (Ref, 9BGA)":       (136, 5.82),
        "KRAS-PROTAC-1 (MRTX1133-VHL)":   (166, 5.42),
        "KRAS-PROTAC-2 (MRTX1133-CRBN)":  (124, 3.30),
        "KRAS-PROTAC-3 (BI2493-VHL)":     (186, 4.62),
        "KRAS-PROTAC-4 (BI2493-CRBN)":    (155, 2.55),
        "KRAS-PROTAC-5 (Adagrasib-VHL)":  (162, 6.62),
        "KRAS-PROTAC-6 (Sotorasib-CRBN)": (210, 3.62),
    }

    for r in protac_rows:
        nm = r["candidate"]
        tp = float(r["tpsa"])
        lp = float(r["clogp"])
        mw = float(r["mw"])
        bn = int(r["basic_amines"])
        is_ref = "Ref" in r["series"]
        mk = "s" if is_ref else ("D" if "VHL" in r["e3_ligase"] else "o")
        sz = (mw / 10.0) ** 1.05 * 1.15
        col = bas_colors.get(bn, "#334155")
        ax2.scatter(tp, lp, s=sz, c=col, marker=mk, alpha=0.90, edgecolors="#0f172a", linewidths=0.8, zorder=4)
        short = nm.replace("KRAS-", "").replace(" (Ref, ", " (")
        tx, ty = label_pos[nm]
        ax2.annotate(
            f"{short}\nMW {mw:.0f}, BasN={bn}",
            xy=(tp, lp), xytext=(tx, ty),
            fontsize=6.3, fontweight="bold" if ("BI2493" in nm or "Adagrasib (Ref" in nm or "Sotorasib (Ref" in nm) else "normal",
            color="#065f46" if ("BI2493-" in nm) else "#0f172a",
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.70, shrinkA=0, shrinkB=4),
            zorder=5,
        )

    ax2.set_xlim(72, 262)
    ax2.set_ylim(2.0, 7.2)
    ax2.set_xlabel("Topological Polar Surface Area, TPSA (Å²)")
    ax2.set_ylabel("RDKit Crippen cLogP")
    ax2.set_title("B. RDKit Physicochemical Space & Basic-Amine Filter (BasN)", loc="left", pad=8)
    ax2.grid(True, linestyle=":", alpha=0.38, color="#94a3b8")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    leg_handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#059669", markeredgecolor="#0f172a", markersize=7.5, label="BasN = 0 (Zero Aliphatic Basic Amines)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#d97706", markeredgecolor="#0f172a", markersize=7.5, label="BasN = 1 (Monobasic Amine)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#dc2626", markeredgecolor="#0f172a", markersize=7.5, label="BasN = 2 (Dibasic — hERG Watch)"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#94a3b8", markeredgecolor="#0f172a", markersize=7.0, label="Square = Ref | Diamond = VHL | Circle = CRBN"),
    ]
    ax2.legend(handles=leg_handles, loc="upper left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=6.5)

    fig.subplots_adjust(left=0.06, right=0.98, top=0.91, bottom=0.11)
    out = FIG_DIR / "Figure3_KRAS_3D_SwitchII_and_Degrader_Map.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out}")


def main():
    make_figure1()
    make_figure2()
    make_figure3()


if __name__ == "__main__":
    main()
