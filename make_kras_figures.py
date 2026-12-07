"""Generate 300-DPI publication figures (Figures 1-3) for the KRAS Verified AI Target-Triage preprint strictly from tracked CSV files."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.6,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.6,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.8,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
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

    fig = plt.figure(figsize=(15.4, 7.0), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[0.96, 1.48], wspace=0.26)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    # Panel A: Strictly Somatic KRAS-Mutant NSCLC (n=35) vs CRC (n=34) DepMap Essentiality (%)
    panel_genes = [
        "KRAS", "MYC", "BCL2L1", "CCND1", "CDK4", "PTPN11", "PIK3CA", "MCL1",
        "YAP1", "RAF1", "ERBB2", "SHOC2", "EGFR", "BRAF", "SOS1", "BCL2",
    ][::-1]
    y = np.arange(len(panel_genes))
    h = 0.37
    nsclc_vals = [float(depmap[g]["nsclc_kras_mut_pct"]) for g in panel_genes]
    crc_vals = [float(depmap[g]["crc_kras_mut_pct"]) for g in panel_genes]
    r_crc = [float(depmap[g]["pearson_r_with_KRAS_crc"]) for g in panel_genes]

    ax1.barh(y + h / 2, nsclc_vals, height=h, color="#1d4ed8", alpha=0.88, label="NSCLC KRAS-mut (n = 35)")
    ax1.barh(y - h / 2, crc_vals, height=h, color="#dc2626", alpha=0.86, label="CRC KRAS-mut (n = 34)")

    for i, (nv, cv, rc, g) in enumerate(zip(nsclc_vals, crc_vals, r_crc, panel_genes)):
        if nv >= 84:
            ax1.text(nv - 2.0, i + h / 2, f"{nv:.0f}%", va="center", ha="right", fontsize=6.7, color="white", fontweight="bold")
        else:
            ax1.text(nv + 1.3, i + h / 2, f"{nv:.0f}%", va="center", ha="left", fontsize=6.7, color="#1e3a8a")
        if cv >= 84:
            ax1.text(cv - 2.0, i - h / 2, f"{cv:.0f}%", va="center", ha="right", fontsize=6.7, color="white", fontweight="bold")
        else:
            ax1.text(cv + 1.3, i - h / 2, f"{cv:.0f}%", va="center", ha="left", fontsize=6.7, color="#991b1b")
        if g in ("RAF1", "SHOC2", "YAP1", "BRAF"):
            sign_r = f"+{rc:.2f}" if rc >= 0 else f"−{abs(rc):.2f}"
            ax1.text(
                98.5, i, f"CRC r={sign_r}", va="center", ha="right", fontsize=6.5,
                fontweight="bold", color="#7c2d12" if rc > 0 else "#475569",
                bbox=dict(boxstyle="round,pad=0.16", fc="#fff7ed" if rc > 0 else "#f1f5f9", ec="#fdba74" if rc > 0 else "#cbd5e1", lw=0.6),
            )

    ax1.set_yticks(y)
    ax1.set_yticklabels(panel_genes, fontweight="bold", fontsize=7.9)
    ax1.set_xlim(0, 100)
    ax1.set_xticks([0, 20, 40, 60, 80, 100])
    ax1.set_xticklabels(["0%", "20%", "40%", "60%", "80%", "100%"])
    ax1.set_xlabel("Essential KRAS-Mutant Lines (Chronos geneEffect < −0.5)")
    ax1.set_title("A. Broad DepMap: Somatic KRAS-Mutant NSCLC vs. CRC", loc="left", pad=8)
    ax1.grid(axis="x", linestyle="--", alpha=0.35, color="#94a3b8")
    ax1.set_axisbelow(True)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=7.4)

    # Panel B: Four-Cohort Human KRASi RNA-Seq Audit Heatmap (9 focal contrasts including RMC-6291)
    contrasts = [
        ("H2122_Sotorasib_vs_Veh",              "H2122\nSoto 7d\n(NSCLC)"),
        ("H2122_Sotorasib+Avutometinib_vs_Veh", "H2122\nSoto+Avuto\n(NSCLC)"),
        ("H2122_RMC6291_24h",                   "H2122\nRMC-6291\n(NSCLC)"),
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
            ax2.text(j, i, txt_val, ha="center", va="center", fontsize=6.0, color=clr, fontweight="bold" if st else "normal")

    for sep in [6.5, 12.5, 20.5]:
        ax2.axhline(sep, color="#0f172a", lw=1.2)

    ax2.set_xticks(range(len(contrasts)))
    ax2.set_xticklabels([lbl for _, lbl in contrasts], fontsize=6.5, fontweight="bold")
    ax2.set_yticks(range(len(hm_genes)))
    ax2.set_yticklabels(hm_genes, fontsize=7.5, fontweight="bold")
    ax2.set_title("B. Four-Cohort KRASi RNA-Seq Proxy Audit (83 Analyzed / 165 Loaded; *q<0.05)", loc="left", pad=8)

    mods = [
        (3.0, "MAPK\nOutput"),
        (9.5, "Cell Cycle\n(Refutes AI\nPROTAC +)"),
        (16.5, "KRAS / RTK\nFeedback"),
        (21.5, "Escape"),
    ]
    for ym, mlbl in mods:
        ax2.text(len(contrasts) - 0.35, ym, mlbl, va="center", ha="left", fontsize=6.6, color="#334155", fontweight="bold")

    cbar = fig.colorbar(im, ax=ax2, fraction=0.026, pad=0.13)
    cbar.set_label("Empirical log₂ Fold Change (Treatment vs. Vehicle)", fontsize=7.6)
    cbar.set_ticks([-3, -2, -1, 0, 1, 2, 3])
    cbar.set_ticklabels(["−3", "−2", "−1", "0", "+1", "+2", "+3"])

    fig.subplots_adjust(left=0.065, right=0.915, top=0.91, bottom=0.12)
    out = FIG_DIR / "Figure1_KRAS_DepMap_and_GEO_Audit.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out}")


def make_figure2():
    rows = load_csv("faers_kras_results.csv")
    comp = {(r["stratum"], r["drug_or_comparison"], r["endpoint"]): r for r in rows if r["analysis_type"] == "Comparator_ROR_API_ReportLevel"}
    ddi = {(r["stratum"], r["drug_or_comparison"], r["endpoint"]): r for r in rows if r["analysis_type"] == "Fisher_DDI_Dedup_Disjoint"}

    fig = plt.figure(figsize=(15.6, 7.2), facecolor="white")
    # 3-column GridSpec: Panel A | Panel B forest axis (clean log bounds) | Panel B aligned text column (zero trailing ticks!)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.02, 0.92, 0.56], wspace=0.06)
    ax1 = fig.add_subplot(gs[0, 0])
    # Add gap between Panel A and Panel B via subplot positioning after creation
    ax2 = fig.add_subplot(gs[0, 1])
    ax2_txt = fig.add_subplot(gs[0, 2])

    # Panel A: NSCLC-Stratified API Report-Level Active Comparators (N = 186,636)
    drugs = ["sotorasib", "adagrasib", "osimertinib", "lorlatinib", "pembrolizumab", "docetaxel"]
    drug_labels = ["Sotorasib", "Adagrasib", "Osimertinib", "Lorlatinib", "Pembrolizumab", "Docetaxel"]
    endpoints = [
        ("Broad_Hepatotoxicity",        "Broad Hepatotoxicity",        "#dc2626", "o"),
        ("Hepatotoxicity_DILI_Cluster", "Hepatotoxicity / DILI",       "#7f1d1d", "s"),
        ("Nephrotoxicity_AKI",          "Nephrotoxicity / AKI",        "#2563eb", "^"),
        ("QTc_TdP",                     "QTc / TdP",                   "#7c3aed", "D"),
        ("Pneumonitis_ILD",             "Pneumonitis / ILD",           "#0d9488", "v"),
    ]

    offsets = np.linspace(0.28, -0.28, len(endpoints))
    y_base = np.arange(len(drugs))[::-1]
    x_min_a = 0.08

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

            # Draw marker & right CI cleanly; if left CI < 0.095 draw clean inward truncation arrow with zero spine clipping
            left_trunc = lo < 0.095
            lo_draw = 0.098 if left_trunc else lo
            ax1.plot([lo_draw, hi], [yi, yi], color=col, lw=1.35, zorder=2)
            # Right cap always
            ax1.plot([hi, hi], [yi - 0.055, yi + 0.055], color=col, lw=1.2, zorder=2)
            if left_trunc:
                ax1.annotate(
                    "", xy=(0.083, yi), xytext=(0.105, yi),
                    arrowprops=dict(arrowstyle="-|>", color=col, lw=1.15, mutation_scale=7.5),
                    zorder=3,
                )
            else:
                ax1.plot([lo_draw, lo_draw], [yi - 0.055, yi + 0.055], color=col, lw=1.2, zorder=2)

            ax1.scatter(
                [ror], [yi], color=col, marker=mk, s=30,
                label=elbl if idx == 0 else None, zorder=4,
            )

            if (dr == "sotorasib" and ep in ("Broad_Hepatotoxicity", "Hepatotoxicity_DILI_Cluster")) or \
               (dr == "adagrasib" and ep in ("Nephrotoxicity_AKI", "QTc_TdP")) or \
               (dr == "osimertinib" and ep == "QTc_TdP") or \
               (dr == "pembrolizumab" and ep == "Pneumonitis_ILD"):
                ax1.text(hi * 1.10, yi, f"{ror:.2f} ({pct:.1f}%)", va="center", ha="left", fontsize=6.4, color=col, fontweight="bold")

    ax1.set_xscale("log")
    ax1.set_xlim(x_min_a, 28)
    ax1.set_xticks([0.1, 0.25, 0.5, 1, 2, 5, 10, 20])
    ax1.set_xticklabels(["0.1", "0.25", "0.5", "1", "2", "5", "10", "20"])
    ax1.xaxis.set_minor_locator(mticker.NullLocator())
    ax1.set_yticks(y_base)
    ax1.set_yticklabels(drug_labels, fontweight="bold", fontsize=8.3)
    for yb in y_base[:-1] - 0.5:
        ax1.axhline(yb, color="#e2e8f0", lw=0.7)
    ax1.set_xlabel("NSCLC-Stratified API Report-Level ROR (95% CI, log scale)")
    ax1.set_title("A. NSCLC API Report-Level Comparators (N = 186,636)", loc="left", pad=8)
    ax1.grid(axis="x", linestyle=":", alpha=0.4, color="#94a3b8")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=6.7, ncol=1)

    # Panel B: Strictly Patient-Deduplicated, Entry-Level Suspect, Disjoint Fisher DDIs + Duplicate Forensics
    ddi_specs = [
        ("NSCLC_Entry", "Sotorasib+IO vs Sotorasib(no IO)",          "Hepatotoxicity_DILI_Cluster", "Soto+IO vs Soto(no IO)\nHepatotoxicity / DILI [NSCLC]",       "#b91c1c", False),
        ("NSCLC_Entry", "Sotorasib+IO vs Adagrasib+IO",              "Hepatotoxicity_DILI_Cluster", "Soto+IO vs Ada+IO (Disj.)\nHepatotoxicity / DILI [NSCLC]",    "#dc2626", False),
        ("NSCLC_Entry", "Sotorasib+IO vs Sotorasib(no IO)",          "Broad_Hepatotoxicity",        "Soto+IO vs Soto(no IO)\nBroad Hepatotoxicity [NSCLC]",        "#ea580c", False),
        ("NSCLC_Entry", "Adagrasib+IO vs Adagrasib(no IO)",          "Broad_Hepatotoxicity",        "Ada+IO vs Ada(no IO)\nBroad Hepatotoxicity [NSCLC]",          "#d97706", False),
        ("NSCLC_Entry", "Sotorasib(no IO) vs Adagrasib(no IO)",      "Broad_Hepatotoxicity",        "Soto(no IO) vs Ada(no IO)\nBroad Hepato [NSCLC Disj.]",       "#c2410c", False),
        ("NSCLC_Entry", "Sotorasib(no IO) vs Adagrasib(no IO)",      "Nephrotoxicity_AKI",          "Soto(no IO) vs Ada(no IO)\nNephro / AKI [NSCLC Disj.]",       "#2563eb", False),
        ("NSCLC_Entry", "Sotorasib(no IO) vs Adagrasib(no IO)",      "QTc_TdP",                     "Soto(no IO) vs Ada(no IO)\nQTc / TdP [NSCLC Disj.]",          "#7c3aed", False),
        ("NSCLC_Entry", "Sotorasib vs Adagrasib (PPI/H2 Co-Rep)",    "PPI_H2_CoReporting",          "Soto vs Ada (PPI/H2)\nRel. Co-Reporting [NSCLC Disj.]",       "#475569", False),
        ("CRC_Entry",   "Adagrasib+Cetux vs Sotorasib+Panit",        "Nephrotoxicity_AKI",          "Ada+Cetux vs Soto+Panit\nNephro / AKI [CRC Disj.]",           "#1d4ed8", False),
        ("Global",      "Sotorasib+Panit vs Sotorasib(no Panit)",    "Cutaneous_SCAR_Cluster",      "Soto+Panit vs Soto(no Panit)\nCutaneous / SCAR [Global]",     "#be185d", False),
        ("NSCLC_Entry", "Sotorasib+IO vs Adagrasib+IO",              "Pneumonitis_ILD",             "Forensics Null: Soto+IO vs Ada+IO\nPneumonitis / ILD [Dedup]","#64748b", True),
        ("NSCLC_Entry", "Adagrasib+QTc_Drugs vs Adagrasib(no QTc)",  "QTc_TdP",                     "Forensics Null: Ada+QTc vs no QTc\nQTc / TdP [Dedup]",        "#64748b", True),
    ][::-1]

    y2 = np.arange(len(ddi_specs))
    x_lo_b, x_hi_b = 0.028, 78.0
    ax2.axvline(1.0, color="#64748b", ls="--", lw=1.0, zorder=1)
    # Subtle shaded band separating the two duplicate-forensics collapsed null rows at bottom
    ax2.axhspan(-0.55, 1.5, color="#f1f5f9", alpha=0.85, zorder=0)
    ax2_txt.axhspan(-0.55, 1.5, color="#f1f5f9", alpha=0.85, zorder=0)
    ax2.axhline(1.5, color="#94a3b8", ls=":", lw=0.9, zorder=1)
    ax2_txt.axhline(1.5, color="#94a3b8", ls=":", lw=0.9, zorder=1)

    for i, (st, comp_nm, ep, lbl, col, is_null) in enumerate(ddi_specs):
        r = ddi[(st, comp_nm, ep)]
        odds = float(r["ror_or_fisher_or"])
        uncorr = r["uncorrected_or"]
        lo = float(r["ci95_low"])
        hi = float(r["ci95_high"])
        pv = float(r["p_value"])
        p1, p2 = float(r["group1_pct"]), float(r["group2_pct"])

        left_trunc = lo < 0.036
        right_trunc = hi > 64.0
        lo_draw = 0.038 if left_trunc else lo
        hi_draw = 60.0 if right_trunc else hi

        ax2.plot([lo_draw, hi_draw], [i, i], color=col, lw=1.45, ls="--" if is_null else "-", zorder=2)
        if left_trunc:
            ax2.annotate("", xy=(0.029, i), xytext=(0.042, i), arrowprops=dict(arrowstyle="-|>", color=col, lw=1.2, mutation_scale=8), zorder=3)
        else:
            ax2.plot([lo_draw, lo_draw], [i - 0.14, i + 0.14], color=col, lw=1.25, zorder=2)
        if right_trunc:
            ax2.annotate("", xy=(74.0, i), xytext=(56.0, i), arrowprops=dict(arrowstyle="-|>", color=col, lw=1.2, mutation_scale=8), zorder=3)
        else:
            ax2.plot([hi_draw, hi_draw], [i - 0.14, i + 0.14], color=col, lw=1.25, zorder=2)

        ax2.scatter(
            [odds], [i], color="white" if is_null else col, edgecolors=col,
            linewidths=1.4 if is_null else 0.6, marker="o", s=34, zorder=4,
        )

        p_str = f"p={pv:.1e}" if pv < 0.001 else (f"p={pv:.3f}" if pv < 0.995 else "p=1.00")
        or_str = f"OR {odds:.2f}†" if uncorr == "inf" else f"OR {odds:.2f}"
        note = f"{or_str} ({p1:.1f}% vs {p2:.1f}%, {p_str})"
        ax2_txt.text(0.02, i, note, va="center", ha="left", fontsize=6.5,
                     color="#475569" if is_null else "#0f172a",
                     fontstyle="italic" if is_null else "normal")

    ax2.set_xscale("log")
    ax2.set_xlim(x_lo_b, x_hi_b)
    ax2.set_ylim(-0.6, len(ddi_specs) - 0.4)
    ax2.set_xticks([0.05, 0.1, 0.25, 0.5, 1, 2, 4, 8, 16, 32, 64])
    ax2.set_xticklabels(["0.05", "0.1", "0.25", "0.5", "1", "2", "4", "8", "16", "32", "64"], fontsize=7.0)
    ax2.xaxis.set_minor_locator(mticker.NullLocator())
    ax2.set_yticks(y2)
    ax2.set_yticklabels([x[3] for x in ddi_specs], fontsize=6.5, fontweight="bold", linespacing=1.08)
    ax2.set_xlabel("Patient-Deduplicated Disjoint Fisher OR (95% CI, log scale)")
    ax2.set_title("B. Patient-Deduplicated Entry-Suspect DDIs & Forensics", loc="left", pad=8)
    ax2.grid(axis="x", linestyle=":", alpha=0.4, color="#94a3b8")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    ax2_txt.set_xlim(0, 1)
    ax2_txt.set_ylim(-0.6, len(ddi_specs) - 0.4)
    ax2_txt.axis("off")
    ax2_txt.text(0.02, -0.45, "†0.5 continuity-corrected OR (uncorr = ∞)", fontsize=5.8, color="#64748b", va="top")

    # Adjust positions cleanly so Panel A and Panel B have comfortable label separation while ax2 and ax2_txt sit seamlessly adjacent
    fig.subplots_adjust(left=0.075, right=0.99, top=0.91, bottom=0.11)
    p1 = ax1.get_position()
    p2 = ax2.get_position()
    p3 = ax2_txt.get_position()
    # Give Panel A slightly leftwards width and create generous room for Panel B y-labels
    ax1.set_position([0.075, 0.11, 0.34, 0.80])
    ax2.set_position([0.555, 0.11, 0.245, 0.80])
    ax2_txt.set_position([0.800, 0.11, 0.195, 0.80])

    out = FIG_DIR / "Figure2_KRAS_Stratified_FAERS_Forest_Plot.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out}")


def make_figure3():
    lys_rows = load_csv("kras_pdb_lysines.csv")
    protac_rows = load_csv("kras_protac_candidates.csv")

    fig = plt.figure(figsize=(15.0, 7.0), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.08, 1.02], wspace=0.25)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    # Panel A: KRAS vs CypA Surface Lysine Accessibility (including Elironrasib 9BFX counter-example!)
    ax1.axhspan(40, 164, color="#ecfdf5", alpha=0.45, zorder=0)
    ax1.axhline(40.0, color="#059669", ls="--", lw=1.0, zorder=1)
    ax1.text(30.4, 42.2, "Accessibility Threshold (≥ 40 Å²)", ha="right", va="bottom", fontsize=6.8, color="#047857", fontweight="bold")

    series_cfg = [
        ("9IB5", "KRAS", "BI-2493 OFF (9IB5 N30, 92.1% SASA) — KRAS Lys",        "#0f766e", "o", 66),
        ("7RPZ", "KRAS", "MRTX1133 OFF (7RPZ C30, 88.0% SASA) — KRAS Lys",       "#1d4ed8", "s", 62),
        ("6UT0", "KRAS", "Adagrasib OFF (6UT0 C37, 88.8% SASA) — KRAS Lys",      "#7c3aed", "^", 60),
        ("9RKC", "KRAS", "ACBI4 KRAS(ON) VHL Ternary (9RKC C45) — KRAS Lys",     "#0284c7", "D", 56),
        ("9BFX", "KRAS", "Elironrasib ON (9BFX C18, 89.6%) — KRAS Lys",          "#0891b2", "v", 60),
        ("9BGA", "KRAS", "Daraxonrasib ON (9BGA C39, 70.4%) — KRAS Lys",         "#d97706", "P", 70),
        ("9BGA", "CypA", "Daraxonrasib ON (9BGA C39) — CypA Bystander Lys",      "#dc2626", "X", 76),
    ]
    for pid, sub, lbl, col, mk, sz in series_cfg:
        pts = [r for r in lys_rows if r["pdb_id"] == pid and r["subunit"] == sub]
        xs = [float(r["dist_to_exit_A"]) for r in pts]
        ys = [float(r["sc_sasa_A2"]) for r in pts]
        ax1.scatter(xs, ys, c=col, marker=mk, s=sz, alpha=0.88, edgecolors="white", linewidths=0.6, label=lbl, zorder=3)

    # Zero-crossing explicit absolute coordinates (tx, ty) verified against every nearby label & point
    lu_lys = {(r["pdb_id"], r["subunit"], int(r["resnum"])): (float(r["dist_to_exit_A"]), float(r["sc_sasa_A2"])) for r in lys_rows}
    annots = [
        ("9IB5", "KRAS", 88,  "KRAS K88 (BI-2493:\n6.7 Å, 138 Å²)",           (9.8,  147.0), "#0f766e"),
        ("9RKC", "KRAS", 88,  "K88 (ACBI4: 5.6 Å)",                           (2.5,  118.5), "#0284c7"),
        ("7RPZ", "KRAS", 88,  "KRAS K88\n(MRTX1133: 5.1 Å)",                  (2.5,   74.5), "#1d4ed8"),
        ("9BFX", "KRAS", 88,  "9BFX Elironrasib\nK88 (6.6 Å)",                (7.6,   89.0), "#0891b2"),
        ("9BGA", "CypA", 118, "CypA K118\n(11.0 Å, 106 Å²)",                  (12.6, 127.0), "#dc2626"),
        ("9BGA", "CypA", 125, "CypA K125\n(12.6 Å)",                          (13.2,  65.0), "#dc2626"),
        ("9BGA", "KRAS", 88,  "KRAS K88 retreats\nto 21.0 Å in 9BGA",         (18.2, 128.0), "#b45309"),
        ("9IB5", "KRAS", 117, "KRAS K117\n(17.4 Å)",                          (12.5,  25.0), "#334155"),
        ("9IB5", "KRAS", 128, "KRAS K128\n(26.9 Å)",                          (23.5, 146.5), "#334155"),
    ]
    for pid, sub, rnum, text, (tx, ty), col in annots:
        if (pid, sub, rnum) in lu_lys:
            lx, ly = lu_lys[(pid, sub, rnum)]
            ax1.annotate(
                text, xy=(lx, ly), xytext=(tx, ty),
                fontsize=6.3, fontweight="bold", color=col,
                arrowprops=dict(arrowstyle="->", color=col, lw=0.85, shrinkA=1, shrinkB=4),
                zorder=5,
            )

    ax1.set_xlim(2, 31)
    ax1.set_ylim(0, 164)
    ax1.set_xlabel("Exit-Atom to Lysine NZ Distance (Å; ≤ 30 Å Radius)")
    ax1.set_ylabel("Lysine Side-Chain SASA (Å²; 160-pt Shrake–Rupley)")
    ax1.set_title("A. 1.01–2.19 Å KRAS vs. CypA Surface Lysine Map", loc="left", pad=8)
    ax1.grid(True, linestyle=":", alpha=0.38, color="#94a3b8")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    # Place legend completely clear below x-axis so ZERO points are obscured
    ax1.legend(
        loc="upper center", bbox_to_anchor=(0.49, -0.145),
        frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=6.1, ncol=2, columnspacing=0.9,
    )

    # Panel B: RDKit TPSA vs Crippen cLogP Degrader Space
    ax2.axvspan(175, 255, ymin=0.0, ymax=(5.1 - 2.0) / (7.2 - 2.0), color="#eff6ff", alpha=0.55, zorder=0)
    ax2.text(252, 2.12, "Target bRo5 Degrader Zone\n(TPSA 175–255 Å², cLogP ≤ 5.1)", ha="right", va="bottom", fontsize=6.7, color="#1e40af", fontweight="bold")
    ax2.axhline(5.0, color="#94a3b8", ls="--", lw=0.9, zorder=1)
    ax2.text(152, 5.06, "cLogP = 5.0", fontsize=6.6, color="#475569")

    bas_colors = {0: "#059669", 1: "#d97706", 2: "#dc2626"}
    # PROTAC-2 cleanly placed right next to its own marker (185.9, 3.81) and completely clear of BI-2493 (116.9, 3.40)
    label_pos = {
        "Sotorasib (Ref, 6OIM)":          (118, 4.38),
        "Adagrasib (Ref, 6UT0)":          (86,  5.25),
        "MRTX1133 (Ref, 7RPZ)":           (75,  3.95),
        "BI-2493 (Ref, 9IB5)":            (76,  2.75),
        "Daraxonrasib (Ref, 9BGA)":       (136, 5.82),
        "KRAS-PROTAC-1 (MRTX1133-VHL)":   (166, 5.42),
        "KRAS-PROTAC-2 (MRTX1133-CRBN)":  (144, 3.25),
        "KRAS-PROTAC-3 (BI2493-VHL)":     (184, 4.62),
        "KRAS-PROTAC-4 (BI2493-CRBN)":    (150, 2.48),
        "KRAS-PROTAC-5 (Adagrasib-VHL)":  (160, 6.60),
        "KRAS-PROTAC-6 (Sotorasib-CRBN)": (208, 3.60),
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
            fontsize=6.2, fontweight="bold" if ("BI2493" in nm or "Adagrasib (Ref" in nm or "Sotorasib (Ref" in nm) else "normal",
            color="#065f46" if ("BI2493-" in nm) else "#0f172a",
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.72, shrinkA=1, shrinkB=5),
            zorder=5,
        )

    ax2.set_xlim(72, 262)
    ax2.set_ylim(2.0, 7.2)
    ax2.set_xlabel("Topological Polar Surface Area, TPSA (Å²)")
    ax2.set_ylabel("RDKit Crippen cLogP")
    ax2.set_title("B. In-Silico RDKit Physicochemical Space & BasN Filter", loc="left", pad=8)
    ax2.grid(True, linestyle=":", alpha=0.38, color="#94a3b8")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    leg_handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#059669", markeredgecolor="#0f172a", markersize=7.2, label="BasN = 0 (Zero Aliphatic Basic Amines)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#d97706", markeredgecolor="#0f172a", markersize=7.2, label="BasN = 1 (Monobasic Amine)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#dc2626", markeredgecolor="#0f172a", markersize=7.2, label="BasN = 2 (Dibasic — hERG Watch)"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#94a3b8", markeredgecolor="#0f172a", markersize=6.8, label="Square = Ref | Diamond = VHL | Circle = CRBN"),
    ]
    ax2.legend(handles=leg_handles, loc="upper left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=6.3)

    fig.subplots_adjust(left=0.06, right=0.98, top=0.92, bottom=0.22)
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
