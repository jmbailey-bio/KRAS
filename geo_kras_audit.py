"""Four-cohort human KRAS-mutant NSCLC, CRC, and PDAC bulk RNA-seq audit of CellGemma predictions via NCBI GEO (83 unique analyzed profiles within 165 loaded across 4 datasets; per-contrast 33-gene and global 561-test BH-FDR)."""

import csv
import gzip
import math
import tarfile
import urllib.request
from pathlib import Path

import numpy as np
from scipy.stats import ttest_ind

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "geo"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

AUDIT_GENES = [
    # MAPK transcriptional output (expected deep collapse)
    "DUSP6", "ETV5", "ETV4", "SPRY4", "FOSL1", "PHLDA1", "DUSP4", "EGR1", "AREG", "MYC",
    # Cell-cycle / mitotic surge audit (testing CellGemma KRAS_PROTAC +CCNB1/+DLGAP5/+TYMS/+ZWINT hallucination via pharmacologic KRASi proxy cohorts)
    "CCND1", "MKI67", "CCNB1", "DLGAP5", "TYMS", "ZWINT", "CDK4",
    # Adaptive RTK / SHP2 / KRAS rebound audit (testing CellGemma -MET/-EGFR/-PTPN11/-KRAS collapse)
    "KRAS", "EGFR", "ERBB2", "ERBB3", "MET", "IGF1R", "PTPN11", "SOS1",
    # Hippo-YAP1 / EMT / quiescence & stress
    "YAP1", "CDH1", "VIM", "DDIT4", "TXNIP", "GADD45B",
    # Survival / anti-apoptotic dependencies
    "BCL2L1", "MCL1",
]

URLS = {
    "GSE345564_raw.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE345nnn/GSE345564/suppl/GSE345564_Sample_by_gene_count_matrix-rawCounts_data.csv.gz",
    "GSE225059_RAW.tar":    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE225nnn/GSE225059/suppl/GSE225059_RAW.tar",
    "GSE301148_norm.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE301nnn/GSE301148/suppl/GSE301148_AsPC-1_Normcounts.txt.gz",
    "GSE315010_h2122.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/GSE315010/suppl/GSE315010_NCI_H2122_merged_raw_counts.csv.gz",
}


def download(fname: str) -> Path:
    p = CACHE_DIR / fname
    if not p.exists():
        req = urllib.request.Request(URLS[fname], headers={"User-Agent": "jmbailey-bio-kras/1.0"})
        with urllib.request.urlopen(req, timeout=120) as r:
            p.write_bytes(r.read())
    return p


def bh_fdr(pvals: list[float]) -> list[float]:
    n = len(pvals)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [1.0] * n
    prev = 1.0
    for rank_rev, idx in enumerate(reversed(order), start=1):
        rank = n - rank_rev + 1
        val = min(prev, pvals[idx] * n / rank)
        q[idx] = val
        prev = val
    return q


def evaluate_contrast(cohort: str, lineage: str, model: str, exposure: str, contrast: str,
                      ctrl_mat: dict[str, list[float]], treat_mat: dict[str, list[float]],
                      n_ctrl: int, n_treat: int) -> list[dict]:
    tmp = []
    for g in AUDIT_GENES:
        c = np.array(ctrl_mat.get(g, []), dtype=float)
        t = np.array(treat_mat.get(g, []), dtype=float)
        if len(c) < 2 or len(t) < 2:
            continue
        lfc = float(np.mean(t) - np.mean(c))
        if np.std(t) == 0 and np.std(c) == 0:
            pval = 1.0
        else:
            _, pval = ttest_ind(t, c, equal_var=False)
            if math.isnan(pval):
                pval = 1.0
        tmp.append({
            "cohort": cohort,
            "lineage": lineage,
            "model": model,
            "exposure": exposure,
            "contrast": contrast,
            "gene": g,
            "n_ctrl": n_ctrl,
            "n_treat": n_treat,
            "mean_ctrl_log2": round(float(np.mean(c)), 4),
            "mean_treat_log2": round(float(np.mean(t)), 4),
            "log2fc": round(lfc, 4),
            "p_value": float(pval),
        })
    # Primary BH-FDR: per-contrast 33-gene family
    qvals = bh_fdr([r["p_value"] for r in tmp])
    for r, q in zip(tmp, qvals):
        r["q_value"] = float(q)
    return tmp


def load_gse345564():
    """NSCLC NCI-H2122 (KRAS G12C) CDX: 7-day once-daily oral dosing (16 analyzed of 32 loaded; excludes non-KRASi monotherapy/non-sotorasib arms)."""
    p = download("GSE345564_raw.csv.gz")
    ensg_to_sym = {}
    raw_by_sym = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        reader = csv.reader(f)
        hdr = next(reader)
        sample_cols = hdr[9:]
        lib_totals = np.zeros(len(sample_cols), dtype=float)
        temp_rows = []
        for row in reader:
            ensg = row[0].split(".")[0].strip()
            sym = row[1].strip()
            if ensg and sym:
                ensg_to_sym[ensg] = sym
            vals = np.array([float(x) for x in row[9:]], dtype=float)
            lib_totals += vals
            if sym in AUDIT_GENES:
                temp_rows.append((sym, vals))

    for sym, vals in temp_rows:
        if sym not in raw_by_sym or vals.sum() > raw_by_sym[sym].sum():
            raw_by_sym[sym] = vals

    col_idx = {c: i for i, c in enumerate(sample_cols)}
    arms = {
        "Vehicle":                 [f"P25_28953_T2_{k}" for k in range(1, 5)],
        "Sotorasib":               [f"P25_28953_T2_{k}" for k in range(5, 9)],
        "Sotorasib+Avutometinib":  [f"P25_28953_T2_{k}" for k in range(17, 21)],
        "Soto+Avuto+VS4718":       [f"P25_28953_T2_{k}" for k in range(29, 33)],
    }
    analyzed_samples = set()
    for s_list in arms.values():
        analyzed_samples.update(s_list)

    def arm_log2cpm(cols):
        idxs = [col_idx[c] for c in cols]
        out = {}
        for g, vals in raw_by_sym.items():
            cpm = (vals[idxs] / lib_totals[idxs]) * 1e6
            out[g] = list(np.log2(cpm + 1.0))
        return out

    ctrl = arm_log2cpm(arms["Vehicle"])
    rows = []
    for name in ["Sotorasib", "Sotorasib+Avutometinib", "Soto+Avuto+VS4718"]:
        tr = arm_log2cpm(arms[name])
        rows.extend(evaluate_contrast(
            "GSE345564", "NSCLC", "NCI-H2122 (G12C CDX)", "7d QD (2h post last)", f"H2122_{name}_vs_Veh",
            ctrl, tr, len(arms["Vehicle"]), len(arms[name])
        ))
    return rows, ensg_to_sym, len(sample_cols), len(analyzed_samples)


def load_gse225059(ensg_to_sym: dict[str, str]):
    """CRC SW837 & NSCLC NCI-H2122 (KRAS G12C) CDX: 4h-48h Adagrasib +/- Cetuximab / TNO155 / BI-3406 (43 analyzed of 97 loaded)."""
    p = download("GSE225059_RAW.tar")
    target_ensg = {e: s for e, s in ensg_to_sym.items() if s in AUDIT_GENES}

    groups = {
        "SW837_Veh":        [],
        "SW837_Ada_24h":    [],
        "SW837_Ada_48h":    [],
        "SW837_Ada_Cetux":  [],
        "SW837_Ada_BI3406": [],
        "SW837_Cetux_24h":  [],
        "H2122_Veh":        [],
        "H2122_Ada_4h":     [],
        "H2122_Ada_TNO155": [],
        "H2122_Ada_BI3406": [],
    }
    sample_log2cpm = {}
    n_loaded = 0

    with tarfile.open(p, "r") as tf:
        for member in tf.getmembers():
            nm = member.name
            if not nm.endswith(".tsv.gz"):
                continue
            n_loaded += 1
            raw = gzip.decompress(tf.extractfile(member).read()).decode("utf-8", errors="replace")
            lib_tot = 0.0
            gene_cnt = {}
            for i, line in enumerate(raw.splitlines()):
                if i == 0 or not line:
                    continue
                parts = line.split("\t")
                if len(parts) < 2:
                    continue
                ensg = parts[0].split(".")[0]
                cnt = float(parts[1])
                lib_tot += cnt
                sym = target_ensg.get(ensg)
                if sym:
                    gene_cnt[sym] = gene_cnt.get(sym, 0.0) + cnt
            l2 = {g: math.log2((gene_cnt.get(g, 0.0) / lib_tot) * 1e6 + 1.0) for g in AUDIT_GENES}
            sample_log2cpm[nm] = l2

            if "SW837_Vehicle_" in nm:
                groups["SW837_Veh"].append(nm)
            elif "SW837_Adagrasib_100mpk_24h_" in nm:
                groups["SW837_Ada_24h"].append(nm)
            elif "SW837_Adagrasib_100mpk_48h_" in nm:
                groups["SW837_Ada_48h"].append(nm)
            elif "SW837_Adagrasib_100mpk_Cetuximab_20mpk_24h_" in nm:
                groups["SW837_Ada_Cetux"].append(nm)
            elif "SW837_BI3406_50mpk_Adagrasib_100mpk_48h_" in nm:
                groups["SW837_Ada_BI3406"].append(nm)
            elif "SW837_Cetuximab_20mpk_24h_" in nm:
                groups["SW837_Cetux_24h"].append(nm)
            elif "NCI-H2122_Vehicle_" in nm:
                groups["H2122_Veh"].append(nm)
            elif "NCI-H2122_Adagrasib_100mpk_4h_" in nm:
                groups["H2122_Ada_4h"].append(nm)
            elif "NCI-H2122_Adagrasib_100mpk_TNO155_10mpk_48h_" in nm:
                groups["H2122_Ada_TNO155"].append(nm)
            elif "NCI-H2122_BI3406_50mpk_Adagrasib_100mpk_48h_" in nm:
                groups["H2122_Ada_BI3406"].append(nm)

    analyzed_samples = set()
    for s_list in groups.values():
        analyzed_samples.update(s_list)

    def pack(slist):
        return {g: [sample_log2cpm[s][g] for s in slist] for g in AUDIT_GENES}

    rows = []
    contrasts = [
        ("CRC",   "SW837 (G12C CDX)",     "24h", "SW837_Adagrasib_24h",     "SW837_Veh", "SW837_Ada_24h"),
        ("CRC",   "SW837 (G12C CDX)",     "48h", "SW837_Adagrasib_48h",     "SW837_Veh", "SW837_Ada_48h"),
        ("CRC",   "SW837 (G12C CDX)",     "24h", "SW837_Ada+Cetuximab_24h", "SW837_Veh", "SW837_Ada_Cetux"),
        ("CRC",   "SW837 (G12C CDX)",     "48h", "SW837_Ada+BI3406_48h",    "SW837_Veh", "SW837_Ada_BI3406"),
        ("CRC",   "SW837 (G12C CDX)",     "24h", "SW837_Cetuximab_24h",     "SW837_Veh", "SW837_Cetux_24h"),
        ("NSCLC", "NCI-H2122 (G12C CDX)", "4h",  "H2122_Adagrasib_4h",      "H2122_Veh", "H2122_Ada_4h"),
        ("NSCLC", "NCI-H2122 (G12C CDX)", "48h", "H2122_Ada+TNO155_48h",    "H2122_Veh", "H2122_Ada_TNO155"),
        ("NSCLC", "NCI-H2122 (G12C CDX)", "48h", "H2122_Ada+BI3406_48h",    "H2122_Veh", "H2122_Ada_BI3406"),
    ]
    for lin, mod, exp, cname, ckey, tkey in contrasts:
        rows.extend(evaluate_contrast(
            "GSE225059", lin, mod, exp, cname,
            pack(groups[ckey]), pack(groups[tkey]),
            len(groups[ckey]), len(groups[tkey])
        ))
    return rows, n_loaded, len(analyzed_samples)


def load_gse301148():
    """PDAC AsPC-1 (KRAS G12D): 24h in vitro DMSO vs MRTX1133 (0.5 uM), Palbociclib (5 uM), and combination (12 analyzed of 12 loaded)."""
    p = download("GSE301148_norm.txt.gz")
    vals_by_sym = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().strip().split("\t")
        scols = hdr[2:]
        for line in f:
            parts = line.rstrip("\n").split("\t")
            sym = parts[0].strip()
            if sym in AUDIT_GENES:
                arr = np.array([float(x) for x in parts[2:]], dtype=float)
                if sym not in vals_by_sym or arr.sum() > vals_by_sym[sym].sum():
                    vals_by_sym[sym] = arr
    cidx = {c: i for i, c in enumerate(scols)}
    arms = {
        "DMSO":          ["DMSO.1", "DMSO.2", "DMSO.3"],
        "MRTX1133":      ["MRTX.1", "MRTX.2", "MRTX.3"],
        "MRTX+Palbo":    ["PM.1", "PM.2", "PM.3"],
        "Palbociclib":   ["Palbo.1", "Palbo.2", "Palbo.3"],
    }
    analyzed_samples = set()
    for s_list in arms.values():
        analyzed_samples.update(s_list)

    def arm_log2(cols):
        idxs = [cidx[c] for c in cols]
        return {g: list(np.log2(vals_by_sym[g][idxs] + 1.0)) for g in vals_by_sym}

    ctrl = arm_log2(arms["DMSO"])
    rows = []
    for name in ["MRTX1133", "MRTX+Palbo", "Palbociclib"]:
        rows.extend(evaluate_contrast(
            "GSE301148", "PDAC", "AsPC-1 (G12D)", "24h in vitro", f"AsPC1_{name}_24h",
            ctrl, arm_log2(arms[name]), len(arms["DMSO"]), len(arms[name])
        ))
    return rows, len(scols), len(analyzed_samples)


def load_gse315010():
    """NSCLC NCI-H2122 (KRAS G12C) CDX: 7 consecutive daily doses harvested 24h post last dose (12 analyzed of 24 loaded; excludes 8h harvest)."""
    p = download("GSE315010_h2122.csv.gz")
    raw_by_sym = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        reader = csv.reader(f)
        hdr = next(reader)
        scols = hdr[1:]
        lib_totals = np.zeros(len(scols), dtype=float)
        for row in reader:
            sym = row[0].strip()
            vals = np.array([float(x) for x in row[1:]], dtype=float)
            lib_totals += vals
            if sym in AUDIT_GENES:
                if sym not in raw_by_sym or vals.sum() > raw_by_sym[sym].sum():
                    raw_by_sym[sym] = vals
    cidx = {c: i for i, c in enumerate(scols)}
    arms = {
        "Veh_24h":          ["N23_G1_24_1", "N23_G1_24_2", "N23_G1_24_3"],
        "RMC6236_24h":      ["N23_G7_24_1", "N23_G7_24_2", "N23_G7_24_3"],
        "RMC6291_24h":      ["N23_G4_24_1", "N23_G4_24_2", "N23_G4_24_3"],
        "RMC6291+6236_24h": ["N23_G11_24_1", "N23_G11_24_2", "N23_G11_24_3"],
    }
    analyzed_samples = set()
    for s_list in arms.values():
        analyzed_samples.update(s_list)

    def arm_log2cpm(cols):
        idxs = [cidx[c] for c in cols]
        return {g: list(np.log2((raw_by_sym[g][idxs] / lib_totals[idxs]) * 1e6 + 1.0)) for g in raw_by_sym}

    ctrl = arm_log2cpm(arms["Veh_24h"])
    rows = []
    for name in ["RMC6236_24h", "RMC6291_24h", "RMC6291+6236_24h"]:
        rows.extend(evaluate_contrast(
            "GSE315010", "NSCLC", "NCI-H2122 (G12C CDX)", "7d QD (24h post last)", f"H2122_{name}",
            ctrl, arm_log2cpm(arms[name]), 3, 3
        ))
    return rows, len(scols), len(analyzed_samples)


def sig_stars(q: float) -> str:
    if q < 0.001:
        return "***"
    if q < 0.01:
        return "**"
    if q < 0.05:
        return "*"
    return ""


def main():
    r1, ensg_map, n1_load, n1_an = load_gse345564()
    r2, n2_load, n2_an = load_gse225059(ensg_map)
    r3, n3_load, n3_an = load_gse301148()
    r4, n4_load, n4_an = load_gse315010()
    all_rows = r1 + r2 + r3 + r4

    # Sensitivity check: global BH-FDR across all 561 (17 contrasts x 33 genes) tests
    q_glob = bh_fdr([r["p_value"] for r in all_rows])
    for r, qg in zip(all_rows, q_glob):
        r["q_value_global"] = float(qg)

    out_csv = BASE_DIR / "geo_kras_audit_results.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)

    tot_load = n1_load + n2_load + n3_load + n4_load
    tot_an = n1_an + n2_an + n3_an + n4_an
    n_sig_local = sum(1 for r in all_rows if r["q_value"] < 0.05)
    n_sig_global = sum(1 for r in all_rows if r["q_value_global"] < 0.05)
    print(f"Loaded profiles : GSE345564={n1_load}, GSE225059={n2_load}, GSE301148={n3_load}, GSE315010={n4_load} (Total={tot_load})")
    print(f"Analyzed unique : GSE345564={n1_an}, GSE225059={n2_an}, GSE301148={n3_an}, GSE315010={n4_an} (Total={tot_an})")
    print(f"BH-FDR < 0.05   : per-contrast (33-gene family) = {n_sig_local}/561 | global (561-test family) = {n_sig_global}/561")
    print(f"Saved {len(all_rows)} rows across {len(set(r['contrast'] for r in all_rows))} contrasts to {out_csv}\n")

    key_contrasts = [
        "H2122_Sotorasib_vs_Veh",
        "H2122_Sotorasib+Avutometinib_vs_Veh",
        "H2122_RMC6291_24h",
        "H2122_RMC6236_24h",
        "H2122_RMC6291+6236_24h",
        "SW837_Adagrasib_24h",
        "SW837_Ada+Cetuximab_24h",
        "AsPC1_MRTX1133_24h",
        "AsPC1_MRTX+Palbo_24h",
    ]
    lu = {(r["contrast"], r["gene"]): (r["log2fc"], r["q_value"], r["q_value_global"]) for r in all_rows}
    hdr = f"{'Gene':8s} | " + " | ".join(f"{c[:13]:>13s}" for c in key_contrasts)
    print(hdr)
    print("-" * len(hdr))
    for g in ["DUSP6","ETV5","ETV4","SPRY4","FOSL1","EGR1","CCND1","MKI67","CCNB1","DLGAP5","TYMS","ZWINT","KRAS","ERBB3","ERBB2","IGF1R","SOS1","EGFR","MET","PTPN11","YAP1","MCL1"]:
        cells = []
        for c in key_contrasts:
            lfc, ql, qg = lu[(c, g)]
            s_l = sig_stars(ql)
            g_flag = "" if (ql < 0.05 and qg < 0.05) else ("†" if ql < 0.05 else "")
            cells.append(f"{lfc:+6.2f}{s_l}{g_flag:<1s}")
        print(f"{g:8s} | " + " | ".join(f"{x:>13s}" for x in cells))
    print("\nNote: † indicates per-contrast q<0.05 but global 561-test q>=0.05.")


if __name__ == "__main__":
    main()
