"""Reproducible Broad DepMap CRISPR (Chronos) co-dependency audit for KRAS via Open Targets GraphQL v4 + DepMap 24Q4 somatic hotspot mutation stratification."""

import csv
import json
import math
import statistics
import urllib.request
from collections import Counter
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "depmap"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

# Official Broad DepMap 24Q4 Public somatic hotspot mutation matrix (Figshare article 27993248)
DEPMAP_HOTSPOT_URL = "https://ndownloader.figshare.com/files/51065750"
DEPMAP_HOTSPOT_FILE = CACHE_DIR / "OmicsSomaticMutationsMatrixHotspot.csv"

# Engineered knockdown derivative excluded to prevent A549 duplicate-line inflation
EXCLUDED_IDS = {"ACH-003012"}  # A549_CRAF_KD

# Verified Ensembl IDs via Open Targets Platform GraphQL v4 (symbol asserted on response)
GENES = {
    "KRAS":    "ENSG00000133703",
    "NRAS":    "ENSG00000213281",
    "HRAS":    "ENSG00000174775",
    "RAF1":    "ENSG00000132155",
    "BRAF":    "ENSG00000157764",
    "MAP2K1":  "ENSG00000169032",
    "MAP2K2":  "ENSG00000126934",
    "MAPK1":   "ENSG00000100030",
    "MAPK3":   "ENSG00000102882",
    "SHOC2":   "ENSG00000108061",
    "PTPN11":  "ENSG00000179295",
    "SOS1":    "ENSG00000115904",
    "SOS2":    "ENSG00000100485",
    "EGFR":    "ENSG00000146648",
    "ERBB2":   "ENSG00000141736",
    "ERBB3":   "ENSG00000065361",
    "MET":     "ENSG00000105976",
    "PIK3CA":  "ENSG00000121879",
    "KEAP1":   "ENSG00000079999",
    "STK11":   "ENSG00000118046",
    "MYC":     "ENSG00000136997",
    "CCND1":   "ENSG00000110092",
    "CDK4":    "ENSG00000135446",
    "CDK6":    "ENSG00000105810",
    "BCL2L1":  "ENSG00000171552",
    "MCL1":    "ENSG00000143384",
    "BCL2":    "ENSG00000171791",
    "YAP1":    "ENSG00000137693",
}

QUERY = """
query($id: String!) {
  target(ensemblId: $id) {
    approvedSymbol
    depMapEssentiality {
      tissueName
      screens {
        depmapId
        cellLineName
        diseaseFromSource
        geneEffect
      }
    }
  }
}
"""


def ot_query(sym: str, ensg: str):
    cache_p = CACHE_DIR / f"{sym}_{ensg}.json"
    if cache_p.exists():
        return json.loads(cache_p.read_text(encoding="utf-8"))
    payload = json.dumps({"query": QUERY, "variables": {"id": ensg}}).encode()
    req = urllib.request.Request(
        "https://api.platform.opentargets.org/api/v4/graphql",
        data=payload,
        headers={"Content-Type": "application/json", "User-Agent": "jmbailey-bio-kras/1.0"},
    )
    with urllib.request.urlopen(req, timeout=30) as r:
        body = json.loads(r.read().decode())
    tgt = body["data"]["target"]
    assert tgt is not None, f"Null target for {sym} ({ensg})"
    assert tgt["approvedSymbol"] == sym, f"Symbol mismatch: expected {sym}, got {tgt['approvedSymbol']}"
    data = tgt["depMapEssentiality"] or []
    cache_p.write_text(json.dumps(data), encoding="utf-8")
    return data


def load_hotspot_mutations() -> dict[str, dict[str, bool]]:
    """Fetch official Broad DepMap 24Q4 somatic hotspot mutation calls (KRAS, BRAF, NRAS)."""
    if not DEPMAP_HOTSPOT_FILE.exists():
        req = urllib.request.Request(DEPMAP_HOTSPOT_URL, headers={"User-Agent": "jmbailey-bio-kras/1.0"})
        with urllib.request.urlopen(req, timeout=60) as r:
            DEPMAP_HOTSPOT_FILE.write_bytes(r.read())
    mut_map = {}
    with open(DEPMAP_HOTSPOT_FILE, encoding="utf-8") as f:
        rdr = csv.reader(f)
        hdr = next(rdr)
        idx_kras = [i for i, h in enumerate(hdr) if h.startswith("KRAS (")][0]
        idx_braf = [i for i, h in enumerate(hdr) if h.startswith("BRAF (")][0]
        idx_nras = [i for i, h in enumerate(hdr) if h.startswith("NRAS (")][0]
        for row in rdr:
            mut_map[row[0]] = {
                "KRAS": float(row[idx_kras]) > 0,
                "BRAF": float(row[idx_braf]) > 0,
                "NRAS": float(row[idx_nras]) > 0,
            }
    return mut_map


def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return 0.0
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    return num / den if den else 0.0


def is_nsclc(tis: str, dis: str) -> bool:
    tl, dl = tis.lower(), dis.lower()
    if "non-small cell lung" in dl or "nsclc" in dl:
        return True
    if "lung" in tl and ("adenocarcinoma" in dl or "squamous" in dl or "large cell" in dl) and "small cell" not in dl:
        return True
    return False


def is_crc(tis: str, dis: str) -> bool:
    tl, dl = tis.lower(), dis.lower()
    return ("bowel" in tl or "colon" in tl or "colorectal" in dl or "colon" in dl or "rectal" in dl)


def is_pancreas_all(tis: str, dis: str) -> bool:
    tl, dl = tis.lower(), dis.lower()
    return "pancreas" in tl or "pancreatic" in dl


def is_pdac_pure(tis: str, dis: str) -> bool:
    return is_pancreas_all(tis, dis) and ("adenosquamous" not in dis.lower())


def pct_ess(vals: list[float]) -> float:
    return round(100.0 * sum(v < -0.5 for v in vals) / len(vals), 1) if vals else 0.0


def med_val(vals: list[float]) -> float:
    return round(statistics.median(vals), 4) if vals else 0.0


def main():
    hotspot_mut = load_hotspot_mutations()
    gene_scores, cell_meta = {}, {}
    for sym, ensg in GENES.items():
        smap = {}
        for t in ot_query(sym, ensg):
            tname = t.get("tissueName") or ""
            for sc in t.get("screens") or []:
                ge = sc.get("geneEffect")
                if ge is None:
                    continue
                cid = sc["depmapId"]
                if cid in EXCLUDED_IDS:
                    continue
                smap[cid] = float(ge)
                if cid not in cell_meta:
                    cell_meta[cid] = (
                        sc.get("cellLineName") or "",
                        tname,
                        sc.get("diseaseFromSource") or "",
                    )
        gene_scores[sym] = smap

    kras = gene_scores["KRAS"]
    kras_dep = [c for c, v in kras.items() if v < -0.5]

    nsclc_lines = [c for c in kras if is_nsclc(cell_meta[c][1], cell_meta[c][2])]
    crc_lines = [c for c in kras if is_crc(cell_meta[c][1], cell_meta[c][2])]
    panc_all_lines = [c for c in kras if is_pancreas_all(cell_meta[c][1], cell_meta[c][2])]
    pdac_pure_lines = [c for c in kras if is_pdac_pure(cell_meta[c][1], cell_meta[c][2])]

    # Verify 100% somatic hotspot annotation coverage across NSCLC, CRC, and PDAC
    for tag, clist in [("NSCLC", nsclc_lines), ("CRC", crc_lines), ("PDAC_all", panc_all_lines)]:
        missing = [c for c in clist if c not in hotspot_mut]
        assert not missing, f"Missing DepMap 24Q4 hotspot calls for {tag}: {missing}"

    nsclc_dep = [c for c in nsclc_lines if kras[c] < -0.5]
    nsclc_mut = [c for c in nsclc_lines if hotspot_mut[c]["KRAS"]]
    nsclc_mut_dep = [c for c in nsclc_mut if kras[c] < -0.5]
    nsclc_wt = [c for c in nsclc_lines if not hotspot_mut[c]["KRAS"]]
    nsclc_wt_dep = [c for c in nsclc_wt if kras[c] < -0.5]

    crc_dep = [c for c in crc_lines if kras[c] < -0.5]
    crc_mut = [c for c in crc_lines if hotspot_mut[c]["KRAS"]]
    crc_mut_dep = [c for c in crc_mut if kras[c] < -0.5]
    crc_wt = [c for c in crc_lines if not hotspot_mut[c]["KRAS"]]
    crc_wt_dep = [c for c in crc_wt if kras[c] < -0.5]

    panc_all_dep = [c for c in panc_all_lines if kras[c] < -0.5]
    pdac_pure_dep = [c for c in pdac_pure_lines if kras[c] < -0.5]
    pdac_pure_mut = [c for c in pdac_pure_lines if hotspot_mut[c]["KRAS"]]

    print(f"Total DepMap lines (excluding engineered A549_CRAF_KD): {len(kras)}")
    print(f"Pan-cancer KRAS-dependent (geneEffect < -0.5): {len(kras_dep)} ({100*len(kras_dep)/len(kras):.1f}%, med={med_val([kras[c] for c in kras_dep]):.3f})")
    print(f"NSCLC (n={len(nsclc_lines)}): All KRAS-dep={len(nsclc_dep)} ({100*len(nsclc_dep)/len(nsclc_lines):.1f}%, med={med_val([kras[c] for c in nsclc_dep]):.3f})")
    print(f"  NSCLC KRAS-mut (n={len(nsclc_mut)}): KRAS-dep={len(nsclc_mut_dep)} ({100*len(nsclc_mut_dep)/len(nsclc_mut):.1f}%, med={med_val([kras[c] for c in nsclc_mut]):.3f})")
    print(f"  NSCLC KRAS-WT  (n={len(nsclc_wt)}): KRAS-dep={len(nsclc_wt_dep)} ({100*len(nsclc_wt_dep)/len(nsclc_wt):.1f}%, med={med_val([kras[c] for c in nsclc_wt]):.3f})")
    print(f"CRC   (n={len(crc_lines)}): All KRAS-dep={len(crc_dep)} ({100*len(crc_dep)/len(crc_lines):.1f}%, med={med_val([kras[c] for c in crc_dep]):.3f})")
    print(f"  CRC KRAS-mut   (n={len(crc_mut)}): KRAS-dep={len(crc_mut_dep)} ({100*len(crc_mut_dep)/len(crc_mut):.1f}%, med={med_val([kras[c] for c in crc_mut]):.3f})")
    print(f"  CRC KRAS-WT    (n={len(crc_wt)}): KRAS-dep={len(crc_wt_dep)} ({100*len(crc_wt_dep)/len(crc_wt):.1f}%, med={med_val([kras[c] for c in crc_wt]):.3f})")
    print(f"PDAC pure (n={len(pdac_pure_lines)}, excl 2 adenosquamous): KRAS-dep={len(pdac_pure_dep)} ({100*len(pdac_pure_dep)/len(pdac_pure_lines):.1f}%), KRAS-mut={len(pdac_pure_mut)} | All pancreas={len(panc_all_dep)}/{len(panc_all_lines)}")

    # Save stratified line lists to .cache
    for tag, subset in [
        ("nsclc_kras_mut", nsclc_mut),
        ("nsclc_kras_wt_dep", nsclc_wt_dep),
        ("crc_kras_mut", crc_mut),
        ("crc_kras_wt_dep", crc_wt_dep),
        ("pdac_pure_kras_dep", pdac_pure_dep),
    ]:
        recs = []
        for c in sorted(subset, key=lambda x: kras[x]):
            nm, tis, dis = cell_meta[c]
            rec = {
                "depmapId": c,
                "cellLineName": nm,
                "tissueName": tis,
                "diseaseFromSource": dis,
                "kras_hotspot_mut": int(hotspot_mut[c]["KRAS"]),
                "braf_hotspot_mut": int(hotspot_mut[c]["BRAF"]),
                "nras_hotspot_mut": int(hotspot_mut[c]["NRAS"]),
            }
            for sym in GENES:
                rec[sym] = round(gene_scores[sym][c], 4) if c in gene_scores[sym] else ""
            recs.append(rec)
        (CACHE_DIR / f"{tag}_lines.json").write_text(json.dumps(recs, indent=2), encoding="utf-8")

    rows = []
    hdr = f"{'Gene':8s} | {'Pan%':5s} | {'NSmut%':6s} {'NSwtD%':6s} {'NSall%':6s} | {'CRmut%':6s} {'CRwtD%':6s} {'CRall%':6s} | {'PDAC%':5s} | {'rPan':6s} {'rNS':6s} {'rCRC':6s}"
    print("\n" + hdr)
    for sym in GENES:
        sm = gene_scores[sym]
        v_pan = [sm[c] for c in kras if c in sm]
        v_all_dep = [sm[c] for c in kras_dep if c in sm]
        v_ns_mut = [sm[c] for c in nsclc_mut if c in sm]
        v_ns_wt_dep = [sm[c] for c in nsclc_wt_dep if c in sm]
        v_ns_dep = [sm[c] for c in nsclc_dep if c in sm]
        v_cr_mut = [sm[c] for c in crc_mut if c in sm]
        v_cr_wt_dep = [sm[c] for c in crc_wt_dep if c in sm]
        v_cr_dep = [sm[c] for c in crc_dep if c in sm]
        v_pdac = [sm[c] for c in pdac_pure_dep if c in sm]

        ca = [c for c in kras if c in sm]
        cn = [c for c in nsclc_lines if c in sm]
        cc = [c for c in crc_lines if c in sm]

        r_all = pearson([kras[c] for c in ca], [sm[c] for c in ca])
        r_ns = pearson([kras[c] for c in cn], [sm[c] for c in cn])
        r_cr = pearson([kras[c] for c in cc], [sm[c] for c in cc])

        row = {
            "gene": sym,
            "pancancer_n": len(v_pan),
            "pancancer_pct": pct_ess(v_pan),
            "all_kras_dep_n": len(v_all_dep),
            "all_kras_dep_pct": pct_ess(v_all_dep),
            "all_kras_dep_median": med_val(v_all_dep),
            "nsclc_kras_mut_n": len(v_ns_mut),
            "nsclc_kras_mut_pct": pct_ess(v_ns_mut),
            "nsclc_kras_mut_median": med_val(v_ns_mut),
            "nsclc_kras_wt_dep_n": len(v_ns_wt_dep),
            "nsclc_kras_wt_dep_pct": pct_ess(v_ns_wt_dep),
            "nsclc_kras_wt_dep_median": med_val(v_ns_wt_dep),
            "nsclc_kras_dep_n": len(v_ns_dep),
            "nsclc_kras_dep_pct": pct_ess(v_ns_dep),
            "nsclc_kras_dep_median": med_val(v_ns_dep),
            "crc_kras_mut_n": len(v_cr_mut),
            "crc_kras_mut_pct": pct_ess(v_cr_mut),
            "crc_kras_mut_median": med_val(v_cr_mut),
            "crc_kras_wt_dep_n": len(v_cr_wt_dep),
            "crc_kras_wt_dep_pct": pct_ess(v_cr_wt_dep),
            "crc_kras_wt_dep_median": med_val(v_cr_wt_dep),
            "crc_kras_dep_n": len(v_cr_dep),
            "crc_kras_dep_pct": pct_ess(v_cr_dep),
            "crc_kras_dep_median": med_val(v_cr_dep),
            "pdac_pure_kras_dep_n": len(v_pdac),
            "pdac_pure_kras_dep_pct": pct_ess(v_pdac),
            "pdac_pure_kras_dep_median": med_val(v_pdac),
            "pearson_r_with_KRAS_pancancer": round(r_all, 4),
            "pearson_r_with_KRAS_nsclc": round(r_ns, 4),
            "pearson_r_with_KRAS_crc": round(r_cr, 4),
        }
        rows.append(row)
        print(
            f"{sym:8s} | {row['pancancer_pct']:4.1f}% | "
            f"{row['nsclc_kras_mut_pct']:5.1f}% {row['nsclc_kras_wt_dep_pct']:5.1f}% {row['nsclc_kras_dep_pct']:5.1f}% | "
            f"{row['crc_kras_mut_pct']:5.1f}% {row['crc_kras_wt_dep_pct']:5.1f}% {row['crc_kras_dep_pct']:5.1f}% | "
            f"{row['pdac_pure_kras_dep_pct']:4.1f}% | "
            f"{row['pearson_r_with_KRAS_pancancer']:+6.3f} {row['pearson_r_with_KRAS_nsclc']:+6.3f} {row['pearson_r_with_KRAS_crc']:+6.3f}"
        )

    out_csv = BASE_DIR / "depmap_kras_codependencies.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nSaved {len(rows)} stratified gene rows to {out_csv}")


if __name__ == "__main__":
    main()
