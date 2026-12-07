"""Reproducible Broad DepMap CRISPR essentiality co-dependency audit for KRAS via Open Targets GraphQL v4."""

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


def is_pdac(tis: str, dis: str) -> bool:
    tl, dl = tis.lower(), dis.lower()
    return "pancreas" in tl or "pancreatic" in dl


def main():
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

    # Audit lung/bowel/pancreas disease strings
    lung_dis = Counter(cell_meta[c][2] for c in kras if "lung" in cell_meta[c][1].lower())
    bowel_dis = Counter(cell_meta[c][2] for c in kras if "bowel" in cell_meta[c][1].lower() or "colon" in cell_meta[c][2].lower())
    panc_dis = Counter(cell_meta[c][2] for c in kras if "pancreas" in cell_meta[c][1].lower())
    print("Lung diseases:", dict(lung_dis))
    print("Bowel/Colon diseases:", dict(bowel_dis))
    print("Pancreas diseases:", dict(panc_dis))

    nsclc_lines = [c for c in kras if is_nsclc(cell_meta[c][1], cell_meta[c][2])]
    nsclc_dep = [c for c in nsclc_lines if kras[c] < -0.5]
    crc_lines = [c for c in kras if is_crc(cell_meta[c][1], cell_meta[c][2])]
    crc_dep = [c for c in crc_lines if kras[c] < -0.5]
    pdac_lines = [c for c in kras if is_pdac(cell_meta[c][1], cell_meta[c][2])]
    pdac_dep = [c for c in pdac_lines if kras[c] < -0.5]
    nsclc_crc_lines = sorted(set(nsclc_lines) | set(crc_lines))
    nsclc_crc_dep = [c for c in nsclc_crc_lines if kras[c] < -0.5]

    print(f"\nTotal DepMap lines with KRAS score: {len(kras)}")
    print(f"Pan-cancer KRAS-dependent (geneEffect < -0.5): {len(kras_dep)} ({100*len(kras_dep)/len(kras):.1f}%)")
    print(f"NSCLC lines: {len(nsclc_lines)} | NSCLC KRAS-dep: {len(nsclc_dep)} ({100*len(nsclc_dep)/len(nsclc_lines):.1f}%)")
    print(f"CRC lines:   {len(crc_lines)} | CRC KRAS-dep:   {len(crc_dep)} ({100*len(crc_dep)/len(crc_lines):.1f}%)")
    print(f"PDAC lines:  {len(pdac_lines)} | PDAC KRAS-dep:  {len(pdac_dep)} ({100*len(pdac_dep)/len(pdac_lines):.1f}%)")
    print(f"NSCLC+CRC combined: {len(nsclc_crc_lines)} | KRAS-dep: {len(nsclc_crc_dep)}")

    # Save lineage detail tables to .cache
    for tag, subset in [("nsclc_kras_dep", nsclc_dep), ("crc_kras_dep", crc_dep), ("pdac_kras_dep", pdac_dep)]:
        recs = []
        for c in sorted(subset, key=lambda x: kras[x]):
            nm, tis, dis = cell_meta[c]
            rec = {"depmapId": c, "cellLineName": nm, "tissueName": tis, "diseaseFromSource": dis}
            for sym in GENES:
                rec[sym] = round(gene_scores[sym][c], 4) if c in gene_scores[sym] else ""
            recs.append(rec)
        (CACHE_DIR / f"{tag}_lines.json").write_text(json.dumps(recs, indent=2), encoding="utf-8")

    print("\nTop 10 NSCLC KRAS-dependent lines:")
    for c in sorted(nsclc_dep, key=lambda x: kras[x])[:10]:
        nm, tis, dis = cell_meta[c]
        print(f"  {nm:12s} | KRAS={kras[c]:+.3f} | RAF1={gene_scores['RAF1'].get(c, float('nan')):+.3f} | SHOC2={gene_scores['SHOC2'].get(c, float('nan')):+.3f} | PTPN11={gene_scores['PTPN11'].get(c, float('nan')):+.3f} | BCL2L1={gene_scores['BCL2L1'].get(c, float('nan')):+.3f} | MCL1={gene_scores['MCL1'].get(c, float('nan')):+.3f}")

    print("\nTop 10 CRC KRAS-dependent lines:")
    for c in sorted(crc_dep, key=lambda x: kras[x])[:10]:
        nm, tis, dis = cell_meta[c]
        print(f"  {nm:12s} | KRAS={kras[c]:+.3f} | RAF1={gene_scores['RAF1'].get(c, float('nan')):+.3f} | SHOC2={gene_scores['SHOC2'].get(c, float('nan')):+.3f} | EGFR={gene_scores['EGFR'].get(c, float('nan')):+.3f} | BCL2L1={gene_scores['BCL2L1'].get(c, float('nan')):+.3f} | MCL1={gene_scores['MCL1'].get(c, float('nan')):+.3f}")

    rows = []
    hdr = f"{'Gene':8s} | {'AllDep%':7s} {'AllMed':7s} | {'NSCLC%':7s} {'NSCLCMd':7s} | {'CRC%':7s} {'CRCMed':7s} | {'NC%':6s} {'NCMed':7s} | {'r_Pan':6s} {'r_NSCLC':7s} {'r_CRC':6s}"
    print("\n" + hdr)
    for sym in GENES:
        sm = gene_scores[sym]
        va = [sm[c] for c in kras_dep if c in sm]
        vn = [sm[c] for c in nsclc_dep if c in sm]
        vc = [sm[c] for c in crc_dep if c in sm]
        vp = [sm[c] for c in pdac_dep if c in sm]
        vnc = [sm[c] for c in nsclc_crc_dep if c in sm]

        ca = [c for c in kras if c in sm]
        cn = [c for c in nsclc_lines if c in sm]
        cc = [c for c in crc_lines if c in sm]
        cnc = [c for c in nsclc_crc_lines if c in sm]

        r_all = pearson([kras[c] for c in ca], [sm[c] for c in ca])
        r_nsclc = pearson([kras[c] for c in cn], [sm[c] for c in cn])
        r_crc = pearson([kras[c] for c in cc], [sm[c] for c in cc])
        r_nc = pearson([kras[c] for c in cnc], [sm[c] for c in cnc])

        row = {
            "gene": sym,
            "all_kras_dep_n": len(va),
            "all_kras_dep_pct": round(100.0 * sum(v < -0.5 for v in va) / len(va), 1) if va else 0.0,
            "all_kras_dep_median": round(statistics.median(va), 4) if va else 0.0,
            "nsclc_kras_dep_n": len(vn),
            "nsclc_kras_dep_pct": round(100.0 * sum(v < -0.5 for v in vn) / len(vn), 1) if vn else 0.0,
            "nsclc_kras_dep_median": round(statistics.median(vn), 4) if vn else 0.0,
            "crc_kras_dep_n": len(vc),
            "crc_kras_dep_pct": round(100.0 * sum(v < -0.5 for v in vc) / len(vc), 1) if vc else 0.0,
            "crc_kras_dep_median": round(statistics.median(vc), 4) if vc else 0.0,
            "nsclc_crc_kras_dep_n": len(vnc),
            "nsclc_crc_kras_dep_pct": round(100.0 * sum(v < -0.5 for v in vnc) / len(vnc), 1) if vnc else 0.0,
            "nsclc_crc_kras_dep_median": round(statistics.median(vnc), 4) if vnc else 0.0,
            "pdac_kras_dep_n": len(vp),
            "pdac_kras_dep_pct": round(100.0 * sum(v < -0.5 for v in vp) / len(vp), 1) if vp else 0.0,
            "pdac_kras_dep_median": round(statistics.median(vp), 4) if vp else 0.0,
            "pearson_r_with_KRAS_pancancer": round(r_all, 4),
            "pearson_r_with_KRAS_nsclc": round(r_nsclc, 4),
            "pearson_r_with_KRAS_crc": round(r_crc, 4),
            "pearson_r_with_KRAS_nsclc_crc": round(r_nc, 4),
        }
        rows.append(row)
        print(
            f"{sym:8s} | {row['all_kras_dep_pct']:6.1f}% {row['all_kras_dep_median']:+7.3f} | "
            f"{row['nsclc_kras_dep_pct']:6.1f}% {row['nsclc_kras_dep_median']:+7.3f} | "
            f"{row['crc_kras_dep_pct']:6.1f}% {row['crc_kras_dep_median']:+7.3f} | "
            f"{row['nsclc_crc_kras_dep_pct']:5.1f}% {row['nsclc_crc_kras_dep_median']:+7.3f} | "
            f"{row['pearson_r_with_KRAS_pancancer']:+6.3f} {row['pearson_r_with_KRAS_nsclc']:+7.3f} {row['pearson_r_with_KRAS_crc']:+6.3f}"
        )

    out_csv = BASE_DIR / "depmap_kras_codependencies.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nSaved {len(rows)} gene rows to {out_csv}")


if __name__ == "__main__":
    main()
