"""Global, strictly NSCLC-stratified, real-world DDI, deduplicated case-level, and full-text 2026 FDA-label OpenFDA FAERS audit for KRAS G12C and comparator NSCLC therapies."""

import csv
import json
import math
import statistics
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from datetime import datetime
from pathlib import Path

from scipy.stats import fisher_exact

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "faers"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

API_EVENT = "https://api.fda.gov/drug/event.json"
API_LABEL = "https://api.fda.gov/drug/label.json"

DRUGS = [
    ("sotorasib",     'patient.drug.openfda.generic_name:"sotorasib"'),
    ("adagrasib",     'patient.drug.openfda.generic_name:"adagrasib"'),
    ("osimertinib",   'patient.drug.openfda.generic_name:"osimertinib"'),
    ("lorlatinib",    'patient.drug.openfda.generic_name:"lorlatinib"'),
    ("pembrolizumab", 'patient.drug.openfda.generic_name:"pembrolizumab"'),
    ("docetaxel",     'patient.drug.openfda.generic_name:"docetaxel"'),
]

AE_CLUSTERS = {
    "Broad_Hepatotoxicity": [
        "HEPATOTOXICITY",
        "DRUG-INDUCED LIVER INJURY",
        "HEPATITIS",
        "HEPATITIS ACUTE",
        "HEPATIC FUNCTION ABNORMAL",
        "ALANINE AMINOTRANSFERASE INCREASED",
        "ASPARTATE AMINOTRANSFERASE INCREASED",
        "TRANSAMINASES INCREASED",
        "LIVER FUNCTION TEST INCREASED",
        "LIVER INJURY",
        "HYPERBILIRUBINAEMIA",
        "BLOOD BILIRUBIN INCREASED",
        "CHOLESTATIC LIVER INJURY",
        "HEPATOCELLULAR INJURY",
        "HEPATIC FAILURE",
        "ACUTE HEPATIC FAILURE",
        "FULMINANT HEPATITIS",
        "HEPATIC ENCEPHALOPATHY",
        "AUTOIMMUNE HEPATITIS",
        "IMMUNE-MEDIATED HEPATITIS",
    ],
    "Severe_Liver_Failure": [
        "DRUG-INDUCED LIVER INJURY",
        "HEPATIC FAILURE",
        "ACUTE HEPATIC FAILURE",
        "FULMINANT HEPATITIS",
        "HEPATIC ENCEPHALOPATHY",
        "HEPATIC NECROSIS",
        "SUBACUTE HEPATIC FAILURE",
        "HEPATOCELLULAR INJURY",
        "CHOLESTATIC LIVER INJURY",
        "IMMUNE-MEDIATED HEPATITIS",
        "AUTOIMMUNE HEPATITIS",
    ],
    "Pneumonitis_ILD": [
        "PNEUMONITIS",
        "INTERSTITIAL LUNG DISEASE",
        "PULMONARY FIBROSIS",
        "ORGANISING PNEUMONIA",
        "ACUTE INTERSTITIAL PNEUMONITIS",
        "IMMUNE-MEDIATED LUNG DISEASE",
        "IMMUNE-MEDIATED PNEUMONITIS",
        "ALVEOLITIS",
    ],
    "QTc_TdP": [
        "ELECTROCARDIOGRAM QT PROLONGED",
        "TORSADE DE POINTES",
        "LONG QT SYNDROME",
        "VENTRICULAR TACHYCARDIA",
        "VENTRICULAR FIBRILLATION",
        "VENTRICULAR ARRHYTHMIA",
    ],
    "Diarrhea_Colitis": [
        "DIARRHOEA",
        "COLITIS",
        "ENTEROCOLITIS",
        "IMMUNE-MEDIATED ENTEROCOLITIS",
        "DEHYDRATION",
    ],
    "Nephrotoxicity_AKI": [
        "ACUTE KIDNEY INJURY",
        "RENAL FAILURE",
        "RENAL IMPAIRMENT",
        "BLOOD CREATININE INCREASED",
        "NEPHRITIS",
        "TUBULOINTERSTITIAL NEPHRITIS",
    ],
    "Severe_Rash_SCAR": [
        "RASH",
        "RASH MACULO-PAPULAR",
        "RASH PRURITIC",
        "RASH ERYTHEMATOUS",
        "DERMATITIS ACNEIFORM",
        "STEVENS-JOHNSON SYNDROME",
        "TOXIC EPIDERMAL NECROLYSIS",
        "DRUG REACTION WITH EOSINOPHILIA AND SYSTEMIC SYMPTOMS",
        "ERYTHEMA MULTIFORME",
    ],
}

NSCLC_IND = (
    'patient.drug.drugindication:"non-small cell lung" OR '
    'patient.drug.drugindication:"lung adenocarcinoma" OR '
    'patient.drug.drugindication:"lung neoplasm" OR '
    'patient.drug.drugindication:"nsclc"'
)

NSCLC_SUBSTRS = ("non-small cell lung", "lung adenocarcinoma", "lung neoplasm", "nsclc")

IO_Q = (
    'patient.drug.openfda.generic_name:"pembrolizumab" OR '
    'patient.drug.openfda.generic_name:"nivolumab" OR '
    'patient.drug.openfda.generic_name:"atezolizumab" OR '
    'patient.drug.openfda.generic_name:"durvalumab"'
)

PPI_H2_Q = (
    'patient.drug.openfda.generic_name:"omeprazole" OR '
    'patient.drug.openfda.generic_name:"pantoprazole" OR '
    'patient.drug.openfda.generic_name:"esomeprazole" OR '
    'patient.drug.openfda.generic_name:"lansoprazole" OR '
    'patient.drug.openfda.generic_name:"rabeprazole" OR '
    'patient.drug.openfda.generic_name:"famotidine"'
)

QTC_DRUG_Q = (
    'patient.drug.openfda.generic_name:"ondansetron" OR '
    'patient.drug.openfda.generic_name:"amiodarone" OR '
    'patient.drug.openfda.generic_name:"levofloxacin" OR '
    'patient.drug.openfda.generic_name:"moxifloxacin" OR '
    'patient.drug.openfda.generic_name:"azithromycin" OR '
    'patient.drug.openfda.generic_name:"clarithromycin" OR '
    'patient.drug.openfda.generic_name:"haloperidol" OR '
    'patient.drug.openfda.generic_name:"citalopram" OR '
    'patient.drug.openfda.generic_name:"escitalopram" OR '
    'patient.drug.openfda.generic_name:"fluconazole" OR '
    'patient.drug.openfda.generic_name:"posaconazole" OR '
    'patient.drug.openfda.generic_name:"voriconazole" OR '
    'patient.drug.openfda.generic_name:"sotalol" OR '
    'patient.drug.openfda.generic_name:"methadone"'
)

CETUX_Q = 'patient.drug.openfda.generic_name:"cetuximab"'
PANIT_Q = 'patient.drug.openfda.generic_name:"panitumumab"'
STEROID_TERMS = ("dexamethasone", "prednisone", "prednisolone", "methylprednisolone", "hydrocortisone")

COUNT_CACHE_PATH = CACHE_DIR / "counts_cache.json"
COUNT_CACHE = json.loads(COUNT_CACHE_PATH.read_text(encoding="utf-8")) if COUNT_CACHE_PATH.exists() else {}


def save_count_cache():
    COUNT_CACHE_PATH.write_text(json.dumps(COUNT_CACHE, indent=2), encoding="utf-8")


def fetch_json(url: str, retries: int = 5):
    """Fail-fast OpenFDA JSON fetcher: ONLY HTTP 404 code=='NOT_FOUND' with 'No matches found' returns 0."""
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-kras/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                return json.loads(r.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code == 404:
                body = ""
                try:
                    body = e.read().decode("utf-8", errors="replace")
                except Exception:
                    pass
                err_code, err_msg = "", ""
                try:
                    eb = json.loads(body)
                    err_obj = eb.get("error", {}) if isinstance(eb, dict) else {}
                    err_code = str(err_obj.get("code") or "")
                    err_msg = str(err_obj.get("message") or "")
                except Exception:
                    pass
                if err_code == "NOT_FOUND" and "No matches found" in err_msg:
                    return {"meta": {"results": {"total": 0}}, "results": []}
                last_err = RuntimeError(f"Unexpected HTTP 404 (code={err_code!r}) for {url}: {body[:200]}")
            else:
                last_err = e
            time.sleep(0.8 * (attempt + 1))
        except Exception as e:
            last_err = e
            time.sleep(0.8 * (attempt + 1))
    raise RuntimeError(f"OpenFDA request failed after {retries} attempts for {url}: {last_err}")


def build_lucene(pos_terms: list[str], neg_term: str | None = None) -> str:
    """Safely join positive clauses with AND and append any exclusion strictly as trailing AND NOT (...)."""
    q = " AND ".join(f"({t})" for t in pos_terms if t)
    if neg_term:
        q = f"{q} AND NOT ({neg_term})"
    return q


def faers_count(search_q: str | None) -> int:
    key = search_q if search_q is not None else "__ALL__"
    if key in COUNT_CACHE:
        return int(COUNT_CACHE[key])
    if search_q is None:
        url = f"{API_EVENT}?limit=1"
    else:
        url = f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=1"
    d = fetch_json(url)
    time.sleep(0.16)
    meta_res = d.get("meta", {}).get("results") if isinstance(d, dict) else None
    if not isinstance(meta_res, dict) or not isinstance(meta_res.get("total"), int):
        raise RuntimeError(f"Missing meta.results.total in OpenFDA response for {url}: {str(d)[:200]}")
    val = int(meta_res["total"])
    COUNT_CACHE[key] = val
    return val


def ae_expr(pts: list[str]) -> str:
    return " OR ".join(f'patient.reaction.reactionmeddrapt.exact:"{pt}"' for pt in pts)


def suspect_q(drug_q: str) -> str:
    return f"({drug_q}) AND patient.drug.drugcharacterization:1"


def ror_ci(a: int, b: int, c: int, d: int):
    if a == 0:
        return 0.0, 0.0, 0.0
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if min(aa, bb, cc, dd) == 0:
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(ror) - 1.96 * se)
    hi = math.exp(math.log(ror) + 1.96 * se)
    return round(ror, 2), round(lo, 2), round(hi, 2)


def fisher_or_ci(a: int, b: int, c: int, d: int):
    _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if min(aa, bb, cc, dd) == 0:
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5
    odds = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(odds) - 1.96 * se)
    hi = math.exp(math.log(odds) + 1.96 * se)
    return round(odds, 2), round(lo, 2), round(hi, 2), float(pval)


def parse_fda_date(s: str | None):
    if not s or len(s) != 8 or not s.isdigit():
        return None
    try:
        return datetime.strptime(s, "%Y%m%d")
    except ValueError:
        return None


def fetch_dedup_cases(search_q: str, max_records: int = 400):
    seen = {}
    skip = 0
    while skip < max_records:
        url = f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=100&skip={skip}"
        d = fetch_json(url)
        time.sleep(0.16)
        res = d.get("results") or []
        if not res:
            break
        for rec in res:
            sid = str(rec.get("safetyreportid") or "")
            if sid and sid not in seen:
                seen[sid] = rec
        if len(res) < 100:
            break
        skip += 100
    return list(seen.values())


def audit_case_series(label: str, drug_name: str, search_q: str, max_records: int = 400):
    """Deduplicated case-level audit separating report-level vs suspect-drug-entry-level indication attribution."""
    cases = fetch_dedup_cases(search_q, max_records=max_records)
    n = len(cases)
    deaths = sum(1 for c in cases if str(c.get("seriousnessdeath") or "") == "1")
    hosps = sum(1 for c in cases if str(c.get("seriousnesshospitalization") or "") == "1")
    lt = sum(1 for c in cases if str(c.get("seriousnesslifethreatening") or "") == "1")

    rep_nsclc = 0
    entry_nsclc = 0
    steroid_n = 0
    io_n = 0
    durations_days = []
    pt_counter = Counter()
    ind_entry_counter = Counter()

    for c in cases:
        for r in c.get("patient", {}).get("reaction", []):
            pt_counter[r.get("reactionmeddrapt", "")] += 1

        drugs = c.get("patient", {}).get("drug", [])
        any_nsclc = False
        target_entry_nsclc = False
        has_steroid = False
        has_io = False
        start_dt = None
        end_dt = None
        rec_dt = parse_fda_date(c.get("receiptdate"))

        for dr in drugs:
            ind = str(dr.get("drugindication") or "").strip()
            ind_l = ind.lower()
            if any(sub in ind_l for sub in NSCLC_SUBSTRS):
                any_nsclc = True

            gnames = [g.lower() for g in dr.get("openfda", {}).get("generic_name", [])]
            mprod = str(dr.get("medicinalproduct") or "").lower()
            all_names = " ".join(gnames + [mprod])

            if any(st in all_names for st in STEROID_TERMS):
                has_steroid = True
            if any(io in all_names for io in ("pembrolizumab", "nivolumab", "atezolizumab", "durvalumab")):
                has_io = True

            is_target = (drug_name in all_names) and (str(dr.get("drugcharacterization") or "") == "1")
            if is_target:
                if ind:
                    ind_entry_counter[ind] += 1
                if any(sub in ind_l for sub in NSCLC_SUBSTRS):
                    target_entry_nsclc = True
                sd = parse_fda_date(dr.get("drugstartdate"))
                ed = parse_fda_date(dr.get("drugenddate"))
                if sd and (start_dt is None or sd < start_dt):
                    start_dt = sd
                if ed and (end_dt is None or ed > end_dt):
                    end_dt = ed

        if any_nsclc:
            rep_nsclc += 1
        if target_entry_nsclc:
            entry_nsclc += 1
        if has_steroid:
            steroid_n += 1
        if has_io:
            io_n += 1
        if start_dt:
            stop_or_rec = end_dt or rec_dt
            if stop_or_rec and stop_or_rec >= start_dt:
                delta = (stop_or_rec - start_dt).days
                if 0 <= delta <= 1825:
                    durations_days.append(delta)

    med_dur = round(statistics.median(durations_days), 1) if durations_days else None
    iqr_lo = round(statistics.quantiles(durations_days, n=4)[0], 1) if len(durations_days) >= 4 else None
    iqr_hi = round(statistics.quantiles(durations_days, n=4)[2], 1) if len(durations_days) >= 4 else None

    return {
        "audit_label": label,
        "drug": drug_name,
        "n_dedup_cases": n,
        "death_n": deaths,
        "death_pct": round(100.0 * deaths / n, 1) if n else 0.0,
        "hosp_n": hosps,
        "hosp_pct": round(100.0 * hosps / n, 1) if n else 0.0,
        "life_threat_n": lt,
        "report_level_nsclc_n": rep_nsclc,
        "report_level_nsclc_pct": round(100.0 * rep_nsclc / n, 1) if n else 0.0,
        "drug_entry_level_nsclc_n": entry_nsclc,
        "drug_entry_level_nsclc_pct": round(100.0 * entry_nsclc / n, 1) if n else 0.0,
        "steroid_coreg_n": steroid_n,
        "steroid_coreg_pct": round(100.0 * steroid_n / n, 1) if n else 0.0,
        "io_coreg_n": io_n,
        "io_coreg_pct": round(100.0 * io_n / n, 1) if n else 0.0,
        "duration_n_with_dates": len(durations_days),
        "median_start_to_stop_or_receipt_days": med_dur,
        "duration_iqr_days": f"{iqr_lo}-{iqr_hi}" if iqr_lo is not None else "",
        "top_suspect_indications": dict(ind_entry_counter.most_common(6)),
        "top_pts": dict(pt_counter.most_common(8)),
    }


def fetch_full_labels():
    summary = {}
    for drug, brand in [("sotorasib", "LUMAKRAS"), ("adagrasib", "KRAZATI")]:
        p = CACHE_DIR / f"label_{drug}_full.json"
        if p.exists():
            lab = json.loads(p.read_text(encoding="utf-8"))
        else:
            q = f'openfda.brand_name:"{brand}"'
            d = fetch_json(f"{API_LABEL}?search={urllib.parse.quote(q)}&limit=5")
            res = sorted(d.get("results", []), key=lambda x: x.get("effective_time", ""), reverse=True)
            assert res, f"No OpenFDA label found for {brand}"
            lab = res[0]
            p.write_text(json.dumps(lab, indent=2), encoding="utf-8")
        summary[drug] = {
            "brand": brand,
            "effective_time": lab.get("effective_time"),
            "set_id": lab.get("set_id"),
            "sections_chars": {
                k: len("\n".join(lab[k])) if isinstance(lab.get(k), list) else len(str(lab.get(k) or ""))
                for k in ["indications_and_usage", "dosage_and_administration", "warnings_and_cautions", "drug_interactions"]
                if k in lab
            },
        }
    return summary


def main():
    csv_rows = []
    N_global = faers_count(None)
    N_nsclc = faers_count(build_lucene([NSCLC_IND]))
    print(f"OpenFDA FAERS Global N = {N_global:,} | Strictly NSCLC-Stratified N = {N_nsclc:,}\n")

    bg_ae = {"Global": {}, "NSCLC": {}}
    for ae_nm, pts in AE_CLUSTERS.items():
        ae_q = ae_expr(pts)
        bg_ae["Global"][ae_nm] = faers_count(build_lucene([ae_q]))
        bg_ae["NSCLC"][ae_nm] = faers_count(build_lucene([NSCLC_IND, ae_q]))

    # 1. Six-Drug Active Comparator Matrix (Global & Strictly NSCLC-Stratified)
    for stratum, strat_terms, N_tot in [
        ("Global", [], N_global),
        ("NSCLC", [NSCLC_IND], N_nsclc),
    ]:
        print(f"=== {stratum.upper()} ACTIVE-COMPARATOR MATRIX (N = {N_tot:,}) ===")
        for dname, dq in DRUGS:
            base_terms = [suspect_q(dq)] + strat_terms
            n_drug = faers_count(build_lucene(base_terms))
            line_parts = [f"{dname:13s} (n={n_drug:6,d})"]
            for ae_nm, pts in AE_CLUSTERS.items():
                a = faers_count(build_lucene(base_terms + [ae_expr(pts)]))
                b = max(0, n_drug - a)
                c = max(0, bg_ae[stratum][ae_nm] - a)
                d = max(0, N_tot - n_drug - c)
                ror, lo, hi = ror_ci(a, b, c, d)
                pct = round(100.0 * a / n_drug, 2) if n_drug else 0.0
                csv_rows.append({
                    "analysis_type": "Comparator_ROR",
                    "stratum": stratum,
                    "drug_or_comparison": dname,
                    "endpoint": ae_nm,
                    "group1_n": n_drug,
                    "group1_events": a,
                    "group1_pct": pct,
                    "group2_n": N_tot - n_drug,
                    "group2_events": c,
                    "group2_pct": round(100.0 * c / (N_tot - n_drug), 2) if (N_tot - n_drug) else 0.0,
                    "ror_or_fisher_or": ror,
                    "ci95_low": lo,
                    "ci95_high": hi,
                    "p_value": "",
                })
                line_parts.append(f"{ae_nm[:6]}:{a}({pct:.1f}%,ROR={ror:.2f})")
            print("  " + " | ".join(line_parts))
        print()
    save_count_cache()

    # 2. Exact Two-Sided Fisher Real-World DDIs with strict Lucene AND NOT partition assertions
    print("=== REAL-WORLD EXACT TWO-SIDED FISHER DDIs ===")
    soto_sq = suspect_q(DRUGS[0][1])
    ada_sq = suspect_q(DRUGS[1][1])

    def run_ddi(stratum: str, label: str,
                g1_pos: list[str], g1_neg: str | None,
                g2_pos: list[str], g2_neg: str | None,
                endpoint: str, ae_q_override: str | None = None,
                parent_pos: list[str] | None = None):
        sf = [NSCLC_IND] if stratum == "NSCLC" else []
        n1 = faers_count(build_lucene(g1_pos + sf, g1_neg))
        n2 = faers_count(build_lucene(g2_pos + sf, g2_neg))
        eq = ae_q_override if ae_q_override else ae_expr(AE_CLUSTERS[endpoint])
        a = faers_count(build_lucene(g1_pos + sf + [eq], g1_neg))
        c = faers_count(build_lucene(g2_pos + sf + [eq], g2_neg))
        if parent_pos is not None:
            n_par = faers_count(build_lucene(parent_pos + sf))
            ev_par = faers_count(build_lucene(parent_pos + sf + [eq]))
            assert n1 + n2 == n_par, f"Partition N mismatch for {stratum} {label}: {n1}+{n2} != {n_par}"
            assert a + c == ev_par, f"Partition EV mismatch for {stratum} {label} {endpoint}: {a}+{c} != {ev_par}"
        b = max(0, n1 - a)
        d = max(0, n2 - c)
        odds, lo, hi, pval = fisher_or_ci(a, b, c, d)
        p1 = round(100.0 * a / n1, 2) if n1 else 0.0
        p2 = round(100.0 * c / n2, 2) if n2 else 0.0
        csv_rows.append({
            "analysis_type": "Fisher_DDI",
            "stratum": stratum,
            "drug_or_comparison": label,
            "endpoint": endpoint,
            "group1_n": n1,
            "group1_events": a,
            "group1_pct": p1,
            "group2_n": n2,
            "group2_events": c,
            "group2_pct": p2,
            "ror_or_fisher_or": odds,
            "ci95_low": lo,
            "ci95_high": hi,
            "p_value": f"{pval:.3e}",
        })
        print(
            f"  [{stratum:6s}] {label:42s} | {endpoint:20s} | "
            f"{a:4d}/{n1:4d} ({p1:5.2f}%) vs {c:4d}/{n2:4d} ({p2:5.2f}%) | OR={odds:6.2f} ({lo:.2f}-{hi:.2f}), p={pval:.2e}"
        )

    ineff_q = 'patient.reaction.reactionmeddrapt.exact:"DRUG INEFFECTIVE" OR patient.reaction.reactionmeddrapt.exact:"DISEASE PROGRESSION"'

    for stratum in ["Global", "NSCLC"]:
        for ep in ["Broad_Hepatotoxicity", "Severe_Liver_Failure", "Pneumonitis_ILD"]:
            run_ddi(stratum, "Sotorasib+IO vs Sotorasib(no IO)", [soto_sq, IO_Q], None, [soto_sq], IO_Q, ep, parent_pos=[soto_sq])
            run_ddi(stratum, "Adagrasib+IO vs Adagrasib(no IO)", [ada_sq, IO_Q], None, [ada_sq], IO_Q, ep, parent_pos=[ada_sq])
            run_ddi(stratum, "Sotorasib+IO vs Adagrasib+IO",     [soto_sq, IO_Q], None, [ada_sq, IO_Q], None, ep)
        for ep in ["Broad_Hepatotoxicity", "Severe_Liver_Failure", "Pneumonitis_ILD", "Nephrotoxicity_AKI", "QTc_TdP", "Diarrhea_Colitis"]:
            run_ddi(stratum, "Sotorasib(no IO) vs Adagrasib(no IO)", [soto_sq], IO_Q, [ada_sq], IO_Q, ep)
        run_ddi(stratum, "Sotorasib vs Adagrasib (PPI/H2 Leakage)", [soto_sq], None, [ada_sq], None, "PPI_H2_CoReporting", ae_q_override=PPI_H2_Q)
        run_ddi(stratum, "Sotorasib+PPI/H2 vs Sotorasib(no PPI)", [soto_sq, PPI_H2_Q], None, [soto_sq], PPI_H2_Q, "Drug_Ineffective_Prog", ae_q_override=ineff_q, parent_pos=[soto_sq])
        run_ddi(stratum, "Adagrasib+QTc_Drugs vs Adagrasib(no QTc)", [ada_sq, QTC_DRUG_Q], None, [ada_sq], QTC_DRUG_Q, "QTc_TdP", parent_pos=[ada_sq])
        run_ddi(stratum, "Sotorasib+QTc_Drugs vs Sotorasib(no QTc)", [soto_sq, QTC_DRUG_Q], None, [soto_sq], QTC_DRUG_Q, "QTc_TdP", parent_pos=[soto_sq])

    for ep in ["Diarrhea_Colitis", "Severe_Rash_SCAR", "Broad_Hepatotoxicity", "Nephrotoxicity_AKI"]:
        run_ddi("Global", "Adagrasib+Cetux vs Sotorasib+Panit", [ada_sq, CETUX_Q], None, [soto_sq, PANIT_Q], None, ep)
    for ep in ["Diarrhea_Colitis", "Severe_Rash_SCAR"]:
        run_ddi("Global", "Adagrasib+Cetux vs Adagrasib(no Cetux)", [ada_sq, CETUX_Q], None, [ada_sq], CETUX_Q, ep, parent_pos=[ada_sq])
        run_ddi("Global", "Sotorasib+Panit vs Sotorasib(no Panit)", [soto_sq, PANIT_Q], None, [soto_sq], PANIT_Q, ep, parent_pos=[soto_sq])
    save_count_cache()

    # 3. Deduplicated Case-Level Audits
    print("\n=== DEDUPLICATED CASE-LEVEL SEVERITY, INDICATION & DURATION AUDITS ===")
    case_audits = [
        audit_case_series("Sotorasib_Broad_Hepatotoxicity", "sotorasib", build_lucene([soto_sq, ae_expr(AE_CLUSTERS["Broad_Hepatotoxicity"])])),
        audit_case_series("Sotorasib_Severe_Liver_Failure", "sotorasib", build_lucene([soto_sq, ae_expr(AE_CLUSTERS["Severe_Liver_Failure"])])),
        audit_case_series("Sotorasib_IO_Broad_Hepatotoxicity", "sotorasib", build_lucene([soto_sq, IO_Q, ae_expr(AE_CLUSTERS["Broad_Hepatotoxicity"])])),
        audit_case_series("Adagrasib_Broad_Hepatotoxicity", "adagrasib", build_lucene([ada_sq, ae_expr(AE_CLUSTERS["Broad_Hepatotoxicity"])])),
        audit_case_series("Adagrasib_Nephrotoxicity_AKI",   "adagrasib", build_lucene([ada_sq, ae_expr(AE_CLUSTERS["Nephrotoxicity_AKI"])])),
        audit_case_series("Adagrasib_QTc_TdP",              "adagrasib", build_lucene([ada_sq, ae_expr(AE_CLUSTERS["QTc_TdP"])])),
        audit_case_series("Sotorasib_Pneumonitis_ILD",      "sotorasib", build_lucene([soto_sq, ae_expr(AE_CLUSTERS["Pneumonitis_ILD"])])),
        audit_case_series("Adagrasib_Pneumonitis_ILD",      "adagrasib", build_lucene([ada_sq, ae_expr(AE_CLUSTERS["Pneumonitis_ILD"])])),
    ]
    for ca in case_audits:
        print(
            f"  {ca['audit_label']:34s} | n={ca['n_dedup_cases']:3d} | death={ca['death_n']} ({ca['death_pct']:.1f}%) | "
            f"hosp={ca['hosp_n']} ({ca['hosp_pct']:.1f}%) | NSCLC_rep={ca['report_level_nsclc_n']} ({ca['report_level_nsclc_pct']:.1f}%) "
            f"vs NSCLC_entry={ca['drug_entry_level_nsclc_n']} ({ca['drug_entry_level_nsclc_pct']:.1f}%) | "
            f"steroid={ca['steroid_coreg_pct']:.1f}% | IO={ca['io_coreg_pct']:.1f}% | "
            f"med_start_to_stop_or_rec={ca['median_start_to_stop_or_receipt_days']}d (n={ca['duration_n_with_dates']}/{ca['n_dedup_cases']})"
        )
        csv_rows.append({
            "analysis_type": "Case_Audit",
            "stratum": "Global_Dedup",
            "drug_or_comparison": ca["audit_label"],
            "endpoint": f"death={ca['death_pct']}%|hosp={ca['hosp_pct']}%|NSCLC_rep={ca['report_level_nsclc_pct']}%|NSCLC_entry={ca['drug_entry_level_nsclc_pct']}%|steroid={ca['steroid_coreg_pct']}%|IO={ca['io_coreg_pct']}%",
            "group1_n": ca["n_dedup_cases"],
            "group1_events": ca["death_n"],
            "group1_pct": ca["death_pct"],
            "group2_n": ca["duration_n_with_dates"],
            "group2_events": ca["hosp_n"],
            "group2_pct": ca["hosp_pct"],
            "ror_or_fisher_or": ca["median_start_to_stop_or_receipt_days"] if ca["median_start_to_stop_or_receipt_days"] is not None else "",
            "ci95_low": ca["report_level_nsclc_n"],
            "ci95_high": ca["drug_entry_level_nsclc_n"],
            "p_value": ca["duration_iqr_days"],
        })

    label_summary = fetch_full_labels()
    (CACHE_DIR / "case_audits_detail.json").write_text(json.dumps(case_audits, indent=2), encoding="utf-8")
    (CACHE_DIR / "label_summary.json").write_text(json.dumps(label_summary, indent=2), encoding="utf-8")

    out_csv = BASE_DIR / "faers_kras_results.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)
    print(f"\nSaved {len(csv_rows)} FAERS rows to {out_csv}")


if __name__ == "__main__":
    main()
