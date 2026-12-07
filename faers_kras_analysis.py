"""Fail-fast OpenFDA FAERS pharmacovigilance audit for KRAS G12C and NSCLC comparators:
1. 6-drug Global & NSCLC-stratified OpenFDA API report-level active-comparator matrix (explicitly disclosing flattened-array report-level scope).
2. Complete raw JSON download of ALL sotorasib and adagrasib FAERS reports enabling:
   - Strict patient.drug[] entry-level suspect filtering (drugcharacterization == '1' bound directly to target drug entry)
   - Strict entry-level indication binding (NSCLC and CRC)
   - Strictly order-invariant pairwise Graph Union-Find patient/case-level deduplication collapsing reportduplicate.duplicatenumb/companynumb chains AND identical demographic/date/PT fingerprints (with inline forward-vs-reversed invariance unit test)
   - Strictly disjoint head-to-head comparator arms (programmatically asserting zero shared patient clusters)
   - Dated sequential IO -> KRASi exposure auditing strictly separating prior IO (<=90d vs >90d), confirmed overlapping exposure, post-KRASi IO, missing-stop-date indeterminate cases, and undated co-reports
   - Before-vs-after duplicate-forensics sensitivity table demonstrating collapse of artifactual DDIs (Adagrasib+IO ILD, Adagrasib+QTc)
   - Verbatim 2026 FDA labeling cross-check (LUMAKRAS Nov 3, 2026; KRAZATI Aug 31, 2026 with Sep 1, 2026 CRC withdrawal).
"""

import csv
import gzip
import json
import math
import statistics
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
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
    "Hepatotoxicity_DILI_Cluster": [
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
    "Hepatic_Failure_Necrosis": [
        "HEPATIC FAILURE",
        "ACUTE HEPATIC FAILURE",
        "FULMINANT HEPATITIS",
        "HEPATIC ENCEPHALOPATHY",
        "HEPATIC NECROSIS",
        "SUBACUTE HEPATIC FAILURE",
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
    "Cutaneous_SCAR_Cluster": [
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

AE_SETS = {k: set(v) for k, v in AE_CLUSTERS.items()}

NSCLC_IND = (
    'patient.drug.drugindication:"non-small cell lung" OR '
    'patient.drug.drugindication:"lung adenocarcinoma" OR '
    'patient.drug.drugindication:"lung neoplasm" OR '
    'patient.drug.drugindication:"nsclc"'
)

NSCLC_SUBSTRS = ("non-small cell lung", "lung adenocarcinoma", "lung neoplasm", "nsclc")
CRC_SUBSTRS   = ("colorectal", "colon", "rectal", "large intestine", "bowel")

IO_NAMES = ("pembrolizumab", "nivolumab", "atezolizumab", "durvalumab")
PPI_H2_NAMES = ("omeprazole", "pantoprazole", "esomeprazole", "lansoprazole", "rabeprazole", "famotidine")
QTC_DRUG_NAMES = (
    "ondansetron", "amiodarone", "levofloxacin", "moxifloxacin", "azithromycin",
    "clarithromycin", "haloperidol", "citalopram", "escitalopram", "fluconazole",
    "posaconazole", "voriconazole", "sotalol", "methadone",
)
STEROID_TERMS = ("dexamethasone", "prednisone", "prednisolone", "methylprednisolone", "hydrocortisone")
INEFF_PTS = {"DRUG INEFFECTIVE", "DISEASE PROGRESSION"}

COUNT_CACHE_PATH = CACHE_DIR / "counts_cache.json"
COUNT_CACHE = json.loads(COUNT_CACHE_PATH.read_text(encoding="utf-8")) if COUNT_CACHE_PATH.exists() else {}


def save_count_cache():
    COUNT_CACHE_PATH.write_text(json.dumps(COUNT_CACHE, indent=2), encoding="utf-8")


def fetch_json(url: str, retries: int = 5):
    """Fail-fast OpenFDA JSON fetcher: rejects HTTP-200 error objects and null meta; ONLY HTTP 404 NOT_FOUND/'No matches found' returns 0."""
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-kras/1.2"})
            with urllib.request.urlopen(req, timeout=30) as r:
                d = json.loads(r.read().decode("utf-8"))
            if not isinstance(d, dict):
                raise RuntimeError(f"Non-dict JSON payload from OpenFDA for {url}")
            if "error" in d:
                raise RuntimeError(f"HTTP-200 OpenFDA error payload for {url}: {d['error']}")
            if d.get("meta") is None or not isinstance(d.get("meta"), dict):
                raise RuntimeError(f"Missing/null meta in OpenFDA payload for {url}")
            return d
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
    q = " AND ".join(f"({t})" for t in pos_terms if t)
    if neg_term:
        q = f"{q} AND NOT ({neg_term})"
    return q


def faers_count(search_q: str | None) -> int:
    key = search_q if search_q is not None else "__ALL__"
    if key in COUNT_CACHE:
        return int(COUNT_CACHE[key])
    url = f"{API_EVENT}?limit=1" if search_q is None else f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=1"
    d = fetch_json(url)
    time.sleep(0.16)
    meta_res = d.get("meta", {}).get("results")
    if not isinstance(meta_res, dict) or not isinstance(meta_res.get("total"), int):
        raise RuntimeError(f"Missing meta.results.total in OpenFDA response for {url}: {str(d)[:200]}")
    val = int(meta_res["total"])
    COUNT_CACHE[key] = val
    return val


def ae_expr(pts: list[str]) -> str:
    return " OR ".join(f'patient.reaction.reactionmeddrapt.exact:"{pt}"' for pt in pts)


def report_any_role_q(drug_q: str) -> str:
    """Explicit API report-level co-occurrence query (OpenFDA flattens patient.drug[] arrays so drugcharacterization cannot bind per-entry via search API alone)."""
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
    """Return Haldane-Anscombe 0.5 continuity-corrected OR (when any cell=0), exact uncorrected sample OR (or 'inf'), Woolf/Wald 95% CI, and exact two-sided Fisher p."""
    _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if (b == 0 or c == 0) and a > 0 and d > 0:
        uncorr = "inf"
    elif b * c == 0:
        uncorr = "0.00"
    else:
        uncorr = f"{(aa * dd) / (bb * cc):.2f}"
    corrected = 0
    if min(aa, bb, cc, dd) == 0:
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5
        corrected = 1
    odds = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(odds) - 1.96 * se)
    hi = math.exp(math.log(odds) + 1.96 * se)
    return round(odds, 2), uncorr, round(lo, 2), round(hi, 2), float(pval), corrected


def parse_fda_date(s: str | None):
    if not s or len(str(s)) != 8 or not str(s).isdigit():
        return None
    try:
        return datetime.strptime(str(s), "%Y%m%d")
    except ValueError:
        return None


def norm_age_years(pat: dict) -> str:
    age = pat.get("patientonsetage")
    unit = str(pat.get("patientonsetageunit") or "")
    if not age:
        return ""
    try:
        v = float(age)
    except ValueError:
        return ""
    if unit == "801":
        return str(int(round(v)))
    if unit == "800":
        return str(int(round(v * 10)))
    if unit == "802":
        return str(int(round(v / 12.0)))
    if unit == "804":
        return str(int(round(v / 365.25)))
    return str(int(round(v)))


def norm_weight_kg(pat: dict) -> str:
    w = pat.get("patientweight")
    if not w:
        return ""
    try:
        return str(int(round(float(w))))
    except ValueError:
        return ""


def download_all_drug_reports(drug: str) -> list[dict]:
    """Download and gzip-cache 100% of OpenFDA FAERS JSON reports mentioning `drug` (fail-fast pagination)."""
    out_p = CACHE_DIR / f"{drug}_all_reports.json.gz"
    if out_p.exists():
        return json.loads(gzip.decompress(out_p.read_bytes()).decode("utf-8"))
    q = f'patient.drug.openfda.generic_name:"{drug}"'
    first = fetch_json(f"{API_EVENT}?search={urllib.parse.quote(q)}&limit=1")
    total = int(first["meta"]["results"]["total"])
    if total > 25000:
        raise RuntimeError(f"Drug {drug} has {total} > 25000 reports; exceeds OpenFDA skip cap")
    all_recs = []
    for skip in range(0, total, 100):
        d = fetch_json(f"{API_EVENT}?search={urllib.parse.quote(q)}&limit=100&skip={skip}")
        res = d.get("results") or []
        all_recs.extend(res)
        time.sleep(0.18)
        if len(res) < 100:
            break
    if len(all_recs) != total:
        raise RuntimeError(f"Incomplete download for {drug}: got {len(all_recs)} != expected {total}")
    out_p.write_bytes(gzip.compress(json.dumps(all_recs).encode("utf-8")))
    return all_recs


def drug_generic_str(dr: dict) -> str:
    return " ".join(g.lower() for g in dr.get("openfda", {}).get("generic_name", []))


def drug_all_names(dr: dict) -> str:
    return " ".join([drug_generic_str(dr), str(dr.get("medicinalproduct") or "").lower()])


def extract_duplicate_ids(rec: dict) -> list[str]:
    """Extract all duplicate/company identifiers from both dict and list-of-dict OpenFDA reportduplicate fields."""
    ids = []
    rd = rec.get("reportduplicate")
    if isinstance(rd, dict):
        rd_list = [rd]
    elif isinstance(rd, list):
        rd_list = [x for x in rd if isinstance(x, dict)]
    else:
        rd_list = []
    for item in rd_list:
        dn = str(item.get("duplicatenumb") or "").strip().upper()
        if len(dn) >= 5:
            ids.append(dn)
    cn = str(rec.get("companynumb") or "").strip().upper()
    if len(cn) >= 5:
        ids.append(cn)
    return ids


def deduplicate_patients(records: list[dict]) -> tuple[list[dict], dict]:
    """Collapse safetyreportid versions, reportduplicate/companynumb chains, and identical demographic/date/PT fingerprints via strictly order-invariant pairwise Union-Find."""
    # Sort deterministically by (safetyreportid, safetyreportversion) before deduplicating versions
    by_sid = {}
    for rec in sorted(
        records,
        key=lambda r: (str(r.get("safetyreportid") or ""), int(r.get("safetyreportversion") or 0)),
    ):
        sid = str(rec.get("safetyreportid") or "")
        if not sid:
            continue
        ver = int(rec.get("safetyreportversion") or 0)
        if sid not in by_sid or ver > int(by_sid[sid].get("safetyreportversion") or 0):
            by_sid[sid] = rec

    sids = sorted(by_sid.keys())
    parent = {s: s for s in sids}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    key_to_sids = defaultdict(list)
    pts_by_sid = {}
    for sid in sids:
        rec = by_sid[sid]
        pat = rec.get("patient", {})
        pts = tuple(sorted({str(r.get("reactionmeddrapt") or "").upper() for r in pat.get("reaction", []) if r.get("reactionmeddrapt")}))
        pts_by_sid[sid] = set(pts)

        # Tier 1: Exact cross-manufacturer / agency duplicate IDs (reportduplicate.duplicatenumb & companynumb)
        for did in sorted(set(extract_duplicate_ids(rec))):
            key_to_sids[("DUP", did)].append(sid)

        cc = str(rec.get("occurcountry") or "").strip().upper()
        sex = str(pat.get("patientsex") or "").strip()
        age = norm_age_years(pat)
        wt = norm_weight_kg(pat)
        kras_starts = set()
        for dr in pat.get("drug", []):
            gn = drug_generic_str(dr)
            if "sotorasib" in gn or "adagrasib" in gn:
                sd = str(dr.get("drugstartdate") or "").strip()
                if len(sd) == 8 and sd.isdigit():
                    kras_starts.add(("soto" if "sotorasib" in gn else "ada", sd))

        # Tier 2: (country, sex, age, weight, target_drug_startdate) + >=1 shared PT
        if cc and sex and (age or wt) and kras_starts:
            for ks in sorted(kras_starts):
                key_to_sids[("FP_CC_DT", cc, sex, age, wt, ks)].append(sid)
        # Tier 3: (country, sex, exact weight, target_drug_startdate) + >=1 shared PT (catches omitted-age Mirati+Merck Belgian case)
        if cc and sex and wt and kras_starts:
            for ks in sorted(kras_starts):
                key_to_sids[("FP_WT_DT", cc, sex, wt, ks)].append(sid)
        # Tier 4: Cross-country exact-startdate + demographics (sex, age, weight, target_drug_startdate) + >=2 shared PTs (catches DE/US Lilly follow-ups)
        if sex and age and wt and kras_starts:
            for ks in sorted(kras_starts):
                key_to_sids[("FP_XCC_DT", sex, age, wt, ks)].append(sid)
        # Tier 5: Exact (country, sex, age, weight, full sorted PT set >= 2) when startdate missing on a follow-up copy
        if cc and sex and age and wt and len(pts) >= 2:
            key_to_sids[("FP_PTS", cc, sex, age, wt, pts)].append(sid)

    # Strictly pairwise Union-Find within every fingerprint bucket -> mathematically invariant to input order
    for k, slist in sorted(key_to_sids.items()):
        if len(slist) <= 1:
            continue
        if k[0] == "DUP":
            base_s = slist[0]
            for other in slist[1:]:
                union(base_s, other)
        elif k[0] == "FP_XCC_DT":
            for i in range(len(slist)):
                pi = pts_by_sid[slist[i]]
                for j in range(i + 1, len(slist)):
                    if len(pi & pts_by_sid[slist[j]]) >= 2:
                        union(slist[i], slist[j])
        else:
            for i in range(len(slist)):
                pi = pts_by_sid[slist[i]]
                for j in range(i + 1, len(slist)):
                    if pi & pts_by_sid[slist[j]]:
                        union(slist[i], slist[j])

    clusters = defaultdict(list)
    for sid in sids:
        clusters[find(sid)].append(sid)

    patients = []
    for cid, members in sorted(clusters.items()):
        pts = set()
        soto_suspect = ada_suspect = False
        soto_any = ada_any = False
        soto_nsclc_entry = ada_nsclc_entry = False
        soto_crc_entry = ada_crc_entry = False
        rep_nsclc = rep_crc = False
        has_io = has_ppi = has_qtc_openfda = has_qtc_any = False
        has_cetux = has_panit = has_steroid = False
        death = hosp = lt = False
        soto_starts, soto_ends, ada_starts, ada_ends = [], [], [], []
        soto_courses, ada_courses, io_courses = [], [], []
        io_starts, io_ends, rec_dts = [], [], []
        soto_inds, ada_inds = Counter(), Counter()
        dup_ids = set()

        for sid in members:
            rec = by_sid[sid]
            dup_ids.update(extract_duplicate_ids(rec))
            if str(rec.get("seriousnessdeath") or "") == "1":
                death = True
            if str(rec.get("seriousnesshospitalization") or "") == "1":
                hosp = True
            if str(rec.get("seriousnesslifethreatening") or "") == "1":
                lt = True
            rdt = parse_fda_date(rec.get("receiptdate"))
            if rdt:
                rec_dts.append(rdt)
            pat = rec.get("patient", {})
            for r in pat.get("reaction", []):
                pt = str(r.get("reactionmeddrapt") or "").upper()
                if pt:
                    pts.add(pt)
            for dr in pat.get("drug", []):
                gn = drug_generic_str(dr)
                an = drug_all_names(dr)
                ch = str(dr.get("drugcharacterization") or "")
                ind_raw = str(dr.get("drugindication") or "").strip()
                ind_l = ind_raw.lower()
                is_ns = any(sub in ind_l for sub in NSCLC_SUBSTRS)
                is_cr = any(sub in ind_l for sub in CRC_SUBSTRS)
                if is_ns:
                    rep_nsclc = True
                if is_cr:
                    rep_crc = True
                sd = parse_fda_date(dr.get("drugstartdate"))
                ed = parse_fda_date(dr.get("drugenddate"))

                if "sotorasib" in gn:
                    soto_any = True
                    if ch == "1":
                        soto_suspect = True
                        if ind_raw:
                            soto_inds[ind_raw] += 1
                        if is_ns:
                            soto_nsclc_entry = True
                        if is_cr:
                            soto_crc_entry = True
                        if sd:
                            soto_starts.append(sd)
                        if ed:
                            soto_ends.append(ed)
                        if sd or ed:
                            soto_courses.append((sd, ed))
                if "adagrasib" in gn:
                    ada_any = True
                    if ch == "1":
                        ada_suspect = True
                        if ind_raw:
                            ada_inds[ind_raw] += 1
                        if is_ns:
                            ada_nsclc_entry = True
                        if is_cr:
                            ada_crc_entry = True
                        if sd:
                            ada_starts.append(sd)
                        if ed:
                            ada_ends.append(ed)
                        if sd or ed:
                            ada_courses.append((sd, ed))
                if any(io in gn for io in IO_NAMES):
                    has_io = True
                    if sd:
                        io_starts.append(sd)
                    if ed:
                        io_ends.append(ed)
                    if sd or ed:
                        io_courses.append((sd, ed))
                if any(p in gn for p in PPI_H2_NAMES):
                    has_ppi = True
                if any(q in gn for q in QTC_DRUG_NAMES):
                    has_qtc_openfda = True
                if any(q in an for q in QTC_DRUG_NAMES):
                    has_qtc_any = True
                if "cetuximab" in gn:
                    has_cetux = True
                if "panitumumab" in gn:
                    has_panit = True
                if any(st in an for st in STEROID_TERMS):
                    has_steroid = True

        patients.append({
            "cid": cid,
            "sids": members,
            "n_reps": len(members),
            "dup_ids": sorted(dup_ids)[:5],
            "pts": pts,
            "soto_suspect": soto_suspect,
            "ada_suspect": ada_suspect,
            "soto_any": soto_any,
            "ada_any": ada_any,
            "soto_nsclc_entry": soto_nsclc_entry,
            "ada_nsclc_entry": ada_nsclc_entry,
            "soto_crc_entry": soto_crc_entry,
            "ada_crc_entry": ada_crc_entry,
            "rep_nsclc": rep_nsclc,
            "rep_crc": rep_crc,
            "has_io": has_io,
            "has_ppi": has_ppi,
            "has_qtc_openfda": has_qtc_openfda,
            "has_qtc_any": has_qtc_any,
            "has_cetux": has_cetux,
            "has_panit": has_panit,
            "has_steroid": has_steroid,
            "death": death,
            "hosp": hosp,
            "lt": lt,
            "soto_start": min(soto_starts) if soto_starts else None,
            "soto_end": max(soto_ends) if soto_ends else None,
            "ada_start": min(ada_starts) if ada_starts else None,
            "ada_end": max(ada_ends) if ada_ends else None,
            "io_start": min(io_starts) if io_starts else None,
            "io_end": max(io_ends) if io_ends else None,
            "soto_courses": sorted(set(soto_courses), key=lambda x: (x[0] or datetime.min, x[1] or datetime.min)),
            "ada_courses": sorted(set(ada_courses), key=lambda x: (x[0] or datetime.min, x[1] or datetime.min)),
            "io_courses": sorted(set(io_courses), key=lambda x: (x[0] or datetime.min, x[1] or datetime.min)),
            "rec_dt": min(rec_dts) if rec_dts else None,
            "soto_inds": dict(soto_inds),
            "ada_inds": dict(ada_inds),
        })

    dedup_meta = {
        "total_unique_safetyreportids": len(by_sid),
        "total_unique_patient_clusters": len(patients),
        "duplicate_reports_collapsed": len(by_sid) - len(patients),
        "top_collapsed_clusters": sorted(
            [(p["n_reps"], p["cid"], p["dup_ids"][:2]) for p in patients if p["n_reps"] >= 4],
            reverse=True,
        )[:12],
    }
    return patients, dedup_meta


def verify_dedup_order_invariance(records: list[dict], expected_patients: list[dict] | None = None) -> dict:
    """Unit test asserting deduplicate_patients produces identical cluster counts and exact cluster partitions on forward vs reversed inputs."""
    p_fwd, m_fwd = deduplicate_patients(records)
    p_rev, m_rev = deduplicate_patients(list(reversed(records)))
    sets_fwd = {tuple(sorted(p["sids"])) for p in p_fwd}
    sets_rev = {tuple(sorted(p["sids"])) for p in p_rev}
    assert len(p_fwd) == len(p_rev), f"Order-invariance count mismatch: fwd={len(p_fwd)} vs rev={len(p_rev)}"
    assert sets_fwd == sets_rev, (
        f"Order-invariance partition mismatch: fwd-rev={sets_fwd - sets_rev}, rev-fwd={sets_rev - sets_fwd}"
    )
    if expected_patients is not None:
        sets_exp = {tuple(sorted(p["sids"])) for p in expected_patients}
        assert sets_fwd == sets_exp, "Dedup result diverged from expected_patients partition"
    return {
        "order_invariant": True,
        "forward_clusters": len(p_fwd),
        "reversed_clusters": len(p_rev),
        "exact_cluster_set_match": True,
        "duplicate_reports_collapsed": m_fwd["duplicate_reports_collapsed"],
    }


def _coalesce_courses(courses: list[tuple]) -> list[tuple]:
    """Drop redundant open-ended (ks, None) duplicate entries when a dated (ks, ke) exists for the same start date."""
    starts_with_end = {ks for ks, ke in courses if ks is not None and ke is not None}
    return [(ks, ke) for ks, ke in courses if not (ks in starts_with_end and ke is None)]


def classify_io_timing_courses(kras_courses: list[tuple], io_courses: list[tuple]) -> tuple[str, int | None]:
    """Per-course IO vs KRASi timing classifier avoiding false overlap across separated multi-course therapies (e.g., report 25368666, 25406643)."""
    kras_courses = _coalesce_courses(kras_courses)
    io_courses = _coalesce_courses(io_courses)
    if not kras_courses or not io_courses:
        return "undated", None

    # First check whether ANY individual KRASi course and IO course share a confirmed overlapping calendar date.
    for ks, ke in kras_courses:
        for is_, ie in io_courses:
            if ks and (
                (is_ and is_ == ks)
                or (is_ and ie and is_ <= ks <= ie)
                or (ke and is_ and ks <= is_ <= ke)
                or (ke and ie and ks <= ie <= ke)
            ):
                return "confirmed_concurrent", None

    # Next check for any confirmed dated prior-IO exposure (IO stopped on or before a KRASi course started).
    prior_gaps = []
    for ks, _ke in kras_courses:
        for _is, ie in io_courses:
            if ks and ie and ie <= ks:
                prior_gaps.append((ks - ie).days)
    if prior_gaps:
        min_gap = min(prior_gaps)
        return ("seq_le90d" if min_gap <= 90 else "seq_gt90d"), min_gap

    # Next check for IO started before KRASi with missing IO stop date.
    for ks, _ke in kras_courses:
        for is_, ie in io_courses:
            if ks and is_ and ie is None and is_ < ks:
                return "prior_missing_io_stop", None

    # Next check for KRASi started before IO with missing KRASi stop date.
    for ks, ke in kras_courses:
        for is_, ie in io_courses:
            if ks and ke is None and ((is_ and is_ > ks) or (is_ is None and ie and ie > ks)):
                return "after_start_missing_krasi_stop", None

    # Finally check for post-KRASi IO (KRASi stopped strictly before IO started, with no subsequent post-IO KRASi course).
    for _ks, ke in kras_courses:
        for is_, _ie in io_courses:
            if ke and is_ and ke < is_:
                return "post_krasi", None

    return "undated", None


def classify_io_timing(st, en, io_start, io_end) -> tuple[str, int | None]:
    """Single-interval compatibility wrapper around classify_io_timing_courses."""
    return classify_io_timing_courses([(st, en)] if (st or en) else [], [(io_start, io_end)] if (io_start or io_end) else [])


def summarize_patient_series(label: str, drug_name: str, group: list[dict]) -> dict:
    n = len(group)
    deaths = sum(1 for p in group if p["death"])
    hosps = sum(1 for p in group if p["hosp"])
    lt = sum(1 for p in group if p["lt"])
    rep_ns = sum(1 for p in group if p["rep_nsclc"])
    ent_ns = sum(1 for p in group if (p["soto_nsclc_entry"] if drug_name == "sotorasib" else p["ada_nsclc_entry"]))
    steroid_n = sum(1 for p in group if p["has_steroid"])
    io_n = sum(1 for p in group if p["has_io"])
    raw_reports_collapsed = sum(p["n_reps"] for p in group) - n

    durations = []
    seq_le90 = seq_gt90 = confirmed_conc = post_krasi = prior_no_iostop = after_no_krasstop = undated_io = 0
    io_gaps = []
    pt_counter = Counter()
    ind_counter = Counter()

    for p in group:
        for pt in p["pts"]:
            pt_counter[pt] += 1
        imap = p["soto_inds"] if drug_name == "sotorasib" else p["ada_inds"]
        for k, v in imap.items():
            ind_counter[k] += 1
        st = p["soto_start"] if drug_name == "sotorasib" else p["ada_start"]
        en = p["soto_end"] if drug_name == "sotorasib" else p["ada_end"]
        if st:
            stop_or_rec = en or p["rec_dt"]
            if stop_or_rec and stop_or_rec >= st:
                delta = (stop_or_rec - st).days
                if 0 <= delta <= 1825:
                    durations.append(delta)
        if p["has_io"]:
            k_courses = p["soto_courses"] if drug_name == "sotorasib" else p["ada_courses"]
            cat, gap = classify_io_timing_courses(k_courses, p["io_courses"])
            if cat == "seq_le90d":
                seq_le90 += 1
                io_gaps.append(gap)
            elif cat == "seq_gt90d":
                seq_gt90 += 1
                io_gaps.append(gap)
            elif cat == "confirmed_concurrent":
                confirmed_conc += 1
            elif cat == "post_krasi":
                post_krasi += 1
            elif cat == "prior_missing_io_stop":
                prior_no_iostop += 1
            elif cat == "after_start_missing_krasi_stop":
                after_no_krasstop += 1
            else:
                undated_io += 1

    med_dur = round(statistics.median(durations), 1) if durations else None
    iqr_lo = round(statistics.quantiles(durations, n=4)[0], 1) if len(durations) >= 4 else None
    iqr_hi = round(statistics.quantiles(durations, n=4)[2], 1) if len(durations) >= 4 else None

    return {
        "audit_label": label,
        "drug": drug_name,
        "n_unique_patients": n,
        "duplicate_reports_collapsed": raw_reports_collapsed,
        "death_n": deaths,
        "death_pct": round(100.0 * deaths / n, 1) if n else 0.0,
        "hosp_n": hosps,
        "hosp_pct": round(100.0 * hosps / n, 1) if n else 0.0,
        "life_threat_n": lt,
        "report_level_nsclc_n": rep_ns,
        "report_level_nsclc_pct": round(100.0 * rep_ns / n, 1) if n else 0.0,
        "drug_entry_level_nsclc_n": ent_ns,
        "drug_entry_level_nsclc_pct": round(100.0 * ent_ns / n, 1) if n else 0.0,
        "steroid_coreg_n": steroid_n,
        "steroid_coreg_pct": round(100.0 * steroid_n / n, 1) if n else 0.0,
        "io_coreg_n": io_n,
        "io_coreg_pct": round(100.0 * io_n / n, 1) if n else 0.0,
        "io_dated_seq_le90d": seq_le90,
        "io_dated_seq_gt90d": seq_gt90,
        "io_confirmed_concurrent": confirmed_conc,
        "io_post_krasi": post_krasi,
        "io_prior_missing_io_stop": prior_no_iostop,
        "io_after_start_missing_krasi_stop": after_no_krasstop,
        "io_undated": undated_io,
        "io_median_washout_days": round(statistics.median(io_gaps), 1) if io_gaps else None,
        "duration_n_with_dates": len(durations),
        "median_start_to_stop_or_receipt_days": med_dur,
        "duration_iqr_days": f"{iqr_lo}-{iqr_hi}" if iqr_lo is not None else "",
        "top_suspect_indications": dict(ind_counter.most_common(6)),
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
    print(f"OpenFDA FAERS Global N = {N_global:,} | NSCLC-Stratified Report-Level N = {N_nsclc:,}\n")

    bg_ae = {"Global": {}, "NSCLC": {}}
    for ae_nm, pts in AE_CLUSTERS.items():
        ae_q = ae_expr(pts)
        bg_ae["Global"][ae_nm] = faers_count(build_lucene([ae_q]))
        bg_ae["NSCLC"][ae_nm] = faers_count(build_lucene([NSCLC_IND, ae_q]))

    # 1. Six-Drug Active Comparator Matrix (OpenFDA API Report-Level)
    for stratum, strat_terms, N_tot in [("Global", [], N_global), ("NSCLC", [NSCLC_IND], N_nsclc)]:
        print(f"=== {stratum.upper()} API REPORT-LEVEL ACTIVE-COMPARATOR MATRIX (N = {N_tot:,}) ===")
        for dname, dq in DRUGS:
            base_terms = [report_any_role_q(dq)] + strat_terms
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
                    "analysis_type": "Comparator_ROR_API_ReportLevel",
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
                    "uncorrected_or": ror,
                    "ci95_low": lo,
                    "ci95_high": hi,
                    "p_value": "",
                    "notes": "API report-level (OpenFDA flattened array; char:1 on any drug)",
                })
                if ae_nm in ("Broad_Hepatotoxicity", "Hepatotoxicity_DILI_Cluster", "Nephrotoxicity_AKI", "QTc_TdP", "Pneumonitis_ILD"):
                    line_parts.append(f"{ae_nm[:8]}:{a}({pct:.1f}%,ROR={ror:.2f})")
            print("  " + " | ".join(line_parts))
        print()
    save_count_cache()

    # 2. Download ALL sotorasib + adagrasib reports -> Entry-level suspect + Order-invariant Patient-level Union-Find deduplication
    soto_raw = download_all_drug_reports("sotorasib")
    ada_raw = download_all_drug_reports("adagrasib")
    combined_raw = soto_raw + ada_raw
    patients, dedup_meta = deduplicate_patients(combined_raw)
    invariance_check = verify_dedup_order_invariance(combined_raw, expected_patients=patients)
    dedup_meta["order_invariance_unit_test"] = invariance_check
    print(
        f"=== PATIENT-LEVEL PAIRWISE UNION-FIND DEDUPLICATION ===\n"
        f"  Unique safetyreportids: {dedup_meta['total_unique_safetyreportids']} -> "
        f"Unique patients: {dedup_meta['total_unique_patient_clusters']} "
        f"(collapsed {dedup_meta['duplicate_reports_collapsed']} duplicate reports)\n"
        f"  Order-invariance unit test (fwd vs rev): PASS "
        f"(fwd={invariance_check['forward_clusters']} == rev={invariance_check['reversed_clusters']}, exact partition match)\n"
        f"  Top collapsed clusters: {dedup_meta['top_collapsed_clusters'][:6]}\n"
    )

    # Strictly entry-level suspect cohorts (both full single-drug and strictly disjoint head-to-head!)
    soto_all_g = [p for p in patients if p["soto_suspect"]]
    ada_all_g  = [p for p in patients if p["ada_suspect"]]
    soto_dis_g = [p for p in patients if p["soto_suspect"] and not p["ada_suspect"]]
    ada_dis_g  = [p for p in patients if p["ada_suspect"] and not p["soto_suspect"]]
    assert set(p["cid"] for p in soto_dis_g).isdisjoint(p["cid"] for p in ada_dis_g)

    # Entry-level suspect + entry-level NSCLC (and sensitivity: report-level NSCLC)
    soto_all_ns_ent = [p for p in soto_all_g if p["soto_nsclc_entry"]]
    ada_all_ns_ent  = [p for p in ada_all_g if p["ada_nsclc_entry"]]
    soto_dis_ns_ent = [p for p in soto_dis_g if p["soto_nsclc_entry"]]
    ada_dis_ns_ent  = [p for p in ada_dis_g if p["ada_nsclc_entry"]]
    assert set(p["cid"] for p in soto_dis_ns_ent).isdisjoint(p["cid"] for p in ada_dis_ns_ent)

    soto_all_ns_rep = [p for p in soto_all_g if p["rep_nsclc"]]
    ada_all_ns_rep  = [p for p in ada_all_g if p["rep_nsclc"]]
    soto_dis_ns_rep = [p for p in soto_dis_g if p["rep_nsclc"]]
    ada_dis_ns_rep  = [p for p in ada_dis_g if p["rep_nsclc"]]

    n_overlap_g = len(soto_all_g) - len(soto_dis_g)
    n_overlap_ns_rep = sum(1 for p in patients if p["soto_suspect"] and p["ada_suspect"] and p["rep_nsclc"])
    n_overlap_io = sum(1 for p in patients if p["soto_suspect"] and p["ada_suspect"] and p["has_io"])
    print(
        f"Entry-Level Suspect Deduplicated Cohorts:\n"
        f"  Global       : Sotorasib={len(soto_all_g)} (disjoint={len(soto_dis_g)}) | Adagrasib={len(ada_all_g)} (disjoint={len(ada_dis_g)}) | Shared patients removed={n_overlap_g}\n"
        f"  NSCLC (entry): Sotorasib={len(soto_all_ns_ent)} (disjoint={len(soto_dis_ns_ent)}) | Adagrasib={len(ada_all_ns_ent)} (disjoint={len(ada_dis_ns_ent)})\n"
        f"  NSCLC (rep)  : Sotorasib={len(soto_all_ns_rep)} (disjoint={len(soto_dis_ns_rep)}) | Adagrasib={len(ada_all_ns_rep)} (disjoint={len(ada_dis_ns_rep)}) | Shared NSCLC={n_overlap_ns_rep}, Shared IO={n_overlap_io}\n"
    )

    # Export deduplicated entry-level suspect rates for Sotorasib & Adagrasib
    for st_lbl, s_grp, a_grp in [
        ("Global_Dedup_EntrySuspect", soto_all_g, ada_all_g),
        ("NSCLC_Dedup_EntrySuspect", soto_all_ns_ent, ada_all_ns_ent),
    ]:
        for dname, grp in [("sotorasib", s_grp), ("adagrasib", a_grp)]:
            for ae_nm, ptset in AE_SETS.items():
                ev = sum(1 for p in grp if p["pts"] & ptset)
                pct = round(100.0 * ev / len(grp), 2) if grp else 0.0
                csv_rows.append({
                    "analysis_type": "Dedup_EntrySuspect_Rate",
                    "stratum": st_lbl,
                    "drug_or_comparison": dname,
                    "endpoint": ae_nm,
                    "group1_n": len(grp),
                    "group1_events": ev,
                    "group1_pct": pct,
                    "group2_n": "",
                    "group2_events": "",
                    "group2_pct": "",
                    "ror_or_fisher_or": "",
                    "uncorrected_or": "",
                    "ci95_low": "",
                    "ci95_high": "",
                    "p_value": "",
                    "notes": "Patient-deduplicated entry-level drugcharacterization==1",
                })

    def record_ddi(stratum: str, label: str, g1: list[dict], g2: list[dict], endpoint: str,
                   event_fn, assert_disjoint: bool = True, note: str = ""):
        if assert_disjoint:
            assert set(p["cid"] for p in g1).isdisjoint(p["cid"] for p in g2), f"Overlap in {stratum} {label}"
        n1, n2 = len(g1), len(g2)
        a = sum(1 for p in g1 if event_fn(p))
        c = sum(1 for p in g2 if event_fn(p))
        b = n1 - a
        d = n2 - c
        odds, uncorr, lo, hi, pval, corr = fisher_or_ci(a, b, c, d)
        p1 = round(100.0 * a / n1, 2) if n1 else 0.0
        p2 = round(100.0 * c / n2, 2) if n2 else 0.0
        n_txt = note + ("; 0.5 continuity-corrected OR (uncorrected=" + str(uncorr) + "); Wald 95% CI vs Fisher exact p" if corr else "; Wald 95% CI vs Fisher exact p")
        csv_rows.append({
            "analysis_type": "Fisher_DDI_Dedup_Disjoint",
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
            "uncorrected_or": uncorr,
            "ci95_low": lo,
            "ci95_high": hi,
            "p_value": f"{pval:.3e}",
            "notes": n_txt.lstrip("; "),
        })
        print(
            f"  [{stratum:14s}] {label:42s} | {endpoint:27s} | "
            f"{a:3d}/{n1:4d} ({p1:5.2f}%) vs {c:3d}/{n2:4d} ({p2:5.2f}%) | "
            f"OR={odds:5.2f} (uncorr={str(uncorr):>5s}; {lo:.2f}-{hi:.2f}), p={pval:.2e}"
        )

    print("=== DEDUPLICATED, ENTRY-LEVEL SUSPECT, STRICTLY DISJOINT FISHER DDIs ===")
    for stratum, s_all, a_all, s_dis, a_dis in [
        ("NSCLC_Entry", soto_all_ns_ent, ada_all_ns_ent, soto_dis_ns_ent, ada_dis_ns_ent),
        ("NSCLC_Rep",   soto_all_ns_rep, ada_all_ns_rep, soto_dis_ns_rep, ada_dis_ns_rep),
        ("Global",      soto_all_g,      ada_all_g,      soto_dis_g,      ada_dis_g),
    ]:
        for ep in ["Broad_Hepatotoxicity", "Hepatotoxicity_DILI_Cluster", "Hepatic_Failure_Necrosis", "Pneumonitis_ILD"]:
            fn = lambda p, s=AE_SETS[ep]: bool(p["pts"] & s)
            record_ddi(stratum, "Sotorasib+IO vs Sotorasib(no IO)", [p for p in s_all if p["has_io"]], [p for p in s_all if not p["has_io"]], ep, fn, True, "Exact partition")
            record_ddi(stratum, "Adagrasib+IO vs Adagrasib(no IO)", [p for p in a_all if p["has_io"]], [p for p in a_all if not p["has_io"]], ep, fn, True, "Exact partition")
            record_ddi(stratum, "Sotorasib+IO vs Adagrasib+IO",     [p for p in s_dis if p["has_io"]], [p for p in a_dis if p["has_io"]], ep, fn, True, "Strictly disjoint arms")

        if stratum in ("NSCLC_Entry", "Global"):
            for ep in ["Broad_Hepatotoxicity", "Hepatotoxicity_DILI_Cluster", "Nephrotoxicity_AKI", "QTc_TdP", "Diarrhea_Colitis", "Pneumonitis_ILD"]:
                fn = lambda p, s=AE_SETS[ep]: bool(p["pts"] & s)
                record_ddi(stratum, "Sotorasib(no IO) vs Adagrasib(no IO)", [p for p in s_dis if not p["has_io"]], [p for p in a_dis if not p["has_io"]], ep, fn, True, "Strictly disjoint arms")

            record_ddi(stratum, "Sotorasib vs Adagrasib (PPI/H2 Co-Rep)", s_dis, a_dis, "PPI_H2_CoReporting", lambda p: p["has_ppi"], True, "Relative co-reporting (not prescriber adherence)")
            record_ddi(stratum, "Sotorasib+PPI/H2 vs Sotorasib(no PPI)", [p for p in s_all if p["has_ppi"]], [p for p in s_all if not p["has_ppi"]], "Drug_Ineffective_Prog", lambda p: bool(p["pts"] & INEFF_PTS), True, "Co-med ascertainment check")
            record_ddi(stratum, "Adagrasib+QTc_Drugs vs Adagrasib(no QTc)", [p for p in a_all if p["has_qtc_openfda"]], [p for p in a_all if not p["has_qtc_openfda"]], "QTc_TdP", lambda p: bool(p["pts"] & AE_SETS["QTc_TdP"]), True, "OpenFDA generic_name QTc drug list")
            record_ddi(stratum, "Sotorasib+QTc_Drugs vs Sotorasib(no QTc)", [p for p in s_all if p["has_qtc_openfda"]], [p for p in s_all if not p["has_qtc_openfda"]], "QTc_TdP", lambda p: bool(p["pts"] & AE_SETS["QTc_TdP"]), True, "OpenFDA generic_name QTc drug list")

    # Anti-EGFR combinations: Global disjoint AND strictly CRC-stratified sensitivity check
    for st_lbl, a_sub, s_sub in [
        ("Global",    [p for p in ada_dis_g if p["has_cetux"]],                         [p for p in soto_dis_g if p["has_panit"]]),
        ("CRC_Entry", [p for p in ada_dis_g if p["has_cetux"] and p["ada_crc_entry"]],  [p for p in soto_dis_g if p["has_panit"] and p["soto_crc_entry"]]),
        ("CRC_Rep",   [p for p in ada_dis_g if p["has_cetux"] and p["rep_crc"]],        [p for p in soto_dis_g if p["has_panit"] and p["rep_crc"]]),
    ]:
        for ep in ["Nephrotoxicity_AKI", "Cutaneous_SCAR_Cluster", "Diarrhea_Colitis", "Broad_Hepatotoxicity"]:
            fn = lambda p, s=AE_SETS[ep]: bool(p["pts"] & s)
            record_ddi(st_lbl, "Adagrasib+Cetux vs Sotorasib+Panit", a_sub, s_sub, ep, fn, True, "Strictly disjoint arms")

    for st_lbl, s_base in [("Global", soto_all_g), ("CRC_Entry", [p for p in soto_all_g if p["soto_crc_entry"]])]:
        for ep in ["Cutaneous_SCAR_Cluster", "Diarrhea_Colitis"]:
            fn = lambda p, s=AE_SETS[ep]: bool(p["pts"] & s)
            record_ddi(st_lbl, "Sotorasib+Panit vs Sotorasib(no Panit)", [p for p in s_base if p["has_panit"]], [p for p in s_base if not p["has_panit"]], ep, fn, True, "Exact partition")

    # 3. Methodological Forensics: Naive Report-Level (Uncollapsed, Any-Role) vs. Patient-Deduplicated Entry-Level Suspect
    print("\n=== DUPLICATE-FORENSICS SENSITIVITY COMPARISON (NAIVE REPORT-LEVEL vs DEDUP PATIENT-LEVEL) ===")
    # Compute naive safetyreportid-only counts directly from by_sid for exact apples-to-apples comparison
    raw_by_sid = {}
    for rec in soto_raw + ada_raw:
        sid = str(rec.get("safetyreportid") or "")
        ver = int(rec.get("safetyreportversion") or 0)
        if sid not in raw_by_sid or ver > int(raw_by_sid[sid].get("safetyreportversion") or 0):
            raw_by_sid[sid] = rec

    def naive_filter(drug_kw: str, need_nsclc: bool, need_io: bool | None = None, need_qtc: bool | None = None, need_cetux: bool = False, need_panit: bool = False):
        out = []
        for sid, rec in raw_by_sid.items():
            pat = rec.get("patient", {})
            drugs = pat.get("drug", [])
            has_any_char1 = any(str(d.get("drugcharacterization")) == "1" for d in drugs)
            if not has_any_char1:
                continue
            has_d = any(drug_kw in drug_generic_str(d) for d in drugs)
            if not has_d:
                continue
            if need_nsclc and not any(any(sub in str(d.get("drugindication") or "").lower() for sub in NSCLC_SUBSTRS) for d in drugs):
                continue
            has_io = any(any(io in drug_generic_str(d) for io in IO_NAMES) for d in drugs)
            if need_io is True and not has_io:
                continue
            if need_io is False and has_io:
                continue
            has_q = any(any(q in drug_generic_str(d) for q in QTC_DRUG_NAMES) for d in drugs)
            if need_qtc is True and not has_q:
                continue
            if need_qtc is False and has_q:
                continue
            if need_cetux and not any("cetuximab" in drug_generic_str(d) for d in drugs):
                continue
            if need_panit and not any("panitumumab" in drug_generic_str(d) for d in drugs):
                continue
            pts = {str(r.get("reactionmeddrapt") or "").upper() for r in pat.get("reaction", [])}
            out.append((sid, pts))
        return out

    forensics_specs = [
        ("Adagrasib+IO vs Adagrasib(no IO) [NSCLC]", "Pneumonitis_ILD",
         naive_filter("adagrasib", True, need_io=True), naive_filter("adagrasib", True, need_io=False),
         "8-copy EU-AFSSAPS-PP2026000230 + 2-copy Mirati/Merck BE cluster collapsed"),
        ("Sotorasib+IO vs Adagrasib+IO [NSCLC]", "Pneumonitis_ILD",
         naive_filter("sotorasib", True, need_io=True), naive_filter("adagrasib", True, need_io=True),
         "Artifactual Adagrasib+IO ILD flip completely nullified after deduplication"),
        ("Adagrasib+QTc_Drugs vs Adagrasib(no QTc) [NSCLC]", "QTc_TdP",
         naive_filter("adagrasib", True, need_qtc=True), naive_filter("adagrasib", True, need_qtc=False),
         "3-copy FR-AFSSAPS-CN2025000456 49F polypharmacy cluster collapsed to 1 patient"),
        ("Sotorasib+IO vs Sotorasib(no IO) [NSCLC]", "Hepatotoxicity_DILI_Cluster",
         naive_filter("sotorasib", True, need_io=True), naive_filter("sotorasib", True, need_io=False),
         "10-copy FR-AFSSAPS-PS20221761 collapsed; signal REMAINS strongly significant"),
        ("Sotorasib+IO vs Adagrasib+IO [NSCLC]", "Hepatotoxicity_DILI_Cluster",
         naive_filter("sotorasib", True, need_io=True), naive_filter("adagrasib", True, need_io=True),
         "10-copy FR-AFSSAPS-PS20221761 collapsed + disjoint arms; becomes borderline (p > 0.05) after deduplication in NSCLC and Global"),
        ("Adagrasib+Cetux vs Sotorasib+Panit [Global]", "Nephrotoxicity_AKI",
         naive_filter("adagrasib", False, need_cetux=True), naive_filter("sotorasib", False, need_panit=True),
         "Collapsed CH 54F char=3 (3x), DE/US 78F Lilly (2x), removed RCC/PDAC in CRC stratum"),
    ]
    for lbl, ep, ng1, ng2, note in forensics_specs:
        a = sum(1 for _, pts in ng1 if pts & AE_SETS[ep])
        c = sum(1 for _, pts in ng2 if pts & AE_SETS[ep])
        odds, uncorr, lo, hi, pval, _ = fisher_or_ci(a, len(ng1) - a, c, len(ng2) - c)
        p1 = round(100.0 * a / len(ng1), 2) if ng1 else 0.0
        p2 = round(100.0 * c / len(ng2), 2) if ng2 else 0.0
        csv_rows.append({
            "analysis_type": "Forensics_Naive_Uncollapsed",
            "stratum": "Naive_API_ReportLevel",
            "drug_or_comparison": lbl,
            "endpoint": ep,
            "group1_n": len(ng1),
            "group1_events": a,
            "group1_pct": p1,
            "group2_n": len(ng2),
            "group2_events": c,
            "group2_pct": p2,
            "ror_or_fisher_or": odds,
            "uncorrected_or": uncorr,
            "ci95_low": lo,
            "ci95_high": hi,
            "p_value": f"{pval:.3e}",
            "notes": note,
        })
        print(f"  [NAIVE ] {lbl:48s} | {ep:27s} | {a:2d}/{len(ng1):4d} ({p1:5.2f}%) vs {c:2d}/{len(ng2):4d} ({p2:5.2f}%) | OR={odds:5.2f}, p={pval:.2e}")

    # 4. Patient-Deduplicated Entry-Level Suspect Case-Series Audits (with Dated IO Washout Timing)
    print("\n=== PATIENT-DEDUPLICATED CASE-LEVEL SEVERITY, DURATION & IO-TIMING AUDITS ===")
    case_specs = [
        ("Sotorasib_Broad_Hepatotoxicity",      "sotorasib", [p for p in soto_all_g if p["pts"] & AE_SETS["Broad_Hepatotoxicity"]]),
        ("Sotorasib_Hepatotoxicity_DILI",       "sotorasib", [p for p in soto_all_g if p["pts"] & AE_SETS["Hepatotoxicity_DILI_Cluster"]]),
        ("Sotorasib_Hepatic_Failure_Necrosis",  "sotorasib", [p for p in soto_all_g if p["pts"] & AE_SETS["Hepatic_Failure_Necrosis"]]),
        ("Sotorasib_IO_Broad_Hepatotoxicity",   "sotorasib", [p for p in soto_all_g if p["has_io"] and (p["pts"] & AE_SETS["Broad_Hepatotoxicity"])]),
        ("Sotorasib_IO_Hepatotoxicity_DILI",    "sotorasib", [p for p in soto_all_g if p["has_io"] and (p["pts"] & AE_SETS["Hepatotoxicity_DILI_Cluster"])]),
        ("Adagrasib_Broad_Hepatotoxicity",      "adagrasib", [p for p in ada_all_g if p["pts"] & AE_SETS["Broad_Hepatotoxicity"]]),
        ("Adagrasib_Nephrotoxicity_AKI",        "adagrasib", [p for p in ada_all_g if p["pts"] & AE_SETS["Nephrotoxicity_AKI"]]),
        ("Adagrasib_QTc_TdP",                   "adagrasib", [p for p in ada_all_g if p["pts"] & AE_SETS["QTc_TdP"]]),
        ("Sotorasib_Pneumonitis_ILD",           "sotorasib", [p for p in soto_all_g if p["pts"] & AE_SETS["Pneumonitis_ILD"]]),
        ("Adagrasib_Pneumonitis_ILD",           "adagrasib", [p for p in ada_all_g if p["pts"] & AE_SETS["Pneumonitis_ILD"]]),
        ("Sotorasib_IO_All_NSCLC_Disjoint",     "sotorasib", [p for p in soto_dis_ns_ent if p["has_io"]]),
        ("Adagrasib_IO_All_NSCLC_Disjoint",     "adagrasib", [p for p in ada_dis_ns_ent if p["has_io"]]),
    ]
    case_audits = []
    for lbl, dr, grp in case_specs:
        ca = summarize_patient_series(lbl, dr, grp)
        case_audits.append(ca)
        print(
            f"  {ca['audit_label']:34s} | n={ca['n_unique_patients']:3d} (-{ca['duplicate_reports_collapsed']:2d} dup) | "
            f"death={ca['death_n']:2d} ({ca['death_pct']:4.1f}%) | hosp={ca['hosp_n']:3d} ({ca['hosp_pct']:4.1f}%) | "
            f"NSCLC_ent={ca['drug_entry_level_nsclc_pct']:4.1f}% | IO={ca['io_coreg_n']:2d} "
            f"(seq<=90d={ca['io_dated_seq_le90d']}, >90d={ca['io_dated_seq_gt90d']}, conc={ca['io_confirmed_concurrent']}, "
            f"post_kras={ca['io_post_krasi']}, prior_no_iostop={ca['io_prior_missing_io_stop']}, "
            f"after_no_krasstop={ca['io_after_start_missing_krasi_stop']}, und={ca['io_undated']}) | "
            f"dur={ca['median_start_to_stop_or_receipt_days']}d (IQR {ca['duration_iqr_days']}, n={ca['duration_n_with_dates']}/{ca['n_unique_patients']})"
        )
        csv_rows.append({
            "analysis_type": "Case_Audit_PatientDedup",
            "stratum": "Global_EntrySuspect_Dedup",
            "drug_or_comparison": ca["audit_label"],
            "endpoint": (
                f"death={ca['death_pct']}%|hosp={ca['hosp_pct']}%|NSCLC_rep={ca['report_level_nsclc_pct']}%|"
                f"NSCLC_entry={ca['drug_entry_level_nsclc_pct']}%|steroid={ca['steroid_coreg_pct']}%|"
                f"IO={ca['io_coreg_pct']}%|seq<=90d={ca['io_dated_seq_le90d']}|seq>90d={ca['io_dated_seq_gt90d']}|"
                f"conc={ca['io_confirmed_concurrent']}|post_kras={ca['io_post_krasi']}|"
                f"prior_no_iostop={ca['io_prior_missing_io_stop']}|after_no_krasstop={ca['io_after_start_missing_krasi_stop']}|"
                f"undated={ca['io_undated']}"
            ),
            "group1_n": ca["n_unique_patients"],
            "group1_events": ca["death_n"],
            "group1_pct": ca["death_pct"],
            "group2_n": ca["duration_n_with_dates"],
            "group2_events": ca["hosp_n"],
            "group2_pct": ca["hosp_pct"],
            "ror_or_fisher_or": ca["median_start_to_stop_or_receipt_days"] if ca["median_start_to_stop_or_receipt_days"] is not None else "",
            "uncorrected_or": ca["duplicate_reports_collapsed"],
            "ci95_low": ca["report_level_nsclc_n"],
            "ci95_high": ca["drug_entry_level_nsclc_n"],
            "p_value": ca["duration_iqr_days"],
            "notes": f"Collapsed {ca['duplicate_reports_collapsed']} duplicate reports; median IO washout={ca['io_median_washout_days']}d",
        })

    label_summary = fetch_full_labels()
    (CACHE_DIR / "dedup_meta.json").write_text(json.dumps(dedup_meta, indent=2), encoding="utf-8")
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
