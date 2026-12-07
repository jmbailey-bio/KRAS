# KRAS Verified AI Target-Triage: Multi-Modal Oncology Audit & 1.01–2.19 Å Pan-KRAS PROTAC Design

**Author:** Jacob M. Bailey, Independent Researcher ([ORCID 0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Target:** `KRAS` (`ENSG00000133703`, UniProt `P01116`, GTPase KRas)  
**Preprint PDF:** [KRAS_Verified_AI_Target_Triage_Preprint.pdf](KRAS_Verified_AI_Target_Triage_Preprint.pdf) | **Manuscript:** [KRAS_Verified_AI_Target_Triage_Preprint.md](KRAS_Verified_AI_Target_Triage_Preprint.md)

---

## Executive Highlights

1. **Lineage-Divergent Broad DepMap Co-Dependencies (`N = 1,208` Lines; `depmap_kras_codependencies.csv`):**
   * KRAS-dependent **CRC (`n = 54/63`, `85.7%`, median `−1.399`)** separates sharply from **NSCLC (`n = 60/98`, `61.2%`, median `−1.199`)** via strong CRC correlations with `RAF1` (`r = +0.672` vs. `BRAF r = −0.295`), `SHOC2` (`r = +0.629`), and `YAP1` (`63.0%` vs. `30.0%`, `r = +0.403`), plus >3-fold higher `EGFR` (`37.0%` vs. `8.3%`) and `ERBB2` (`37.0%` vs. `13.3%`) essentiality.
   * Both lineages converge on **`BCL2L1`** (`86.7%` NSCLC, `96.3%` CRC vs. `0.0%` `BCL2`) and **`PTPN11` (SHP2)** (`76.7%` NSCLC, `66.7%` CRC) as shared survival and signaling bottlenecks.
2. **Four-Cohort Human RNA-Seq Audit of CellGemma (`165` Profiles; `geo_kras_audit_results.csv`):**
   * Completely refutes CellGemma's `KRAS_PROTAC` G2/M surge (`+CCNB1/+DLGAP5/+TYMS/+ZWINT`): empirical KRAS blockade across `GSE345564`, `GSE225059`, `GSE301148`, and `GSE315010` collapses all four cell-cycle transcripts (`−0.96*` to `−2.69**`).
   * Refutes CellGemma's `−KRAS` collapse, confirming conserved ***de novo* `KRAS` mRNA rebound (`+0.37*` to `+0.78**`)** across NSCLC, CRC, and PDAC alongside adaptive `ERBB3` (`+0.55*` to `+0.97***`), `ERBB2` (`+0.30*` to `+0.41**`), `IGF1R` (`+0.34*` to `+0.40*`), and `SOS1` (`+0.28*` to `+0.53*`) induction.
3. **Strictly NSCLC-Stratified OpenFDA FAERS (`N = 186,636`; Global `N = 21,054,159`; `faers_kras_results.csv`):**
   * **Asymmetric IO DDI:** `Sotorasib + IO` drives **Severe Liver Failure / DILI** (`15.15%` [20/132] vs. `0.00%` [0/60] for `Adagrasib + IO`, Fisher OR `22.05`, `p = 5.34e−04`; OR `10.17` vs. `Sotorasib [no IO]`, `p = 1.60e−11`), whereas `Adagrasib + IO` reverses the signal toward **Pneumonitis / ILD** (`16.67%` [10/60] vs. `1.23%` [7/570] without IO, OR `16.09`, `p = 3.40e−07`; head-to-head `Sotorasib + IO` `5.30%` vs. `Adagrasib + IO` `16.67%`, OR `0.28`, `p = 0.0143`, `25.0%` global fatality).
   * **Orthogonal Non-IO Toxicities:** Adagrasib leads **Nephrotoxicity / AKI** (`11.27%` NSCLC, ROR `2.86`; `22.22%` [12/54] with cetuximab vs. `1.95%` [3/154] for sotorasib + panitumumab, OR `14.38`, `p = 8.11e−06`) and **QTc / TdP** (`1.75%`, ROR `4.73`; `7.50%` with QTc drugs, OR `5.90`, `p = 0.0274`); `5.96%` (`115/1,928`) of NSCLC sotorasib reports still co-report FDA Sec 7.1-avoided PPIs/H2RAs.
4. **1.01–2.19 Å 3D SASA, Partner Coordinate Ablation & `BasN = 0` Pan-KRAS PROTACs (`kras_pdb_sasa_summary.csv`, `kras_pdb_lysines.csv`, `kras_protac_candidates.csv`):**
   * 2026 co-crystals `9U8J` (`G12D/Y96D`) and `9U8T` (`G12D/R68M`) prove Switch-II contact expansion (`Y96D`: `3.29 → 3.57 Å`; `R68M`: `3.01 → 3.79 Å`), whereas ON-state daraxonrasib (`9BGA`/`9AX6`) bypasses `H95`/`Y96` via CypA clamping (`48.0–48.5%` burial ablated upon CypA removal).
   * Switch-II OFF warheads (`BI-2493 9IB5 N30`, `92.1%` SASA; `MRTX1133 7RPZ C30`, `88.0%`) position hyper-exposed `KRAS K88` (`102.5–138.0 Å²`) within `5.08–6.74 Å`—matching the experimental `9RKC` ACBI4–pVHL ternary crystal—whereas daraxonrasib `C39` faces `7–8` exposed CypA bystander lysines while pushing `KRAS K88` to `21.0 Å`.
   * N-acylation of `BI-2493 N30` yields two programmatically CCD-verified `BasN = 0` catalytic pan-KRAS PROTAC blueprints: **`KRAS-PROTAC-3 (BI2493-VHL)`** (MW `990.23 Da`, cLogP `4.90`) and **`KRAS-PROTAC-4 (BI2493-CRBN)`** (MW `888.02 Da`, cLogP `2.77`).

---

## Reproducible Pipeline

```bash
python3 depmap_kras_analysis.py          # -> depmap_kras_codependencies.csv
python3 geo_kras_audit.py                # -> geo_kras_audit_results.csv
python3 faers_kras_analysis.py           # -> faers_kras_results.csv
python3 pdb_kras_structure_sasa.py       # -> kras_pdb_sasa_summary.csv, kras_pdb_lysines.csv
python3 validate_kras_protacs_rdkit.py   # -> kras_protac_candidates.csv, figures/Figure4_KRAS_PROTAC_2D_Structures.png
python3 make_kras_figures.py             # -> figures/Figure1..3.png (reads strictly from tracked CSVs)
python3 build_pdf.py                     # -> KRAS_Verified_AI_Target_Triage_Preprint.pdf
```

All scripts use relative `Path(__file__).resolve().parent` paths and `.cache/` for downloaded raw API/GEO/PDB files. Licensed under the [MIT License](LICENSE).
