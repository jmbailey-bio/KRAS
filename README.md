# KRAS Verified AI Target-Triage: Mutation-Stratified Genomics, FAERS Duplicate Forensics & In-Silico Pan-KRAS PROTAC Blueprints

Not yet passed internal AI review.

**Author:** Jacob M. Bailey, Independent Researcher ([ORCID 0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772)) | **Zenodo DOI:** [10.5281/zenodo.24914126](https://doi.org/10.5281/zenodo.24914126)  
**Target:** `KRAS` (`ENSG00000133703`, UniProt `P01116`, GTPase KRas)  
**Preprint PDF:** [KRAS_Verified_AI_Target_Triage_Preprint.pdf](KRAS_Verified_AI_Target_Triage_Preprint.pdf) | **Manuscript:** [KRAS_Verified_AI_Target_Triage_Preprint.md](KRAS_Verified_AI_Target_Triage_Preprint.md)

---

## Executive Highlights

1. **Somatic `KRAS`-Stratified Broad DepMap Co-Dependencies (`N = 1,207` Unique Lines; `depmap_kras_codependencies.csv`):**
   * Excludes engineered `A549_CRAF_KD` and stratifies strictly by DepMap 24Q4 somatic `KRAS` hotspot mutation status (`n = 35` `KRAS`-mutant NSCLC vs. `n = 34` `KRAS`-mutant CRC; `44/46` pure PDAC excluding 2 adenosquamous lines).
   * Deconfounding `KRAS`-WT RTK-driven lines sharpens `KRAS`-mutant CRC enrichment for `RAF1` (`38.2%` vs. `11.4%`, CRC `r = +0.672` vs. `BRAF r = −0.295`), `SHOC2` (`32.4%` vs. `11.4%`, `r = +0.629`), `YAP1` (`67.6%` vs. `22.9%`, `r = +0.403`), `EGFR` (`29.4%` vs. `2.9%`), and `ERBB2` (`35.3%` vs. `8.6%`), versus NSCLC `CDK4` (`74.3%` vs. `61.8%`) and pan-epithelial `BCL2L1` (`94.3%` / `100.0%`; `86.5%` pan-cancer, noting platelet-sparing degrader rationale).
2. **Four-Cohort Human Pharmacologic KRASi RNA-Seq Proxy Audit (`83` Unique Analyzed Profiles Within `165` Loaded; `geo_kras_audit_results.csv`):**
   * Benchmarks `CellGemma` (`e4b-MLX-8bit`) across `GSE345564`, `GSE225059`, `GSE301148`, and `GSE315010` (`258/561` per-contrast 33-gene BH-FDR and `253/561` global 561-test BH-FDR `q < 0.05`; zero empirical KRAS-PROTAC or KRAS-KO cohorts included).
   * Completely inverts CellGemma's `KRAS_PROTAC` G2/M surge (all four headline cell-cycle transcripts `CCNB1`/`DLGAP5`/`TYMS`/`ZWINT` decrease significantly in `7/17` contrasts under per-contrast BH-FDR and `6/17` under global 561-test BH-FDR, of which one is palbociclib monotherapy), reconciles 7-day `H2122` sotorasib `KRAS −0.51*` (`q = 0.0221`) against `+0.37*` to `+0.78**` bulk `KRAS` mRNA elevation across RAS(ON)/adagrasib/MRTX1133 regimens, and shows pan-RAS(ON) `RMC-6236` beating G12C-only `RMC-6291` and sotorasib in `KEAP1`/`STK11`-mutant `NCI-H2122`.
3. **OpenFDA FAERS Cross-Manufacturer Duplicate Forensics & Verbatim 2026 FDA Labeling (`faers_kras_results.csv`):**
   * Downloads 100% of raw sotorasib (`3,470`) and adagrasib (`1,134`) reports (`4,586` unique `safetyreportid`s → `4,412` unique patients; `174` cross-manufacturer duplicates collapsed via strictly order-invariant pairwise Union-Find, verified by inline forward-vs-reversed invariance unit test) with strict entry-level suspect filtering (`drugcharacterization == "1"`) and disjoint head-to-head arms.
   * **Duplicate Forensics Proof:** Collapsing an 8-copy EU cluster (`EU-AFSSAPS-PP2026000230`) + 2-copy Mirati/Merck cluster completely **nullifies** the naive `Adagrasib + IO` Pneumonitis/ILD flip (`10/60 → 2/34 [5.88%]`, within-adagrasib `p = 0.0950`; disjoint vs. `Sotorasib + IO` `4.94%` vs. `6.45%`, `p = 0.668`), and collapsing a 3-copy French polypharmacy cluster **nullifies** `Adagrasib + QTc_Drugs` (`3/40 → 1/34`, `p = 0.426`).
   * **Surviving Signals & 2026 Labels:** **`Sotorasib + IO` `Hepatotoxicity / DILI Cluster`** survives strongly (`11.90%` [10/84] vs. `1.78%` [31/1,739] without IO, OR `7.45`, `p = 8.77e−06`; disjoint vs. `Adagrasib + IO` `12.35%` [10/81] vs. `0.00%` [0/31], `0.5`-corrected OR `9.25`, borderline `p = 0.0593`), alongside balanced `Adagrasib + IO` `Broad_Hepatotoxicity` (`14.71%` vs. `2.79%`, `p = 4.47e−03`), non-IO liver vs. AKI/QTc orthogonality (contextualized by `KRAZATI Sec 5.3` `37%` overall vs. `LUMAKRAS Sec 5.1` `27%`), relative PPI/H2 co-reporting reduction (`5.50%` vs. `11.50%`, `p = 3.94e−06`), and explicit recording of **FDA's September 1, 2026 withdrawal of `KRAZATI + cetuximab` in mCRC** (KRYSTAL-10 failure; historical CRC-entry AKI `12.50%` vs. `1.87%`, `p = 0.0425`).
4. **Experimental 1.01–2.19 Å 3D SASA, Partner Ablation & Standalone In-Silico RDKit PROTAC Triage (`kras_pdb_sasa_summary.csv`, `kras_pdb_lysines.csv`, `kras_protac_candidates.csv`):**
   * Quantifies Switch-II OFF contacts (`Pos68` `3.01–3.79 Å`, `H95` `2.82–3.55 Å`, `Pos96` `3.27–3.57 Å`), CypA burial (`48.0–48.5` percentage points of free SASA; `58.8–59.5%` of intact-complex buried surface), `ACBI4 (9RKC)` KRAS(ON)-designed ternary geometry, and `Elironrasib (9BFX)` (`K88 = 6.55 Å`) vs. `Daraxonrasib (9BGA)` (`7–8` CypA bystander lysines, `K88 = 21.0 Å`).
   * Standalone RDKit triage (`validate_kras_protacs_rdkit.py`, requiring zero `.cache/pdb/*.cif` files) delivers `BasN = 0` `BI-2493 N30` blueprints **`KRAS-PROTAC-3 (BI2493-VHL)`** (Avg. MW `990.23 Da`, cLogP `4.90`) and **`KRAS-PROTAC-4 (BI2493-CRBN)`** (MW `888.02 Da`, cLogP `2.77`), explicitly flagging the `Glu62` (`4.10 Å`) electrostatic affinity SAR check and `MRTX1133 C30` stereocenter.

---

## Reproducible Pipeline

```bash
python3 depmap_kras_analysis.py          # -> depmap_kras_codependencies.csv
python3 geo_kras_audit.py                # -> geo_kras_audit_results.csv
python3 faers_kras_analysis.py           # -> faers_kras_results.csv
python3 pdb_kras_structure_sasa.py       # -> kras_pdb_sasa_summary.csv, kras_pdb_lysines.csv
python3 validate_kras_protacs_rdkit.py   # -> kras_protac_candidates.csv, figures/Figure4_KRAS_PROTAC_2D_Structures.png (standalone; no .cache/pdb/*.cif required)
python3 make_kras_figures.py             # -> figures/Figure1..3.png (reads strictly from tracked CSVs)
python3 build_pdf.py                     # -> KRAS_Verified_AI_Target_Triage_Preprint.pdf
```

All scripts use relative `Path(__file__).resolve().parent` paths and `.cache/` for downloaded raw API/GEO/PDB files. Licensed under the [MIT License](LICENSE).
