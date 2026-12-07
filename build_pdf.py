"""Compile KRAS_Verified_AI_Target_Triage_Preprint.md into a typeset 300-DPI preprint PDF."""

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "KRAS_Verified_AI_Target_Triage_Preprint.md"
PDF_PATH = BASE_DIR / "KRAS_Verified_AI_Target_Triage_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/Figure1_KRAS_DepMap_and_GEO_Audit.png": (
        "Figure 1. Somatic KRAS-Mutant Broad DepMap Co-Dependencies and Four-Cohort Human KRASi RNA-Seq Proxy Audit. "
        "(A) Broad DepMap CRISPR Chronos essentiality rates (geneEffect < −0.5) stratified strictly by DepMap 24Q4 somatic "
        "KRAS hotspot mutation status (excluding engineered A549_CRAF_KD; N = 1,207 unique lines) contrasting KRAS-mutant "
        "NSCLC (n = 35) vs. KRAS-mutant CRC (n = 34), highlighting sharpened CRC enrichment for RAF1 (38.2% vs. 11.4%, "
        "CRC r = +0.672 vs. BRAF r = −0.295), SHOC2 (32.4% vs. 11.4%, r = +0.629), YAP1 (67.6% vs. 22.9%, r = +0.403), "
        "EGFR (29.4% vs. 2.9%), and ERBB2 (35.3% vs. 8.6%) versus NSCLC CDK4 (74.3% vs. 61.8%) and pan-epithelial BCL2L1 "
        "(94.3% / 100.0%; 86.5% pan-cancer). (B) Empirical log₂FC heatmap across 83 unique analyzed bulk RNA-seq profiles "
        "(within 165 loaded across GSE345564, GSE225059, GSE301148, and GSE315010; zero empirical KRAS-PROTAC cohorts) "
        "spanning 9 focal KRASi contrasts including H2122 RMC&#8209;6291 vs. RMC&#8209;6236 and AsPC-1 MRTX+Palbo, inverting "
        "CellGemma's KRAS_PROTAC mitotic surge while reconciling H2122 sotorasib KRAS decline (−0.51*) vs. +0.37* to +0.78** elevation."
    ),
    "figures/Figure2_KRAS_Stratified_FAERS_Forest_Plot.png": (
        "Figure 2. OpenFDA FAERS API Report-Level Comparators, Patient-Deduplicated Entry-Suspect DDIs, and Cross-Manufacturer Duplicate Forensics. "
        "(A) NSCLC-stratified API report-level ROR (95% CI, log scale; N = 186,636; OpenFDA flattened array) across six NSCLC therapies "
        "showing hepatic (sotorasib Broad Hepatotoxicity 16.70%, ROR 3.99) vs. renal/QTc (adagrasib AKI 11.27%, ROR 2.86; QTc/TdP 1.75%, ROR 4.73) "
        "divergence, with inward truncation arrowheads on left CIs < 0.095. (B) Strictly order-invariant patient-deduplicated (pairwise Union-Find collapsing 174 cross-manufacturer "
        "duplicates across 4,586 reports into 4,412 unique patients), entry-level suspect (drugcharacterization == 1), disjoint Fisher exact DDIs confirming surviving "
        "Sotorasib + IO Hepatotoxicity / DILI Cluster (11.90% vs. 1.78%, OR 7.45, p = 8.8e−06; disjoint vs. Adagrasib + IO OR 9.25†, p = 0.059), "
        "balanced Adagrasib + IO Broad Hepatotoxicity (14.71% vs. 2.79%, p = 4.5e−03), non-IO liver vs. AKI/QTc orthogonality, relative PPI/H2 "
        "co-reporting reduction (5.50% vs. 11.50%), and CRC-entry anti-EGFR AKI (12.50% vs. 1.87%, p = 0.043), alongside the shaded bottom forensics "
        "band documenting complete nullification of naive Adagrasib + IO ILD (disjoint p = 0.668; within-adagrasib p = 0.095) and Adagrasib + QTc (p = 0.426) duplicate artifacts."
    ),
    "figures/Figure3_KRAS_3D_SwitchII_and_Degrader_Map.png": (
        "Figure 3. Experimental 1.01–2.19 Å KRAS vs. CypA Surface Lysine Accessibility Map and In-Silico RDKit Physicochemical Space. "
        "(A) 160-point Shrake–Rupley side-chain SASA vs. exit-atom distance to lysine NZ amines (≤ 30&nbsp;Å cutoff; loaded from tracked "
        "kras_pdb_lysines.csv) contrasting Switch-II OFF anchors (9IB5 BI-2493 N30 92.1% SASA, 7RPZ MRTX1133 C30 88.0%, 6UT0 Adagrasib C37 88.8%), "
        "the cooperative KRAS(ON)-designed VHL ternary benchmark 9RKC ACBI4 (KRAS K88 at 5.57&nbsp;Å), and the covalent ON-state counter-example "
        "9BFX Elironrasib (C18 89.6% SASA; K88 at 6.55&nbsp;Å) against ON-state Daraxonrasib 9BGA C39 (7–8 exposed CypA bystander lysines led by "
        "CypA K118/K125 while KRAS K88 retreats to 21.04&nbsp;Å). (B) In-silico RDKit TPSA vs. Crippen cLogP colored by aliphatic basic-amine filter "
        "(BasN), highlighting BasN = 0 BI-2493 N30 blueprints KRAS-PROTAC-4 (CRBN; Avg. MW 888 Da, cLogP 2.77) and KRAS-PROTAC-3 (VHL; MW 990 Da, "
        "cLogP 4.90) alongside the Glu62 (4.10&nbsp;Å) affinity trade-off versus BasN = 2 MRTX1133 blueprints."
    ),
    "figures/Figure4_KRAS_PROTAC_2D_Structures.png": (
        "Figure 4. Standalone RDKit-Validated 2D Chemical Structures of Switch-II KRAS Warheads and Six In-Silico CCD-Anchored PROTAC Blueprints. "
        "(A) Top row depicts clinical/preclinical Switch-II reference warheads verified against RCSB CCD graphs: sotorasib (6OIM MOV), "
        "adagrasib (6UT0 M1X), discontinued MRTX1133 (7RPZ 6IC; NCT05737706), and BI-2493 (9IB5 VU6). (B) Bottom three rows show tightly scaled "
        "Series 1 G12D reversible blueprints at 6IC C30 (KRAS-PROTAC-1/2; unspecified C30 stereocenter), Series 2 pan-KRAS N-acylated BasN = 0 "
        "blueprints at VU6 N30 (KRAS-PROTAC-3/4; Glu62 4.10&nbsp;Å SAR check), and Series 3 covalent G12C controls at M1X C37 and MOV C11."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="max-height:{max_h_in}in;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>Figure1_KRAS_DepMap_and_GEO_Audit\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure1_KRAS_DepMap_and_GEO_Audit.png", 3.80),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_KRAS_Stratified_FAERS_Forest_Plot\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_KRAS_Stratified_FAERS_Forest_Plot.png", 3.70),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>Figure3_KRAS_3D_SwitchII_and_Degrader_Map\.png</a>, and <strong>Figure 4</strong>, <a[^>]*>Figure4_KRAS_PROTAC_2D_Structures\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure3_KRAS_3D_SwitchII_and_Degrader_Map.png", 3.65),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    marker = "<h3>4.3 Limitations"
    assert marker in html, "Missing Section 4.3 marker for Figure 4 placement"
    fig4_html = make_figure_html("figures/Figure4_KRAS_PROTAC_2D_Structures.png", 5.65)
    html = html.replace(marker, fig4_html + "\n" + marker, 1)
    return html


def postprocess_html(html: str) -> str:
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    # NO forced page-break-before on Table 3 (eliminates interior whitespace void!)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>(API report-level|Strict)", r'<p class="table-footnote"><em>\1', html)
    # Left-align Data & Code Availability paragraph and tag References <ol> specifically
    html = re.sub(
        r"(<h3>Data &amp; Code Availability</h3>\s*)<p>",
        r'\1<p class="left-block">',
        html,
    )
    html = re.sub(
        r"(<h2>6\. References</h2>\s*)<ol>",
        r'\1<ol class="refs-list">',
        html,
    )

    idx = [0]
    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'
    html = re.sub(r"<table>", repl_tbl, html)

    # Prevent mid-CI wrapping inside Table 3
    def fix_tbl3(m):
        block = m.group(0)
        block = re.sub(r"\((\d+\.\d+–\d+\.\d+)\)", r'<span class="ci-nowrap">(\1)</span>', block)
        return block
    html = re.sub(r'<table class="tbl tbl-3">.*?</table>', fix_tbl3, html, flags=re.DOTALL)

    # Non-breaking space before Angstrom/hour units and non-breaking hyphen in RMC drug codes
    html = re.sub(r"(\d)\s+(Å²?)", r"\1&nbsp;\2", html)
    html = re.sub(r"(\d)\s+(h\b)", r"\1&nbsp;\2", html)
    html = re.sub(r"RMC-(\d{4})", r"RMC&#8209;\1", html)

    # Keep short <code> pills and PMID pills non-wrapping
    def wrap_short_code(m):
        inner = m.group(1)
        if inner.startswith("PMID: ") or (len(inner) <= 18 and " " not in inner.replace("\u00a0", "").replace("&nbsp;", "")):
            return f'<code class="nowrap">{inner}</code>'
        return f"<code>{inner}</code>"
    html = re.sub(r"<code>([^<]+)</code>", wrap_short_code, html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.56in 0.56in 0.62in 0.56in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 8.9pt;
  line-height: 1.40;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 13.0pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 8pt 0;
  padding-bottom: 6pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.7pt;
  color: #0f172a;
  margin: 10.5pt 0 5pt 0;
  padding-bottom: 2.5pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.35pt;
  color: #1e3a8a;
  margin: 8pt 0 3.5pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
h4 {
  font-size: 8.9pt;
  color: #0f172a;
  margin: 6.5pt 0 3pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 5.6pt 0; text-align: justify; hyphens: auto; }
p.meta-block, p.left-block { text-align: left; hyphens: none; line-height: 1.43; }
p.table-title { margin: 8pt 0 3pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; }
p.table-footnote { font-size: 7.25pt; line-height: 1.32; color: #334155; text-align: left; hyphens: none; margin: -5pt 0 8pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 8pt 0; }
ul, ol { margin: 3pt 0 6pt 0; padding-left: 16pt; }
li { margin-bottom: 2.8pt; text-align: left; hyphens: none; }
ol.refs-list li { margin-bottom: 1.5pt; font-size: 8.15pt; line-height: 1.31; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 7.25pt;
  background: #f1f5f9;
  padding: 0.4pt 1.8pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
}
code.nowrap {
  white-space: nowrap;
  overflow-wrap: normal;
}
span.ci-nowrap { white-space: nowrap; }
a { color: #1d4ed8; text-decoration: none; hyphens: none; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 4.5pt 0 9pt 0;
  font-size: 6.9pt;
  line-height: 1.25;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 3.1pt 3.3pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.9pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl th code { white-space: normal; }
table.tbl td {
  padding: 2.7pt 3.3pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: anywhere;
  word-break: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl td em { white-space: nowrap; }

/* Table 1: 5 columns */
table.tbl-1 th:nth-child(1) { width: 18.8%; }
table.tbl-1 th:nth-child(2) { width: 19.2%; }
table.tbl-1 th:nth-child(3) { width: 25.0%; }
table.tbl-1 th:nth-child(4) { width: 23.5%; }
table.tbl-1 th:nth-child(5) { width: 13.5%; }
table.tbl-1 td:nth-child(1) code { font-size: 6.1pt; white-space: nowrap; }

/* Table 2: 10 columns (Gene + 9 GEO arms including H2122 RMC-6291 and AsPC-1 MRTX+Palbo) */
table.tbl-2 { font-size: 5.95pt; }
table.tbl-2 th, table.tbl-2 td { padding: 2.3pt 2.2pt; }
table.tbl-2 code { font-size: 5.75pt; padding: 0.2pt 1.0pt; }
table.tbl-2 th:nth-child(1) { width: 15.4%; }
table.tbl-2 th:nth-child(n+2) { width: 9.4%; text-align: right; }
table.tbl-2 td:nth-child(n+2) { text-align: right; white-space: nowrap; }

/* Table 3: 7 columns (Stratum/Drug + 6 AE clusters) */
table.tbl-3 { font-size: 6.2pt; }
table.tbl-3 th:nth-child(1) { width: 14.8%; }
table.tbl-3 th:nth-child(n+2) { width: 14.2%; }

/* Table 4: 12 columns (Legible >= 6.6pt RDKit table; full SMILES moved cleanly to Table 5 Appendix) */
table.tbl-4 { font-size: 6.55pt; line-height: 1.24; }
table.tbl-4 th, table.tbl-4 td { padding: 2.5pt 2.3pt; }
table.tbl-4 code { font-size: 5.95pt; padding: 0.2pt 0.9pt; }
table.tbl-4 th:nth-child(1) { width: 14.3%; }
table.tbl-4 th:nth-child(2) { width: 10.3%; }
table.tbl-4 th:nth-child(3) { width: 11.4%; }
table.tbl-4 th:nth-child(4) { width: 6.6%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 6.6%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 5.2%; text-align: right; }
table.tbl-4 th:nth-child(7) { width: 6.0%; text-align: right; }
table.tbl-4 th:nth-child(8) { width: 3.7%; text-align: right; }
table.tbl-4 th:nth-child(9) { width: 3.7%; text-align: right; }
table.tbl-4 th:nth-child(10) { width: 3.7%; text-align: right; }
table.tbl-4 th:nth-child(11) { width: 4.3%; text-align: right; }
table.tbl-4 th:nth-child(12) { width: 24.2%; }
table.tbl-4 th:nth-child(n+4):nth-child(-n+11) { white-space: normal; text-align: right; }
table.tbl-4 td:nth-child(n+4):nth-child(-n+11) { white-space: nowrap; text-align: right; }

/* Table 5: Supplementary Canonical SMILES Appendix (2 columns) */
table.tbl-5 { font-size: 6.5pt; line-height: 1.24; }
table.tbl-5 th:nth-child(1) { width: 18.0%; }
table.tbl-5 th:nth-child(2) { width: 82.0%; }
table.tbl-5 td:nth-child(2) code { font-size: 6.0pt; word-break: break-all; white-space: normal; }

figure.pub-fig {
  margin: 6.5pt 0 8.5pt 0;
  padding: 5pt 6pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { max-width: 100%; height: auto; display: block; margin: 0 auto 4pt auto; }
figure.pub-fig figcaption { font-size: 7.25pt; line-height: 1.32; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = postprocess_html(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f'<meta name="author" content="Jacob M. Bailey" />'
        f"<title>KRAS Verified AI Target-Triage Preprint</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--no-pdf-header-footer", f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)
    try:
        import pymupdf
        doc = pymupdf.open(str(PDF_PATH))
        meta = doc.metadata or {}
        meta["author"] = "Jacob M. Bailey"
        meta["title"] = "KRAS Verified AI Target-Triage Preprint"
        doc.set_metadata(meta)
        tmp_pdf = BASE_DIR / ".cache" / "tmp_meta.pdf"
        doc.save(str(tmp_pdf), deflate=True)
        doc.close()
        shutil.move(str(tmp_pdf), str(PDF_PATH))
    except ImportError:
        pass
    print(f"Compiled PDF: {PDF_PATH} ({PDF_PATH.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
