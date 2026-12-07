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
        "Figure 1. Broad DepMap NSCLC vs. CRC KRAS Co-Dependencies and Four-Cohort Human RNA-Seq Audit. "
        "(A) Broad DepMap CRISPR essentiality rates (geneEffect < −0.5) across KRAS-dependent NSCLC (n = 60/98) and CRC "
        "(n = 54/63; N = 1,208 total lines) highlighting lineage-divergent CRC co-dependencies on RAF1 (r = +0.672 vs. BRAF "
        "r = −0.295), SHOC2 (r = +0.629), YAP1 (63.0% vs. 30.0%, r = +0.403), EGFR (37.0% vs. 8.3%), and ERBB2 (37.0% vs. 13.3%), "
        "alongside conserved BCL2L1 (86.7% NSCLC / 96.3% CRC vs. 0.0% BCL2) and PTPN11 (76.7% / 66.7%) survival bottlenecks. "
        "(B) Empirical log₂FC heatmap across 165 human bulk RNA-seq profiles spanning NSCLC (GSE345564, GSE315010), CRC (GSE225059), "
        "and PDAC (GSE301148), refuting CellGemma's KRAS_PROTAC G2/M surge (+CCNB1/+DLGAP5/+TYMS/+ZWINT) and −KRAS collapse "
        "while quantifying conserved de novo KRAS (+0.37* to +0.78**) and ERBB3 (+0.55* to +0.97***) adaptive rebound."
    ),
    "figures/Figure2_KRAS_Stratified_FAERS_Forest_Plot.png": (
        "Figure 2. Strictly NSCLC-Stratified OpenFDA FAERS Active Comparators and Asymmetric Real-World Fisher DDIs. "
        "(A) Strictly NSCLC-stratified (N = 186,636) suspect-role ROR (95% CI, log scale) across six NSCLC therapies showing "
        "orthogonal organ toxicity: sotorasib leads Broad Hepatotoxicity (16.70%, ROR 3.99) and Severe Liver Failure / DILI "
        "(2.65%, ROR 2.34), whereas adagrasib leads Nephrotoxicity / AKI (11.27%, ROR 2.86) and matches osimertinib in QTc / TdP "
        "(1.75%, ROR 4.73). (B) Exact two-sided Fisher's exact real-world DDIs proving asymmetric checkpoint-inhibitor toxicity "
        "(Sotorasib + IO vs. Adagrasib + IO Severe Liver Failure OR 22.05, p = 5.34e−04; reversing to Pneumonitis / ILD OR 0.28, "
        "p = 0.0143 as Adagrasib + IO reaches 16.67%, OR 16.09 vs. no IO), Adagrasib + QTc drug risk (7.50% vs. 1.36%, OR 5.90), "
        "residual NSCLC sotorasib PPI/H2 leakage (5.96% vs. 12.22%), and CRC Adagrasib + Cetuximab AKI excess (22.22% vs. 1.95%, OR 14.38)."
    ),
    "figures/Figure3_KRAS_3D_SwitchII_and_Degrader_Map.png": (
        "Figure 3. 1.01–2.19 Å KRAS vs. CypA Surface Lysine Ubiquitination Map and RDKit Physicochemical Space. "
        "(A) 160-point Shrake–Rupley side-chain SASA vs. exit-atom distance to lysine NZ amines (≤ 30 Å cutoff; dynamically loaded "
        "from tracked kras_pdb_lysines.csv) contrasting Switch-II OFF anchors (9IB5 BI-2493 N30 92.1%, 7RPZ MRTX1133 C30 88.0%, "
        "6UT0 Adagrasib C37 88.8%) and the experimental 9RKC ACBI4–pVHL ternary complex (KRAS K88 at 5.08–6.74 Å, 102.5–138.0 Å²; "
        "zero pVHL lysines) against ON-state Daraxonrasib 9BGA (7 exposed CypA bystander lysines led by CypA K118/K125 while "
        "KRAS K88 retreats to 21.04 Å). (B) RDKit TPSA vs. Crippen cLogP colored by aliphatic basic-amine filter (BasN), "
        "highlighting BasN = 0 catalytic pan-KRAS blueprints KRAS-PROTAC-4 (BI2493-CRBN; MW 888 Da, cLogP 2.77) and KRAS-PROTAC-3 "
        "(BI2493-VHL; MW 990 Da, cLogP 4.90) versus BasN = 2 MRTX1133 degraders."
    ),
    "figures/Figure4_KRAS_PROTAC_2D_Structures.png": (
        "Figure 4. RDKit-Validated 2D Chemical Structures of Switch-II KRAS Warheads and Six Programmatically CCD-Verified PROTACs. "
        "(A) Top row depicts clinical/preclinical Switch-II reference warheads verified against RCSB CCD heavy-atom graphs: "
        "sotorasib (6OIM MOV), adagrasib (6UT0 M1X), MRTX1133 (7RPZ 6IC), and BI-2493 (9IB5 VU6). (B) Bottom three rows show "
        "Series 1 G12D reversible degraders at 6IC C30 (KRAS-PROTAC-1/2), Series 2 pan-KRAS N-acylated BasN = 0 degraders at "
        "VU6 N30 (KRAS-PROTAC-3/4), and Series 3 covalent G12C stoichiometric controls at M1X C37 (PROTAC-5) and MOV C11 (PROTAC-6)."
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
            make_figure_html("figures/Figure1_KRAS_DepMap_and_GEO_Audit.png", 3.85),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_KRAS_Stratified_FAERS_Forest_Plot\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_KRAS_Stratified_FAERS_Forest_Plot.png", 3.65),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>Figure3_KRAS_3D_SwitchII_and_Degrader_Map\.png</a>, and <strong>Figure 4</strong>, <a[^>]*>Figure4_KRAS_PROTAC_2D_Structures\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure3_KRAS_3D_SwitchII_and_Degrader_Map.png", 3.55),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    marker = "<h3>4.2 Immediate Clinical Pharmacovigilance Actions"
    assert marker in html, "Missing Section 4.2 marker for Figure 4 placement"
    fig4_html = make_figure_html("figures/Figure4_KRAS_PROTAC_2D_Structures.png", 5.80)
    html = html.replace(marker, fig4_html + "\n" + marker, 1)
    return html


def postprocess_html(html: str) -> str:
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    html = re.sub(r"<p>(<strong>Table 3\.)", r'<p class="table-title table-title-break">\1', html)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>Strict", r'<p class="table-footnote"><em>Strict', html)

    idx = [0]
    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'
    html = re.sub(r"<table>", repl_tbl, html)

    # Prevent mid-CI wrapping inside Table 3 by wrapping every (lo–hi) CI in white-space:nowrap
    def fix_tbl3(m):
        block = m.group(0)
        block = re.sub(
            r"\((\d+\.\d+–\d+\.\d+)\)",
            r'<span class="ci-nowrap">(\1)</span>',
            block,
        )
        return block

    html = re.sub(r'<table class="tbl tbl-3">.*?</table>', fix_tbl3, html, flags=re.DOTALL)

    # Keep short <code> pills and PMID pills non-wrapping so minus signs, exponents & PMIDs never orphan
    def wrap_short_code(m):
        inner = m.group(1)
        if inner.startswith("PMID: ") or (len(inner) <= 18 and " " not in inner.replace("\u00a0", "")):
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
  font-size: 8.95pt;
  line-height: 1.41;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 13.2pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 8pt 0;
  padding-bottom: 6pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.8pt;
  color: #0f172a;
  margin: 11pt 0 5pt 0;
  padding-bottom: 2.5pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.4pt;
  color: #1e3a8a;
  margin: 8.5pt 0 3.5pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
h4 {
  font-size: 8.95pt;
  color: #0f172a;
  margin: 7pt 0 3pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 5.8pt 0; text-align: justify; hyphens: auto; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.44; }
p.table-title { margin: 8.5pt 0 3pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; }
p.table-title-break { break-before: page; page-break-before: always; margin-top: 0; }
p.table-footnote { font-size: 7.3pt; line-height: 1.32; color: #334155; text-align: left; hyphens: none; margin: -5pt 0 8pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 8.5pt 0; }
ul, ol { margin: 3pt 0 6.5pt 0; padding-left: 16pt; }
li { margin-bottom: 3pt; text-align: left; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 7.3pt;
  background: #f1f5f9;
  padding: 0.5pt 1.9pt;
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
a { color: #1d4ed8; text-decoration: none; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 4.5pt 0 9.5pt 0;
  font-size: 6.95pt;
  line-height: 1.26;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 3.3pt 3.5pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.9pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl th code { white-space: normal; }
table.tbl td {
  padding: 2.9pt 3.5pt;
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
table.tbl-1 th:nth-child(1) { width: 19.2%; }
table.tbl-1 th:nth-child(2) { width: 19.5%; }
table.tbl-1 th:nth-child(3) { width: 24.3%; }
table.tbl-1 th:nth-child(4) { width: 24.0%; }
table.tbl-1 th:nth-child(5) { width: 13.0%; }
table.tbl-1 td:nth-child(1) code { font-size: 6.1pt; white-space: nowrap; }

/* Table 2: 8 columns (Gene + 7 GEO arms) */
table.tbl-2 { font-size: 6.4pt; }
table.tbl-2 th:nth-child(1) { width: 17.4%; }
table.tbl-2 th:nth-child(n+2) { width: 11.8%; text-align: right; }
table.tbl-2 td:nth-child(n+2) { text-align: right; }

/* Table 3: 7 columns (Stratum/Drug + 6 AE clusters) */
table.tbl-3 { font-size: 6.25pt; }
table.tbl-3 th:nth-child(1) { width: 14.5%; }
table.tbl-3 th:nth-child(n+2) { width: 14.25%; }

/* Table 4: 11 columns (RDKit PROTACs + SMILES) */
table.tbl-4 { font-size: 5.7pt; line-height: 1.18; }
table.tbl-4 th, table.tbl-4 td { padding: 2.0pt 2.3pt; }
table.tbl-4 code { font-size: 4.9pt; padding: 0.2pt 0.7pt; white-space: normal; overflow-wrap: anywhere; }
table.tbl-4 td:nth-child(3) code { word-break: break-all; }
table.tbl-4 th:nth-child(1) { width: 12.2%; }
table.tbl-4 th:nth-child(2) { width: 10.2%; }
table.tbl-4 th:nth-child(3) { width: 24.4%; }
table.tbl-4 th:nth-child(4) { width: 6.4%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 4.8%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 5.8%; text-align: right; }
table.tbl-4 th:nth-child(7) { width: 3.8%; text-align: right; }
table.tbl-4 th:nth-child(8) { width: 3.8%; text-align: right; }
table.tbl-4 th:nth-child(9) { width: 3.8%; text-align: right; }
table.tbl-4 th:nth-child(10) { width: 4.2%; text-align: right; }
table.tbl-4 th:nth-child(11) { width: 20.6%; }
table.tbl-4 td:nth-child(2),
table.tbl-4 th:nth-child(n+4):nth-child(-n+10),
table.tbl-4 td:nth-child(n+4):nth-child(-n+10) { white-space: nowrap; }
table.tbl-4 td:nth-child(n+4):nth-child(-n+10) { text-align: right; }

figure.pub-fig {
  margin: 7pt 0 9pt 0;
  padding: 5pt 6pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { max-width: 100%; height: auto; display: block; margin: 0 auto 4pt auto; }
figure.pub-fig figcaption { font-size: 7.3pt; line-height: 1.32; color: #334155; text-align: left; hyphens: none; }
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
    print(f"Compiled PDF: {PDF_PATH} ({PDF_PATH.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
