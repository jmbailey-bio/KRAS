"""RDKit in-silico physicochemical validation, standalone CCD/CSV exit-atom verification, and 2D structure rendering for KRAS clinical inhibitors and 6 anchored KRAS PROTACs."""

import csv
from pathlib import Path

from PIL import Image, ImageChops, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Draw, rdCoordGen, rdDepictor, rdMolDescriptors

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Exact clinical reference SMILES verified against RCSB CCD (with intact unreacted acrylamide for covalent G12C):
#   6OIM (MOV: sotorasib adduct -> intact clinical acrylamide),
#   6UT0 (M1X: adagrasib adduct -> intact clinical 2-fluoroacrylamide),
#   7RPZ (6IC: MRTX1133 non-covalent G12D; discontinued NCT05737706),
#   9IB5 (VU6: BI-2493 non-covalent pan-KRAS),
#   9BGA (A1AHB: daraxonrasib / RMC-6236 pan-RAS(ON) tri-complex)
SOTORASIB_SMI    = "C=CC(=O)N1CCN([C@H](C1)C)C2=NC(=O)N(c3c2cc(c(n3)c4c(cccc4F)O)F)c5c(ccnc5C(C)C)C"
ADAGRASIB_SMI    = "C=C(C(=O)N1CCN(C[C@@H]1CC#N)c2c3c(nc(n2)OC[C@@H]4CCCN4C)CN(CC3)c5cccc6c5c(ccc6)Cl)F"
MRTX1133_SMI     = "C#Cc1c(ccc2c1c(cc(c2)O)c3c(c4c(cn3)c(nc(n4)OC[C@@]56CCCN5C[C@@H](C6)F)N7C[C@H]8CC[C@@H](C7)N8)F)F"
BI2493_SMI       = "C[C@H]1CNCCN1c2nccc(n2)c3c4c(on3)[C@@]5(CCC4)CCCc6c5c(c(s6)N)C#N"
DARAXONRASIB_SMI = "CCn1c2ccc-3cc2c(c1c4cc(cnc4[C@H](C)OC)N5CCN(CC5)C)CC(COC(=O)[C@@H]6CCCN(N6)C(=O)[C@H](Cc7nc3cs7)NC(=O)[C@H]8C[C@@H]8C)(C)C"

# Standard E3 ligase recruiter building blocks (using %11-%13 ring closures to prevent index collisions):
#  - VHL VH032 hydroxyproline amide (defined (S,R,S) stereocenters)
#  - Lenalidomide C5-piperazine (intentionally racemic glutarimide stereocenter reflecting rapid in vivo epimerization)
VHL_AMIDE = "C(=O)N[C@@H](C(C)(C)C)C(=O)N%11C[C@H](O)C[C@H]%11C(=O)NCc%11ccc(-c%12scnc%12C)cc%11"
CRBN_PIP  = "N%11CCN(c%12ccc%13c(c%12)CN(C%12CCC(=O)NC%12=O)C%13=O)CC%11"

# Series 1: Non-covalent KRAS G12D MRTX1133 anchored strictly at 7RPZ 6IC C30 (hexahydropyrrolizine C6; 88.0% SASA; introduces unspecified C30 stereocenter)
MRTX_PRE = "C#Cc1c(ccc2c1c(cc(c2)O)c3c(c4c(cn3)c(nc(n4)OC[C@@]56CC("
MRTX_SUF = ")CN5C[C@@H](C6)F)N7C[C@H]8CC[C@@H](C7)N8)F)F"

# Series 2: Non-covalent Pan-KRAS BI-2493 anchored strictly at 9IB5 VU6 N30 (2-methylpiperazine free NH; 92.1% SASA; N-acylated -> BasN=0)
BI2493_PRE = "C[C@H]1CN("
BI2493_SUF = ")CCN1c2nccc(n2)c3c4c(on3)[C@@]5(CCC4)CCCc6c5c(c(s6)N)C#N"

# Series 3: Covalent KRAS G12C controls anchored strictly at 6UT0 M1X C37 (88.8% SASA) & 6OIM MOV C11 (54.0% SASA)
ADA_VHL_PROTAC   = f"C=C(C(=O)N1CCN(C[C@@H]1CC#N)c2c3c(nc(n2)OC[C@@H]4CCCN4CCOC{VHL_AMIDE})CN(CC3)c5cccc6c5c(ccc6)Cl)F"
SOTO_CRBN_PROTAC = f"C=CC(=O)N1CCN([C@H](C1)C)C2=NC(=O)N(c3c2cc(c(n3)c4c(cccc4F)O)F)c5c(cc(OCC(=O){CRBN_PIP})nc5C(C)C)C"

# Standalone warhead exit-atom topological signatures (unique single-atom SMARTS on exact RCSB CCD warhead SMILES, no .cache/pdb/*.cif required)
WARHEAD_EXIT_SPECS = {
    ("7RPZ", "6IC"):  (MRTX1133_SMI,  "[CH2;R1]([CH2;R1][N;R2])[CH2;R1][C;R2](CO)", "C30"),
    ("9IB5", "VU6"):  (BI2493_SMI,    "[NH1;R1]1[CH2;R1][CH1;R1](C)[N;R1][CH2;R1][CH2;R1]1", "N30"),
    ("6UT0", "M1X"):  (ADAGRASIB_SMI, "[CH3][N;R1]1[CH2;R1][CH2;R1][CH2;R1][CH1;R1]1CO", "C37"),
    ("6OIM", "MOV"):  (SOTORASIB_SMI, "[cH1]1[n][c](C(C)C)[c]([n])[c](C)[cH1]1", "C11"),
}

# Tuple: (name, smiles, series, warhead, e3_ligase, ref_pdb, ref_ccd, expected_exit, design_note)
CANDIDATES = [
    ("Sotorasib (Ref, 6OIM)",    SOTORASIB_SMI,    "Ref Clinical (FDA)",                "Sotorasib (MOV)",     "None",
     None, None, None,
     "Covalent KRAS G12C OFF clinical reference (pyridine C11 exit 54.0% SASA; BasN=0)"),
    ("Adagrasib (Ref, 6UT0)",    ADAGRASIB_SMI,    "Ref Clinical (FDA NSCLC)",          "Adagrasib (M1X)",     "None",
     None, None, None,
     "Covalent KRAS G12C OFF clinical reference (pyrrolidine C37 exit 88.8% SASA; BasN=1; CRC withdrawn Sep 2026)"),
    ("MRTX1133 (Ref, 7RPZ)",     MRTX1133_SMI,     "Ref Discontinued (NCT05737706)",    "MRTX1133 (6IC)",      "None",
     None, None, None,
     "Non-covalent KRAS G12D OFF reference (discontinued Ph1/2 NCT05737706 formulation/PK; C30 88.0% SASA; BasN=2)"),
    ("BI-2493 (Ref, 9IB5)",      BI2493_SMI,       "Ref Preclinical",                   "BI-2493 (VU6)",       "None",
     None, None, None,
     "Non-covalent pan-KRAS OFF reference (piperazine NH N30 exit 92.1% SASA; MW 461.60; BasN=1)"),
    ("Daraxonrasib (Ref, 9BGA)", DARAXONRASIB_SMI, "Ref Clinical (Ph3)",                "RMC-6236 (A1AHB)",    "None",
     None, None, None,
     "Pan-RAS(ON) CypA tri-complex reference (bRo5 macrocycle; C39 faces 7-8 CypA lysines; K88 at 21.0 A)"),
    ("KRAS-PROTAC-1 (MRTX1133-VHL)",
     MRTX_PRE + "OCCOC" + VHL_AMIDE + MRTX_SUF,
     "Series 1 (G12D Reversible)", "MRTX1133 (7RPZ C30)", "VHL (VH032)",
     "7RPZ", "6IC", "C30",
     "Catalytic G12D VHL design at C30 (88.0% SASA; K88 5.08 A); new unspecified C30 stereocenter (diastereomers); BasN=2 hERG flag"),
    ("KRAS-PROTAC-2 (MRTX1133-CRBN)",
     MRTX_PRE + "OCC(=O)" + CRBN_PIP + MRTX_SUF,
     "Series 1 (G12D Reversible)", "MRTX1133 (7RPZ C30)", "CRBN (Lenalidomide C5)",
     "7RPZ", "6IC", "C30",
     "Catalytic G12D CRBN design at C30 (88.0% SASA); new unspecified C30 stereocenter + racemic glutarimide; BasN=2 hERG flag"),
    ("KRAS-PROTAC-3 (BI2493-VHL)",
     BI2493_PRE + "C(=O)COC" + VHL_AMIDE + BI2493_SUF,
     "Series 2 (Pan-KRAS Reversible)", "BI-2493 (9IB5 N30)", "VHL (VH032)",
     "9IB5", "VU6", "N30",
     "Catalytic pan-KRAS VHL design at N30 (92.1% SASA; K88 6.74 A); N-acylated BasN=0 (in-silico hERG flag reduced; Glu62 4.10 A affinity risk)"),
    ("KRAS-PROTAC-4 (BI2493-CRBN)",
     BI2493_PRE + "C(=O)COCC(=O)" + CRBN_PIP + BI2493_SUF,
     "Series 2 (Pan-KRAS Reversible)", "BI-2493 (9IB5 N30)", "CRBN (Lenalidomide C5)",
     "9IB5", "VU6", "N30",
     "Lowest-MW catalytic pan-KRAS CRBN design at N30 (92.1% SASA); N-acylated BasN=0 (Glu62 4.10 A affinity trade-off; racemic glutarimide)"),
    ("KRAS-PROTAC-5 (Adagrasib-VHL)",
     ADA_VHL_PROTAC,
     "Series 3 (G12C Covalent Control)", "Adagrasib (6UT0 C37)", "VHL (VH032)",
     "6UT0", "M1X", "C37",
     "Covalent G12C VHL control at C37 (88.8% SASA; K88 6.44 A); stoichiometric 1:1 turnover; BasN=1"),
    ("KRAS-PROTAC-6 (Sotorasib-CRBN)",
     SOTO_CRBN_PROTAC,
     "Series 3 (G12C Covalent Control)", "Sotorasib (6OIM C11)", "CRBN (Lenalidomide C5)",
     "6OIM", "MOV", "C11",
     "Covalent G12C CRBN control at pyridine C11 (54.0% SASA; K88 10.54 A); stoichiometric 1:1; BasN=0"),
]

# Rule-based aliphatic basic-amine filter (sp3 N excluding amides, sulfonamides, aryl-bound N, imides, ureas)
BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]")


def in_silico_physchem_tier(mw, clogp, tpsa, bas_n, series, e3_ligase):
    if "Ref" in series:
        if mw > 700:
            return "bRo5 Macrocyclic Tri-Complex Reference"
        if "Discontinued" in series:
            return "Discontinued G12D Reference (BasN=2)"
        if mw > 500 or clogp >= 5.0:
            return "Ro5-Borderline Clinical Reference"
        return "Compact Ro5 Pan-KRAS Reference"
    if "Covalent" in series:
        if bas_n == 0:
            return "Stoichiometric G12C Control (CRBN, BasN=0)"
        return "Stoichiometric G12C Control (VHL, BasN=1)"
    if bas_n == 0 and mw <= 900 and clogp <= 4.5:
        return "Low-MW Pan-KRAS CRBN Blueprint (BasN=0; Glu62 SAR Check)"
    if bas_n == 0 and "VHL" in e3_ligase:
        return "Lead Pan-KRAS VHL Blueprint (Non-IMiD, BasN=0; Glu62 SAR Check)"
    if "VHL" in e3_ligase:
        return "High-MW G12D VHL Blueprint (BasN=2; C30 Diastereomers)"
    return "Moderate-MW G12D CRBN Blueprint (BasN=2; C30 Diastereomers)"


def verify_protac_exit_standalone(mol, pid: str, ccd: str, expected_exit: str, check_cif: bool = True) -> str:
    """Verify strictly from official RCSB CCD warhead SMILES (with useChirality=True, exact bond-order/aromaticity preservation, induced-subgraph integrity, and optional cached mmCIF cross-check) that linker attaches ONLY at expected_exit."""
    warhead_smi, exit_smarts, spec_exit = WARHEAD_EXIT_SPECS[(pid, ccd)]
    assert spec_exit == expected_exit, f"Spec exit {spec_exit} != CSV exit {expected_exit}"
    wh_mol = Chem.MolFromSmiles(warhead_smi)
    assert wh_mol is not None
    q_exit = Chem.MolFromSmarts(exit_smarts)
    em = wh_mol.GetSubstructMatches(q_exit)
    assert len(em) == 1, f"Expected unique exit atom match for {pid}/{ccd}, got {len(em)}"
    exit_idx = em[0][0]

    # Strict chiral + exact bond-order/aromaticity warhead embedding check
    matches = mol.GetSubstructMatches(wh_mol, useChirality=True)
    assert matches, f"Chiral/bond-order warhead graph for {pid}/{ccd} not preserved in PROTAC"

    wh_bond_pairs = {
        (min(wb.GetBeginAtomIdx(), wb.GetEndAtomIdx()), max(wb.GetBeginAtomIdx(), wb.GetEndAtomIdx()))
        for wb in wh_mol.GetBonds()
    }
    valid_attached = []
    for match in matches:
        # Verify exact bond order and aromaticity on every embedded warhead bond
        bonds_ok = True
        for wb in wh_mol.GetBonds():
            u, v = wb.GetBeginAtomIdx(), wb.GetEndAtomIdx()
            pb = mol.GetBondBetweenAtoms(match[u], match[v])
            if pb is None or pb.GetBondType() != wb.GetBondType() or pb.GetIsAromatic() != wb.GetIsAromatic():
                bonds_ok = False
                break
        if not bonds_ok:
            continue
        # Verify induced subgraph (no extra bonds fused between warhead atoms) and collect linker exit indices
        mset = set(match)
        idx_to_w = {p_i: w_i for w_i, p_i in enumerate(match)}
        extra_internal = False
        attached = set()
        for w_i, p_i in enumerate(match):
            for nb in mol.GetAtomWithIdx(p_i).GetNeighbors():
                nb_i = nb.GetIdx()
                if nb_i in mset:
                    w_j = idx_to_w[nb_i]
                    if (min(w_i, w_j), max(w_i, w_j)) not in wh_bond_pairs:
                        extra_internal = True
                        break
                else:
                    attached.add(w_i)
            if extra_internal:
                break
        if not extra_internal:
            valid_attached.append(attached)

    assert valid_attached, f"Exact bond-order/induced warhead subgraph failed for {pid}/{ccd}"
    best_attached = min(valid_attached, key=len)
    assert best_attached == {exit_idx}, (
        f"Standalone exit-atom mismatch for {pid}/{ccd}: attached at warhead idx {best_attached}, expected {{{exit_idx}}}"
    )

    # Optional cross-check against cached mmCIF heavy-atom 3D coordinates when present
    cif_p = BASE_DIR / ".cache" / "pdb" / f"{pid}.cif"
    if check_cif and cif_p.exists():
        import pdb_kras_structure_sasa as sasa_mod
        _, lig = sasa_mod.parse_cif_complex(cif_p, ccd, "A", (), "A")
        rw = Chem.RWMol()
        for anm, el, _ in lig:
            atom = Chem.Atom(el.capitalize())
            atom.SetProp("ccd_name", anm)
            rw.AddAtom(atom)
        for i in range(len(lig)):
            for j in range(i + 1, len(lig)):
                d = sasa_mod.dist(lig[i][2], lig[j][2])
                max_b = 1.95 if (lig[i][1] in ("S", "CL", "BR") or lig[j][1] in ("S", "CL", "BR")) else 1.70
                if d < max_b:
                    rw.AddBond(i, j, Chem.BondType.SINGLE)
        ref_g = rw.GetMol()

        # Single-bond heavy-atom graph used ONLY for distance-derived mmCIF 3D coordinate cross-check
        p_rw = Chem.RWMol(mol)
        for b in p_rw.GetBonds():
            b.SetBondType(Chem.BondType.SINGLE)
            b.SetIsAromatic(False)
        for a in p_rw.GetAtoms():
            a.SetIsAromatic(False)
        p_g = p_rw.GetMol()

        cmatches = p_g.GetSubstructMatches(ref_g)
        assert cmatches, f"mmCIF graph for {pid}/{ccd} not embedded in PROTAC"
        best_c = None
        for match in cmatches:
            mset = set(match)
            att = set()
            for r_i, p_i in enumerate(match):
                for nb in p_g.GetAtomWithIdx(p_i).GetNeighbors():
                    if nb.GetIdx() not in mset:
                        att.add(ref_g.GetAtomWithIdx(r_i).GetProp("ccd_name"))
            if best_c is None or len(att) < len(best_c):
                best_c = att
        assert best_c == {expected_exit}, f"mmCIF exit mismatch {best_c} != {{{expected_exit}}}"
    return expected_exit


def run_validator_counterexample_tests() -> None:
    """Inline unit tests proving verify_protac_exit_standalone rejects hydrogenated warheads, inverted stereocenters, and attachment regioisomers."""
    counterexamples = [
        (
            "Hydrogenated warhead (reduced acrylamide C=C -> C-C on Sotorasib PROTAC-6)",
            SOTO_CRBN_PROTAC.replace("C=CC(=O)", "CCC(=O)", 1),
            "6OIM", "MOV", "C11",
        ),
        (
            "Hydrogenated warhead (reduced alkyne C#C -> C=C on MRTX1133 PROTAC-1)",
            (MRTX_PRE + "OCCOC" + VHL_AMIDE + MRTX_SUF).replace("C#Cc1", "C=Cc1", 1),
            "7RPZ", "6IC", "C30",
        ),
        (
            "Inverted warhead stereocenter (BI-2493 2-methylpiperazine C@H -> C@@H on PROTAC-3)",
            (BI2493_PRE + "C(=O)COC" + VHL_AMIDE + BI2493_SUF).replace("C[C@H]1", "C[C@@H]1", 1),
            "9IB5", "VU6", "N30",
        ),
        (
            "Attachment regioisomer (linker shifted from BI-2493 N30 to C-methyl on PROTAC-4)",
            f"C(C(=O)COCC(=O){CRBN_PIP})[C@H]1CNCCN1c2nccc(n2)c3c4c(on3)[C@@]5(CCC4)CCCc6c5c(c(s6)N)C#N",
            "9IB5", "VU6", "N30",
        ),
    ]
    print("\n=== RDKit STRICT CHIRALITY / BOND-ORDER / REGIOISOMER COUNTEREXAMPLE UNIT TESTS ===")
    for label, bad_smi, pid, ccd, exp_exit in counterexamples:
        bad_mol = Chem.MolFromSmiles(bad_smi)
        assert bad_mol is not None, f"Invalid counterexample SMILES for {label}"
        rejected = False
        reason = ""
        try:
            verify_protac_exit_standalone(bad_mol, pid, ccd, exp_exit, check_cif=False)
        except AssertionError as exc:
            rejected = True
            reason = str(exc)
        assert rejected, f"Validator failed to reject counterexample: {label}"
        print(f"  PASS [REJECTED]: {label} -> {reason}")


def load_font(size: int, bold: bool = True):
    cands = (
        ("/System/Library/Fonts/Supplemental/Arial Bold.ttf", "/System/Library/Fonts/Helvetica.ttc")
        if bold else
        ("/System/Library/Fonts/Supplemental/Arial.ttf", "/System/Library/Fonts/Helvetica.ttc")
    )
    for fp in cands:
        if Path(fp).exists():
            try:
                return ImageFont.truetype(fp, size)
            except Exception:
                continue
    return ImageFont.load_default()


def render_tight_cell(mol, legend_lines: list[str], cell_w: int, cell_h: int, fill_frac: float = 0.84) -> Image.Image:
    """Render a molecule tightly cropped and scaled to fill ~78-85% of cell width with crisp centered legend."""
    m2 = Chem.Mol(mol)
    try:
        rdCoordGen.AddCoords(m2)
    except Exception:
        rdDepictor.Compute2DCoords(m2)

    # Render high-res raw structure with minimal padding, then autocrop whitespace and rescale cleanly
    raw_w, raw_h = cell_w * 2, cell_h * 2
    opts = Draw.MolDrawOptions()
    opts.bondLineWidth = 3.2
    opts.addStereoAnnotation = True
    opts.padding = 0.02
    opts.minFontSize = 18
    raw = Draw.MolToImage(m2, size=(raw_w, raw_h), options=opts).convert("RGB")

    bg = Image.new("RGB", raw.size, (255, 255, 255))
    diff = ImageChops.difference(raw, bg)
    bbox = diff.getbbox()
    cropped = raw.crop(bbox) if bbox else raw

    legend_h = 58
    pad_x = int(cell_w * (1.0 - fill_frac) / 2.0)
    pad_top = 12
    avail_w = cell_w - 2 * pad_x
    avail_h = cell_h - legend_h - pad_top - 8

    scale = min(avail_w / cropped.width, avail_h / cropped.height)
    new_w = max(1, int(round(cropped.width * scale)))
    new_h = max(1, int(round(cropped.height * scale)))
    resized = cropped.resize((new_w, new_h), Image.Resampling.LANCZOS)

    cell = Image.new("RGB", (cell_w, cell_h), (255, 255, 255))
    ox = (cell_w - new_w) // 2
    oy = pad_top + (avail_h - new_h) // 2
    cell.paste(resized, (ox, oy))

    draw = ImageDraw.Draw(cell)
    f_title = load_font(20, bold=True)
    f_sub = load_font(18, bold=False)
    y_txt = cell_h - legend_h + 4
    for idx, ln in enumerate(legend_lines):
        fnt = f_title if idx == 0 else f_sub
        tb = draw.textbbox((0, 0), ln, font=fnt)
        tw = tb[2] - tb[0]
        draw.text(((cell_w - tw) // 2, y_txt), ln, fill=(15, 23, 42) if idx == 0 else (51, 65, 85), font=fnt)
        y_txt += 24
    return cell


def compose_grid(cells: list[Image.Image], ncols: int, cell_w: int, cell_h: int) -> Image.Image:
    nrows = (len(cells) + ncols - 1) // ncols
    grid = Image.new("RGB", (ncols * cell_w, nrows * cell_h), (255, 255, 255))
    for i, c in enumerate(cells):
        r, col = divmod(i, ncols)
        grid.paste(c, (col * cell_w, r * cell_h))
    return grid


def main():
    sasa_exit_map = {}
    with open(BASE_DIR / "kras_pdb_sasa_summary.csv", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            sasa_exit_map[(r["pdb_id"], r["ligand_ccd"])] = (r["exit_atom"], float(r["exit_pct_exposed"]))

    core_vhl  = Chem.MolFromSmiles("CC(C)(C)[C@H](NC=O)C(=O)N1C[C@H](O)C[C@H]1C(=O)NCc1ccc(-c2scnc2C)cc1")
    core_crbn = Chem.MolFromSmiles("O=C1CCC(N2Cc3cc(N4CCNCC4)ccc3C2=O)C(=O)N1")

    rows, ref_cells, pro_cells = [], [], []
    print(f"{'Candidate':32s} | {'Exit':5s} | {'Formula':20s} | {'AvgMW':7s} | {'ExactM':7s} | {'cLogP':5s} | {'TPSA':5s} | {'HBD':3s} | {'HBA':3s} | {'Rot':3s} | {'BasN':4s}")
    for name, smi, ser, wh, e3, ref_pdb, ref_ccd, exp_exit, note in CANDIDATES:
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"INVALID SMILES for {name}: {smi}"
        if "VHL" in e3:
            assert mol.HasSubstructMatch(core_vhl, useChirality=True), f"VHL chiral core mismatch in {name}"
        elif "CRBN" in e3:
            assert mol.HasSubstructMatch(core_crbn), f"CRBN core mismatch in {name}"

        verified_exit = "Ref"
        verified_sasa_pct = ""
        if ref_pdb is not None:
            csv_exit, csv_pct = sasa_exit_map[(ref_pdb, ref_ccd)]
            assert csv_exit == exp_exit, f"CSV exit atom {csv_exit} != expected {exp_exit} for {ref_pdb}/{ref_ccd}"
            verified_exit = verify_protac_exit_standalone(mol, ref_pdb, ref_ccd, csv_exit)
            verified_sasa_pct = csv_pct

        can = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        form = rdMolDescriptors.CalcMolFormula(mol)
        mw = round(Descriptors.MolWt(mol), 2)
        exact_m = round(Descriptors.ExactMolWt(mol), 2)
        lp = round(Crippen.MolLogP(mol), 2)
        tp = round(rdMolDescriptors.CalcTPSA(mol), 1)
        hbd = rdMolDescriptors.CalcNumHBD(mol)
        hba = rdMolDescriptors.CalcNumHBA(mol)
        rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
        bas_n = len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS))
        tier = in_silico_physchem_tier(mw, lp, tp, bas_n, ser, e3)

        print(f"{name:32s} | {verified_exit:5s} | {form:20s} | {mw:7.2f} | {exact_m:7.2f} | {lp:5.2f} | {tp:5.1f} | {hbd:3d} | {hba:3d} | {rot:3d} | {bas_n:4d}")
        rows.append({
            "candidate": name,
            "series": ser,
            "warhead": wh,
            "e3_ligase": e3,
            "verified_ccd_exit_atom": verified_exit,
            "verified_exit_sasa_pct": verified_sasa_pct,
            "canonical_smiles": can,
            "formula": form,
            "mw": mw,
            "exact_mass": exact_m,
            "clogp": lp,
            "tpsa": tp,
            "hbd": hbd,
            "hba": hba,
            "rot_bonds": rot,
            "basic_amines": bas_n,
            "in_silico_physchem_tier": tier,
            "design_note": note,
        })
        leg_lines = [name, f"MW {mw:.0f} Da | TPSA {tp:.0f} Å² | cLogP {lp:.2f} | BasN {bas_n}"]
        if "Ref" in ser and "Daraxonrasib" not in name:
            ref_cells.append(render_tight_cell(mol, leg_lines, cell_w=540, cell_h=370, fill_frac=0.80))
        elif "Ref" not in ser:
            pro_cells.append(render_tight_cell(mol, leg_lines, cell_w=1080, cell_h=430, fill_frac=0.84))

    out_csv = BASE_DIR / "kras_protac_candidates.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nSaved {len(rows)} validated compounds (6 standalone chiral/bond-order CCD-verified PROTACs) to {out_csv}")
    run_validator_counterexample_tests()

    panel_a = compose_grid(ref_cells, ncols=4, cell_w=540, cell_h=370)
    panel_b = compose_grid(pro_cells, ncols=2, cell_w=1080, cell_h=430)

    W = max(panel_a.width, panel_b.width)
    banner_h = 54
    pad = 14
    H = banner_h + panel_a.height + pad + banner_h + panel_b.height + pad
    canvas = Image.new("RGB", (W, H), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    f_hdr = load_font(25, bold=True)

    y = 0
    draw.rectangle([0, y, W, y + banner_h], fill=(241, 245, 249))
    draw.text((22, y + 13), "A. Switch-II Clinical & Preclinical KRAS Warheads (Exact RCSB CCD Graphs; Avg. MW in Da, TPSA in Å²)", fill=(15, 23, 42), font=f_hdr)
    y += banner_h
    canvas.paste(panel_a, ((W - panel_a.width) // 2, y))
    y += panel_a.height + pad

    draw.rectangle([0, y, W, y + banner_h], fill=(241, 245, 249))
    draw.text((22, y + 13), "B. Six In-Silico CCD-Anchored KRAS PROTAC Blueprints (Series 1: G12D MRTX1133 | Series 2: Pan-KRAS BI-2493 | Series 3: G12C Controls)", fill=(15, 23, 42), font=f_hdr)
    y += banner_h
    canvas.paste(panel_b, ((W - panel_b.width) // 2, y))

    out_png = FIG_DIR / "Figure4_KRAS_PROTAC_2D_Structures.png"
    canvas.save(out_png, dpi=(300, 300))
    print(f"Saved 300-DPI Figure 4 ({canvas.width}x{canvas.height} px) to {out_png}")


if __name__ == "__main__":
    main()
