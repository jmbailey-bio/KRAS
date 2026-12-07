"""RDKit physicochemical validation, programmatic CCD exit-atom verification, and 2D structure rendering for KRAS clinical inhibitors and 6 anchored KRAS PROTACs."""

import csv
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Draw, rdCoordGen, rdDepictor, rdMolDescriptors

import pdb_kras_structure_sasa as sasa_mod

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Exact clinical reference SMILES taken verbatim from RCSB CCD (with intact unreacted acrylamide for covalent G12C):
#   6OIM (MOV: sotorasib adduct -> intact clinical acrylamide),
#   6UT0 (M1X: adagrasib adduct -> intact clinical 2-fluoroacrylamide),
#   7RPZ (6IC: MRTX1133 non-covalent G12D),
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

# Series 1: Non-covalent KRAS G12D MRTX1133 anchored strictly at 7RPZ 6IC C30 (hexahydropyrrolizine C6; 88.0% SASA)
MRTX_PRE = "C#Cc1c(ccc2c1c(cc(c2)O)c3c(c4c(cn3)c(nc(n4)OC[C@@]56CC("
MRTX_SUF = ")CN5C[C@@H](C6)F)N7C[C@H]8CC[C@@H](C7)N8)F)F"

# Series 2: Non-covalent Pan-KRAS BI-2493 anchored strictly at 9IB5 VU6 N30 (2-methylpiperazine free NH; 92.1% SASA; N-acylated -> BasN=0)
BI2493_PRE = "C[C@H]1CN("
BI2493_SUF = ")CCN1c2nccc(n2)c3c4c(on3)[C@@]5(CCC4)CCCc6c5c(c(s6)N)C#N"

# Series 3: Covalent KRAS G12C controls anchored strictly at 6UT0 M1X C37 (88.8% SASA) & 6OIM MOV C11 (54.0% SASA)
ADA_VHL_PROTAC   = f"C=C(C(=O)N1CCN(C[C@@H]1CC#N)c2c3c(nc(n2)OC[C@@H]4CCCN4CCOC{VHL_AMIDE})CN(CC3)c5cccc6c5c(ccc6)Cl)F"
SOTO_CRBN_PROTAC = f"C=CC(=O)N1CCN([C@H](C1)C)C2=NC(=O)N(c3c2cc(c(n3)c4c(cccc4F)O)F)c5c(cc(OCC(=O){CRBN_PIP})nc5C(C)C)C"

# Tuple: (name, smiles, series, warhead, e3_ligase, ref_pdb, ref_ccd, kras_ch, partner_chs, lig_ch, expected_exit, design_note)
CANDIDATES = [
    ("Sotorasib (Ref, 6OIM)",    SOTORASIB_SMI,    "Ref Clinical (FDA)",   "Sotorasib (MOV)",     "None",
     None, None, None, None, None, None,
     "Covalent KRAS G12C OFF clinical reference (pyridine C11 exit 54.0% SASA)"),
    ("Adagrasib (Ref, 6UT0)",    ADAGRASIB_SMI,    "Ref Clinical (FDA)",   "Adagrasib (M1X)",     "None",
     None, None, None, None, None, None,
     "Covalent KRAS G12C OFF clinical reference (pyrrolidine C37 exit 88.8% SASA; BasN=1)"),
    ("MRTX1133 (Ref, 7RPZ)",     MRTX1133_SMI,     "Ref Clinical (Ph1/2)", "MRTX1133 (6IC)",      "None",
     None, None, None, None, None, None,
     "Non-covalent KRAS G12D OFF reference (pyrrolizidine C30 exit 88.0% SASA; BasN=2)"),
    ("BI-2493 (Ref, 9IB5)",      BI2493_SMI,       "Ref Preclinical",      "BI-2493 (VU6)",       "None",
     None, None, None, None, None, None,
     "Non-covalent pan-KRAS OFF reference (piperazine NH N30 exit 92.1% SASA; MW 461.6)"),
    ("Daraxonrasib (Ref, 9BGA)", DARAXONRASIB_SMI, "Ref Clinical (Ph3)",   "RMC-6236 (A1AHB)",    "None",
     None, None, None, None, None, None,
     "Pan-RAS(ON) CypA tri-complex reference (bRo5 macrocycle; C39 faces 7-8 CypA lysines)"),
    ("KRAS-PROTAC-1 (MRTX1133-VHL)",
     MRTX_PRE + "OCCOC" + VHL_AMIDE + MRTX_SUF,
     "Series 1 (G12D Reversible)", "MRTX1133 (7RPZ C30)", "VHL (VH032)",
     "7RPZ", "6IC", "A", (), "A", "C30",
     "Catalytic G12D non-IMiD VHL design at C30 (88.0% SASA; K88 at 5.08 A); inherits 2 basic warhead amines"),
    ("KRAS-PROTAC-2 (MRTX1133-CRBN)",
     MRTX_PRE + "OCC(=O)" + CRBN_PIP + MRTX_SUF,
     "Series 1 (G12D Reversible)", "MRTX1133 (7RPZ C30)", "CRBN (Lenalidomide C5)",
     "7RPZ", "6IC", "A", (), "A", "C30",
     "Catalytic G12D CRBN design at C30 (88.0% SASA); racemic glutarimide; 2 basic warhead amines"),
    ("KRAS-PROTAC-3 (BI2493-VHL)",
     BI2493_PRE + "C(=O)COC" + VHL_AMIDE + BI2493_SUF,
     "Series 2 (Pan-KRAS Reversible)", "BI-2493 (9IB5 N30)", "VHL (VH032)",
     "9IB5", "VU6", "A", (), "A", "N30",
     "Catalytic pan-KRAS VHL design at N30 (92.1% SASA; K88 at 6.74 A); N-acylated BasN=0; mirrors 9RKC ACBI4"),
    ("KRAS-PROTAC-4 (BI2493-CRBN)",
     BI2493_PRE + "C(=O)COCC(=O)" + CRBN_PIP + BI2493_SUF,
     "Series 2 (Pan-KRAS Reversible)", "BI-2493 (9IB5 N30)", "CRBN (Lenalidomide C5)",
     "9IB5", "VU6", "A", (), "A", "N30",
     "Lowest-MW catalytic pan-KRAS CRBN design at N30 (92.1% SASA); N-acylated BasN=0; racemic glutarimide"),
    ("KRAS-PROTAC-5 (Adagrasib-VHL)",
     ADA_VHL_PROTAC,
     "Series 3 (G12C Covalent Control)", "Adagrasib (6UT0 C37)", "VHL (VH032)",
     "6UT0", "M1X", "A", (), "A", "C37",
     "Covalent G12C VHL control at C37 (88.8% SASA; K88 at 6.44 A); stoichiometric 1:1 turnover; BasN=1"),
    ("KRAS-PROTAC-6 (Sotorasib-CRBN)",
     SOTO_CRBN_PROTAC,
     "Series 3 (G12C Covalent Control)", "Sotorasib (6OIM C11)", "CRBN (Lenalidomide C5)",
     "6OIM", "MOV", "A", (), "A", "C11",
     "Covalent G12C CRBN control at pyridine C11 (54.0% SASA; K88 at 10.54 A); stoichiometric 1:1; BasN=0"),
]

# Rule-based aliphatic basic-amine filter (sp3 N excluding amides, sulfonamides, aryl-bound N, imides, ureas)
BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]")


def in_silico_physchem_tier(mw, clogp, tpsa, bas_n, series, e3_ligase):
    if "Ref" in series:
        if mw > 700:
            return "bRo5 Macrocyclic Tri-Complex Reference"
        if mw > 500 or clogp >= 5.0:
            return "Ro5-Borderline Clinical Reference"
        return "Compact Ro5 Pan-KRAS Reference"
    if "Covalent" in series:
        if bas_n == 0:
            return "Stoichiometric G12C Control (CRBN, BasN=0)"
        return "Stoichiometric G12C Control (VHL, BasN=1)"
    if bas_n == 0 and mw <= 900 and clogp <= 4.5:
        return "Low-MW Pan-KRAS CRBN Design (BasN=0)"
    if bas_n == 0 and "VHL" in e3_ligase:
        return "Lead Pan-KRAS VHL Design (Non-IMiD, BasN=0)"
    if "VHL" in e3_ligase:
        return "High-MW G12D VHL Design (BasN=2; hERG Watch)"
    return "Moderate-MW G12D CRBN Design (BasN=2; hERG Watch)"


def cif_ligand_graph(pid: str, ccd: str, kras_ch: str, partner_chs: tuple[str, ...], lig_ch: str):
    """Build an RDKit heavy-atom connectivity graph from the PDB mmCIF ligand with exact CCD atom names."""
    cif_p = BASE_DIR / ".cache" / "pdb" / f"{pid}.cif"
    _, lig = sasa_mod.parse_cif_complex(cif_p, ccd, kras_ch, partner_chs, lig_ch)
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
    return rw.GetMol()


def verify_protac_exit_atom(mol, pid: str, ccd: str, kras_ch: str, partner_chs: tuple[str, ...], lig_ch: str, expected_exit: str) -> str:
    """Assert that the PROTAC linker attaches strictly at the exact CCD exit atom reported in kras_pdb_sasa_summary.csv."""
    ref_g = cif_ligand_graph(pid, ccd, kras_ch, partner_chs, lig_ch)
    pmol_single = Chem.RWMol(mol)
    for b in pmol_single.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    for a in pmol_single.GetAtoms():
        a.SetIsAromatic(False)
    pmol_single = pmol_single.GetMol()

    matches = pmol_single.GetSubstructMatches(ref_g)
    assert matches, f"CCD heavy-atom graph for {pid}/{ccd} not embedded in PROTAC"
    best_attached = None
    for match in matches:
        mset = set(match)
        attached = set()
        for ref_i, p_i in enumerate(match):
            for nb in pmol_single.GetAtomWithIdx(p_i).GetNeighbors():
                if nb.GetIdx() not in mset:
                    attached.add(ref_g.GetAtomWithIdx(ref_i).GetProp("ccd_name"))
        if best_attached is None or len(attached) < len(best_attached):
            best_attached = attached
    assert best_attached == {expected_exit}, (
        f"Exit-atom mismatch for {pid}/{ccd}: PROTAC attaches at {best_attached}, expected {{{expected_exit}}}"
    )
    return next(iter(best_attached))


def load_unicode_bold_font(size: int):
    for fp in (
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
        "/Library/Fonts/Arial Unicode.ttf",
        "/System/Library/Fonts/Helvetica.ttc",
    ):
        if Path(fp).exists():
            try:
                return ImageFont.truetype(fp, size)
            except Exception:
                continue
    return ImageFont.load_default()


def render_grid(mols, legends, mols_per_row: int, sub_size: tuple[int, int]):
    prepared = []
    for m in mols:
        m2 = Chem.Mol(m)
        try:
            rdCoordGen.AddCoords(m2)
        except Exception:
            rdDepictor.Compute2DCoords(m2)
        prepared.append(m2)
    opts = Draw.MolDrawOptions()
    opts.legendFontSize = 18
    opts.bondLineWidth = 2.0
    opts.addStereoAnnotation = True
    opts.padding = 0.08
    img = Draw.MolsToGridImage(
        prepared,
        molsPerRow=mols_per_row,
        subImgSize=sub_size,
        legends=legends,
        drawOptions=opts,
        returnPNG=False,
    )
    return img.convert("RGB")


def main():
    sasa_exit_map = {}
    with open(BASE_DIR / "kras_pdb_sasa_summary.csv") as f:
        for r in csv.DictReader(f):
            sasa_exit_map[(r["pdb_id"], r["ligand_ccd"])] = (r["exit_atom"], float(r["exit_pct_exposed"]))

    core_vhl  = Chem.MolFromSmiles("CC(C)(C)C(NC=O)C(=O)N1CC(O)CC1C(=O)NCc1ccc(-c2scnc2C)cc1")
    core_crbn = Chem.MolFromSmiles("O=C1CCC(N2Cc3cc(N4CCNCC4)ccc3C2=O)C(=O)N1")

    rows, ref_mols, ref_legs, pro_mols, pro_legs = [], [], [], [], []
    print(f"{'Candidate':32s} | {'Exit':5s} | {'Formula':20s} | {'MW':7s} | {'cLogP':5s} | {'TPSA':5s} | {'HBD':3s} | {'HBA':3s} | {'Rot':3s} | {'BasN':4s} | {'In-Silico Tier'}")
    for name, smi, ser, wh, e3, ref_pdb, ref_ccd, kras_ch, partner_chs, lig_ch, exp_exit, note in CANDIDATES:
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"INVALID SMILES for {name}: {smi}"
        if "VHL" in e3:
            assert mol.HasSubstructMatch(core_vhl), f"VHL core mismatch in {name}"
        elif "CRBN" in e3:
            assert mol.HasSubstructMatch(core_crbn), f"CRBN core mismatch in {name}"

        verified_exit = "Ref"
        verified_sasa_pct = ""
        if ref_pdb is not None:
            csv_exit, csv_pct = sasa_exit_map[(ref_pdb, ref_ccd)]
            assert csv_exit == exp_exit, f"CSV exit atom {csv_exit} != expected {exp_exit} for {ref_pdb}/{ref_ccd}"
            verified_exit = verify_protac_exit_atom(mol, ref_pdb, ref_ccd, kras_ch, partner_chs, lig_ch, csv_exit)
            verified_sasa_pct = csv_pct

        can = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        form = rdMolDescriptors.CalcMolFormula(mol)
        mw = round(Descriptors.MolWt(mol), 2)
        lp = round(Crippen.MolLogP(mol), 2)
        tp = round(rdMolDescriptors.CalcTPSA(mol), 1)
        hbd = rdMolDescriptors.CalcNumHBD(mol)
        hba = rdMolDescriptors.CalcNumHBA(mol)
        rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
        bas_n = len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS))
        tier = in_silico_physchem_tier(mw, lp, tp, bas_n, ser, e3)

        print(f"{name:32s} | {verified_exit:5s} | {form:20s} | {mw:7.2f} | {lp:5.2f} | {tp:5.1f} | {hbd:3d} | {hba:3d} | {rot:3d} | {bas_n:4d} | {tier}")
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
            "clogp": lp,
            "tpsa": tp,
            "hbd": hbd,
            "hba": hba,
            "rot_bonds": rot,
            "basic_amines": bas_n,
            "in_silico_physchem_tier": tier,
            "design_note": note,
        })
        leg = f"{name}\nMW {mw:.0f} | TPSA {tp:.0f} | cLogP {lp:.2f} | BasN {bas_n}"
        if "Ref" in ser and "Daraxonrasib" not in name:
            ref_mols.append(mol)
            ref_legs.append(leg)
        elif "Ref" not in ser:
            pro_mols.append(mol)
            pro_legs.append(leg)

    out_csv = BASE_DIR / "kras_protac_candidates.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nSaved {len(rows)} validated compounds (6 programmatically CCD-verified PROTACs) to {out_csv}")

    # Wide 2-panel 300-DPI Figure 4 (Panel A: 4 Switch-II reference warheads; Panel B: 2-col x 3-row PROTAC grid)
    panel_a = render_grid(ref_mols, ref_legs, mols_per_row=4, sub_size=(540, 400))
    panel_b = render_grid(pro_mols, pro_legs, mols_per_row=2, sub_size=(1080, 440))

    W = max(panel_a.width, panel_b.width)
    banner_h = 56
    pad = 16
    H = banner_h + panel_a.height + pad + banner_h + panel_b.height + pad
    canvas = Image.new("RGB", (W, H), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    f_hdr = load_unicode_bold_font(26)

    y = 0
    draw.rectangle([0, y, W, y + banner_h], fill=(241, 245, 249))
    draw.text((22, y + 14), "A. Switch-II Clinical & Preclinical KRAS Warheads (Exact RCSB CCD Graphs; MW in Da, TPSA in Å²)", fill=(15, 23, 42), font=f_hdr)
    y += banner_h
    canvas.paste(panel_a, ((W - panel_a.width) // 2, y))
    y += panel_a.height + pad

    draw.rectangle([0, y, W, y + banner_h], fill=(241, 245, 249))
    draw.text((22, y + 14), "B. Six Programmatically CCD-Verified KRAS PROTACs (Series 1: G12D MRTX1133 | Series 2: Pan-KRAS BI-2493 | Series 3: G12C Controls)", fill=(15, 23, 42), font=f_hdr)
    y += banner_h
    canvas.paste(panel_b, ((W - panel_b.width) // 2, y))

    out_png = FIG_DIR / "Figure4_KRAS_PROTAC_2D_Structures.png"
    canvas.save(out_png, dpi=(300, 300))
    print(f"Saved 300-DPI Figure 4 ({canvas.width}x{canvas.height} px) to {out_png}")


if __name__ == "__main__":
    main()
