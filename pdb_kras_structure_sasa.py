"""3D Switch-II pocket & resistance-mutant atomic-contact, partner coordinate-ablation (CypA / pVHL), and 160-pt Shrake-Rupley SASA audit across 11 high-resolution human KRAS (P01116) X-ray structures (1.01-2.19 A)."""

import csv
import json
import math
import shlex
import urllib.request
from collections import defaultdict
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "F": 1.47, "CL": 1.75, "BR": 1.85}
PROBE = 1.40


def fib_sphere(n: int = 160):
    pts = []
    phi = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n):
        y = 1.0 - (i / float(n - 1)) * 2.0
        r = math.sqrt(max(0.0, 1.0 - y * y))
        th = phi * i
        pts.append((math.cos(th) * r, y, math.sin(th) * r))
    return pts


SPHERE = fib_sphere(160)


def download_cif(pid: str) -> Path:
    p = CACHE_DIR / f"{pid}.cif"
    if not p.exists():
        req = urllib.request.Request(
            f"https://files.rcsb.org/download/{pid}.cif",
            headers={"User-Agent": "jmbailey-bio-kras/1.0"},
        )
        with urllib.request.urlopen(req, timeout=60) as r:
            p.write_bytes(r.read())
    return p


def parse_cif_complex(path: Path, target_comp: str, kras_chain: str, partner_chains: tuple[str, ...], lig_chain: str):
    cols = []
    prot = []
    lig = []
    in_atom = False
    lig_inst = None
    allowed_chains = {kras_chain} | set(partner_chains)

    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".")[1])
                in_atom = True
            elif in_atom and (s.startswith("#") or s.startswith("_") or s.startswith("loop_")):
                if prot or lig:
                    break
                in_atom = False
            elif in_atom and s:
                parts = shlex.split(s)
                if len(parts) < len(cols):
                    continue
                r = dict(zip(cols, parts))
                if r.get("label_alt_id", ".") not in (".", "?", "A"):
                    continue
                el = r["type_symbol"].upper()
                if el == "H":
                    continue
                ch = r["auth_asym_id"]
                xyz = (float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]))
                if r["group_PDB"] == "ATOM" and ch in allowed_chains:
                    try:
                        seq_id = int(r["auth_seq_id"])
                    except ValueError:
                        continue
                    prot.append((ch, r["label_comp_id"], seq_id, r["label_atom_id"], el, xyz))
                elif r["group_PDB"] == "HETATM" and r["label_comp_id"] == target_comp and ch == lig_chain:
                    inst = (ch, r["auth_seq_id"])
                    if lig_inst is None:
                        lig_inst = inst
                    if inst == lig_inst:
                        lig.append((r["label_atom_id"], el, xyz))
    return prot, lig


def dist(a, b) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def sasa_atom(xyz, el: str, pool, skip=None) -> float:
    ri = VDW.get(el, 1.70) + PROBE
    tx, ty, tz = xyz
    nbrs = []
    for i, (nxyz, nr) in enumerate(pool):
        if i == skip:
            continue
        dx, dy, dz = nxyz[0] - tx, nxyz[1] - ty, nxyz[2] - tz
        md = ri + nr
        if dx * dx + dy * dy + dz * dz < md * md:
            nbrs.append((nxyz[0], nxyz[1], nxyz[2], nr * nr))
    exp = 0
    for ux, uy, uz in SPHERE:
        px, py, pz = tx + ri * ux, ty + ri * uy, tz + ri * uz
        occ = False
        for nx, ny, nz, nr2 in nbrs:
            if (px - nx) ** 2 + (py - ny) ** 2 + (pz - nz) ** 2 < nr2:
                occ = True
                break
        if not occ:
            exp += 1
    return 4.0 * math.pi * ri * ri * (exp / len(SPHERE))


# Curated 11-entry human KRAS (P01116) X-ray crystal suite (1.01-2.19 A):
# (pdb_id, res_A, method, rel_date, complex_desc, modality, lig_ccd, kras_ch, partner_chs, partner_lbl, lig_ch, exit_atom, exit_moiety)
STRUCTURES = [
    ("6OIM", 1.65, "X-ray", "2019-11-06", "KRAS G12C + Sotorasib (MOV)",                  "Covalent G12C OFF",     "MOV",   "A", (),              "None",  "A", "C11", "Pyridine C6 solvent edge (C11)"),
    ("6UT0", 1.94, "X-ray", "2020-04-22", "KRAS G12C + Adagrasib (M1X)",                  "Covalent G12C OFF",     "M1X",   "A", (),              "None",  "A", "C37", "N-methylpyrrolidine methyl (C37)"),
    ("7RPZ", 1.30, "X-ray", "2021-12-22", "KRAS G12D + MRTX1133 (6IC)",                   "Non-covalent G12D OFF", "6IC",   "A", (),              "None",  "A", "C30", "Hexahydropyrrolizine C6 (C30)"),
    ("9U8J", 1.34, "X-ray", "2026-07-01", "KRAS G12D/Y96D + MRTX1133 (6IC)",              "Resistance Mutant OFF", "6IC",   "A", (),              "None",  "A", "C30", "Hexahydropyrrolizine C6 (C30)"),
    ("9U8T", 1.40, "X-ray", "2026-03-25", "KRAS G12D/R68M + MRTX1133 (6IC)",              "Resistance Mutant OFF", "6IC",   "A", (),              "None",  "A", "C30", "Hexahydropyrrolizine C6 (C30)"),
    ("8AZV", 1.05, "X-ray", "2023-06-07", "KRAS WT + BI-2865 (OFU)",                      "Pan-KRAS OFF",          "OFU",   "A", (),              "None",  "A", "C1",  "N-methylpyrrolidine methyl (C1)"),
    ("9IB5", 1.01, "X-ray", "2025-08-06", "KRAS WT + BI-2493 (VU6)",                      "Pan-KRAS OFF",          "VU6",   "A", (),              "None",  "A", "N30", "2-Methylpiperazine free NH (N30)"),
    ("9BGA", 1.41, "X-ray", "2025-03-19", "KRAS G12C + Daraxonrasib (A1AHB) + CypA",      "Pan-RAS ON Tri-Complex","A1AHB", "A", ("D",),          "CypA",  "D", "C39", "N-methylpiperazine methyl (C39)"),
    ("9AX6", 1.65, "X-ray", "2024-04-17", "KRAS G12D + Daraxonrasib (A1AHB) + CypA",      "Pan-RAS ON Tri-Complex","A1AHB", "A", ("D",),          "CypA",  "D", "C39", "N-methylpiperazine methyl (C39)"),
    ("9BFX", 1.40, "X-ray", "2025-03-05", "KRAS G12C + Elironrasib (A1AOD) + CypA",       "G12C ON Tri-Complex",   "A1AOD", "A", ("D",),          "CypA",  "A", "C18", "Dimethylamino N-methyl (C18)"),
    ("9RKC", 2.19, "X-ray", "2025-11-12", "KRAS G12D + ACBI4 (A1JHI) + pVHL:EloC:EloB",   "VHL PROTAC Ternary (KRAS(ON) Design; GDP Crystal)", "A1JHI", "D", ("C", "B", "A"), "pVHL",  "D", "C45", "Diazepane-linker junction (C45)"),
]

# Key Switch-II pocket & clinical resistance residues on canonical KRAS (P01116)
KEY_RES = [
    (12, "Pos12"),
    (62, "E62"),
    (68, "R68"),
    (69, "D69"),
    (95, "H95"),
    (96, "Y96"),
    (99, "Q99"),
]

BB_ATOMS = {"N", "CA", "C", "O", "OXT"}


def main():
    summary_rows = []
    lysine_csv_rows = []

    for pid, res_a, method, rel_dt, desc, mod, ccd, kras_ch, partner_chs, partner_lbl, lig_ch, exit_nm, exit_desc in STRUCTURES:
        cif_p = download_cif(pid)
        prot, lig = parse_cif_complex(cif_p, ccd, kras_ch, partner_chs, lig_ch)
        assert lig, f"Ligand {ccd} not found in {pid}"

        kras_atoms = [a for a in prot if a[0] == kras_ch]
        partner_atoms = [a for a in prot if a[0] in partner_chs]

        comp_pool = [(x, VDW.get(e, 1.70) + PROBE) for _, _, _, _, e, x in prot] + [
            (x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig
        ]
        kras_only_pool = [(x, VDW.get(e, 1.70) + PROBE) for _, _, _, _, e, x in kras_atoms] + [
            (x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig
        ]
        lig_pool = [(x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig]
        n_prot = len(prot)
        n_kras = len(kras_atoms)

        # Verify canonical KRAS residue identity & heavy-atom minimum distance to ligand
        res_dists = {}
        res_names = {}
        for rnum, rlbl in KEY_RES:
            ra = [a for a in kras_atoms if a[2] == rnum]
            if ra:
                res_dists[rlbl] = round(min(dist(la[2], r[5]) for la in lig for r in ra), 2)
                res_names[rlbl] = ra[0][1]
            else:
                res_dists[rlbl] = ""
                res_names[rlbl] = "MISS"

        # Compute full-complex AND KRAS-only (partner-ablated) SASA for every ligand heavy atom
        lig_sasa_map = {}
        lig_sasa_kras_map = {}
        for i, (anm, el, xyz) in enumerate(lig):
            sc = sasa_atom(xyz, el, comp_pool, n_prot + i)
            sc_kras = sasa_atom(xyz, el, kras_only_pool, n_kras + i)
            sf = sasa_atom(xyz, el, lig_pool, i)
            lig_sasa_map[anm] = (sc, sf, 100.0 * sc / sf if sf > 0 else 0.0)
            lig_sasa_kras_map[anm] = (sc_kras, sf, 100.0 * sc_kras / sf if sf > 0 else 0.0)

        tot_lig_sc = sum(v[0] for v in lig_sasa_map.values())
        tot_lig_sc_kras = sum(v[0] for v in lig_sasa_kras_map.values())
        tot_lig_sf = sum(v[1] for v in lig_sasa_map.values())
        tot_pct = 100.0 * tot_lig_sc / tot_lig_sf if tot_lig_sf else 0.0
        tot_pct_kras = 100.0 * tot_lig_sc_kras / tot_lig_sf if tot_lig_sf else 0.0
        partner_burial_A2 = max(0.0, tot_lig_sc_kras - tot_lig_sc)
        complex_buried_A2 = max(0.0, tot_lig_sf - tot_lig_sc)
        partner_burial_pct_free = 100.0 * partner_burial_A2 / tot_lig_sf if tot_lig_sf else 0.0
        partner_burial_pct_complex_buried = 100.0 * partner_burial_A2 / complex_buried_A2 if complex_buried_A2 else 0.0

        ex_list = [a for a in lig if a[0] == exit_nm]
        assert ex_list, f"Exit atom {exit_nm} missing from {pid}/{ccd}"
        ex_atom = ex_list[0]
        ex_sc, ex_sf, ex_pct = lig_sasa_map[exit_nm]
        ex_sc_kras, _, ex_pct_kras = lig_sasa_kras_map[exit_nm]

        # Audit ALL surface lysines (KRAS + partner CypA/pVHL) within 30 A of exit atom
        lys_groups = defaultdict(list)
        for idx, (ch, comp, rnum, anm, el, xyz) in enumerate(prot):
            if comp == "LYS":
                lys_groups[(ch, rnum)].append((idx, anm, el, xyz))

        kras_exp_lys = []
        partner_exp_lys = []
        for (ch, rnum), atoms in sorted(lys_groups.items()):
            nz = [a for a in atoms if a[1] == "NZ"]
            if not nz:
                continue
            d_ex = dist(ex_atom[2], nz[0][3])
            if d_ex > 30.0:
                continue
            sc_sasa = sum(sasa_atom(xyz, el, comp_pool, idx) for idx, anm, el, xyz in atoms if anm not in BB_ATOMS)
            sub_lbl = "KRAS" if ch == kras_ch else partner_lbl
            is_exp = sc_sasa >= 40.0
            lysine_csv_rows.append({
                "pdb_id": pid,
                "modality": mod,
                "ligand_ccd": ccd,
                "exit_atom": exit_nm,
                "subunit": sub_lbl,
                "chain": ch,
                "resnum": rnum,
                "label": f"{sub_lbl} K{rnum}",
                "dist_to_exit_A": round(d_ex, 2),
                "sc_sasa_A2": round(sc_sasa, 2),
                "exposed_ge40": int(is_exp),
            })
            if is_exp:
                rec = (round(d_ex, 2), rnum, round(sc_sasa, 1))
                if sub_lbl == "KRAS":
                    kras_exp_lys.append(rec)
                else:
                    partner_exp_lys.append(rec)

        kras_exp_lys.sort()
        partner_exp_lys.sort()
        nearest_kras = f"K{kras_exp_lys[0][1]} ({kras_exp_lys[0][0]:.2f} A; {kras_exp_lys[0][2]:.1f} A^2)" if kras_exp_lys else "None"
        top_kras_str = "; ".join(f"K{r}({d:.1f}A)" for d, r, _ in kras_exp_lys[:5])
        top_part_str = "; ".join(f"K{r}({d:.1f}A)" for d, r, _ in partner_exp_lys[:4]) if partner_exp_lys else "None"

        row = {
            "pdb_id": pid,
            "resolution_A": res_a,
            "method": method,
            "release_date": rel_dt,
            "complex_desc": desc,
            "modality": mod,
            "ligand_ccd": ccd,
            "kras_chain": kras_ch,
            "partner_label": partner_lbl,
            "partner_chains": "+".join(partner_chs) if partner_chs else "None",
            "pos12_res": res_names["Pos12"],
            "d_Pos12_A": res_dists["Pos12"],
            "d_E62_A": res_dists["E62"],
            "pos68_res": res_names["R68"],
            "d_Pos68_A": res_dists["R68"],
            "d_D69_A": res_dists["D69"],
            "d_H95_A": res_dists["H95"],
            "pos96_res": res_names["Y96"],
            "d_Pos96_A": res_dists["Y96"],
            "d_Q99_A": res_dists["Q99"],
            "lig_sasa_complex_A2": round(tot_lig_sc, 1),
            "lig_sasa_kras_only_A2": round(tot_lig_sc_kras, 1),
            "lig_sasa_free_A2": round(tot_lig_sf, 1),
            "lig_pct_exposed_complex": round(tot_pct, 1),
            "lig_pct_exposed_kras_only": round(tot_pct_kras, 1),
            "partner_burial_pp_free_sasa": round(partner_burial_pct_free, 1),
            "partner_burial_pct_complex_buried": round(partner_burial_pct_complex_buried, 1),
            "exit_atom": exit_nm,
            "exit_moiety": exit_desc,
            "exit_sasa_complex_A2": round(ex_sc, 2),
            "exit_sasa_free_A2": round(ex_sf, 2),
            "exit_pct_exposed": round(ex_pct, 1),
            "exit_pct_exposed_kras_only": round(ex_pct_kras, 1),
            "n_kras_exposed_lys_30A": len(kras_exp_lys),
            "n_partner_exposed_lys_30A": len(partner_exp_lys),
            "nearest_kras_exposed_lys": nearest_kras,
            "top_kras_exposed_lys": top_kras_str,
            "top_partner_exposed_lys": top_part_str,
        }
        summary_rows.append(row)
        print(
            f"{pid} ({res_a:.2f}A, {ccd:5s}) | Pos12({row['pos12_res']})={row['d_Pos12_A']}A "
            f"R68({row['pos68_res']})={row['d_Pos68_A']}A H95={row['d_H95_A']}A Y96({row['pos96_res']})={row['d_Pos96_A']}A | "
            f"Exit {exit_nm:3s}={ex_pct:5.1f}% (KRAS-only={ex_pct_kras:5.1f}%) | "
            f"LigExp={tot_pct:4.1f}% (KRAS-only={tot_pct_kras:4.1f}%) | "
            f"Lys(KRAS={len(kras_exp_lys)}, {partner_lbl}={len(partner_exp_lys)}) | {nearest_kras}"
        )

    sum_csv = BASE_DIR / "kras_pdb_sasa_summary.csv"
    with open(sum_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    lys_csv = BASE_DIR / "kras_pdb_lysines.csv"
    with open(lys_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(lysine_csv_rows[0].keys()))
        w.writeheader()
        w.writerows(lysine_csv_rows)

    print(f"\nSaved {len(summary_rows)} structures to {sum_csv}")
    print(f"Saved {len(lysine_csv_rows)} lysine records to {lys_csv}")


if __name__ == "__main__":
    main()
