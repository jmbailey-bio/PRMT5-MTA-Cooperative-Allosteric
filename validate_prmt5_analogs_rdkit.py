#!/usr/bin/env python3
"""Benchmark Physicochemical / Pfizer CNS-MPO Audit & 8 Unsynthesized 3D-Validated Analogs.

1. Fetches canonical ligand SMILES from RCSB CCD for all 14 co-crystallized PRMT5 inhibitors,
   normalizing protonation to neutral parent species, and computes exact RDKit descriptors
   (MW, cLogP, cLogD7.4 proxy, TPSA, HBD_Lipinski, HBD_Wager, HBA, RotBonds, Fsp3, QED,
   strongest basic pKa proxy, exact Wager et al. 2010 6-parameter Pfizer CNS-MPO, PAINS,
   and Brenk structural alerts).
2. Validates 8 unsynthesized, unassayed, stereochemically explicit matched-pair analog
   hypotheses:
   - Series A (PRMT5-CNS-1..4), anchored on 1.95 A PDB 9ZL4 (TNG456), targeting TNG456's
     polar-ceiling bottleneck (TPSA 117.0 A^2, Wager HBD 4).
   - Series B (PRMT5-TRI-1..4), anchored on 2.06 A PDB 9YD6 (GTA182), targeting GTA182's
     lipophilicity/MW bottleneck (cLogP 4.38, MW 458.4 Da).
3. Performs an MCS-tethered MMFF94s coordinate-relaxation control on crystallographic
   parents (100% heavy-atom MCS tethering validates force-field geometry preservation,
   not unbiased pose redocking) + MCS-constrained ETKDGv3 3D conformer generation
   (24 conformers/analog) + MMFF94s minimization + Kabsch MCS superposition onto the
   crystallographic parent ligand inside the rigid PRMT5:MTA pocket, checking:
   - Zero heavy-atom clashes (< 2.50 A) against rigid PRMT5 + MTA,
   - Preserved direct steric rejection of superposed 7S1P (2.21 A) and 9MGQ (1.85 A) SFG.NE,
   - Zero PAINS and zero Brenk alerts, exact CIP stereocenter verification,
   - Properly typed uncalibrated static rigid-receptor Vina-style contact proxy (a.u.):
     typing C_H (carbon bonded only to C/H) vs C_P (polar carbon bonded to heteroatom),
     excluding F from hydrophobic atoms, and counting H-bonds strictly between genuine
     HBD and HBA heavy atoms (never acceptor-acceptor or donor-donor).

Outputs:
  - prmt5_benchmarks_rdkit.csv
  - prmt5_analogs_rdkit.csv
  - prmt5_rdkit_3d_audit.json
"""

from __future__ import annotations

import csv
import json
import math
import shlex
import time
from pathlib import Path
from typing import Any

import numpy as np
import requests
from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, FilterCatalog, Lipinski, QED, rdFMCS, rdMolDescriptors

ROOT = Path(__file__).resolve().parent
CACHE_DIR = ROOT / ".cache"
PDB_CACHE = CACHE_DIR / "pdb"
CCD_CACHE = CACHE_DIR / "ccd"
PDB_CACHE.mkdir(parents=True, exist_ok=True)
CCD_CACHE.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "PRMT5-RDKit-Audit/1.0 (Academic Research)"}

BENCHMARKS: list[dict[str, str]] = [
    {"pdb_id": "9YD6", "drug_name": "GTA182", "lig_id": "A1CUT", "mechanism": "MTA-cooperative", "cns_class": "CNS-active"},
    {"pdb_id": "9T43", "drug_name": "AZD3470", "lig_id": "A1JTI", "mechanism": "MTA-cooperative", "cns_class": "Peripheral"},
    {"pdb_id": "9ZL4", "drug_name": "TNG456", "lig_id": "A1C4I", "mechanism": "MTA-cooperative", "cns_class": "CNS-active"},
    {"pdb_id": "9ZL3", "drug_name": "Tango Cpd 18", "lig_id": "A1C37", "mechanism": "MTA-cooperative", "cns_class": "CNS-active"},
    {"pdb_id": "9PXZ", "drug_name": "Gilead tertiary amide Cpd 6", "lig_id": "A1CMW", "mechanism": "MTA-cooperative", "cns_class": "Discovery"},
    {"pdb_id": "9PY0", "drug_name": "Bis-acyl hydrazide Cpd 12", "lig_id": "A1CMZ", "mechanism": "MTA-cooperative", "cns_class": "Discovery"},
    {"pdb_id": "9N3R", "drug_name": "TNG462", "lig_id": "A1BV0", "mechanism": "MTA-cooperative", "cns_class": "Peripheral"},
    {"pdb_id": "8VEY", "drug_name": "TNG908", "lig_id": "A1AAV", "mechanism": "MTA-cooperative", "cns_class": "CNS-active"},
    {"pdb_id": "9C10", "drug_name": "AMG 193", "lig_id": "A1ATH", "mechanism": "MTA-cooperative", "cns_class": "Peripheral"},
    {"pdb_id": "9MRE", "drug_name": "AM-9747", "lig_id": "A1BQW", "mechanism": "MTA-cooperative", "cns_class": "Peripheral"},
    {"pdb_id": "7S1S", "drug_name": "MRTX1719 (BMS-986504)", "lig_id": "85K", "mechanism": "MTA-cooperative", "cns_class": "Peripheral"},
    {"pdb_id": "9EYX", "drug_name": "AZ-PRMT5i-1 (Cpd 28)", "lig_id": "A1H73", "mechanism": "MTA-cooperative", "cns_class": "Peripheral"},
    {"pdb_id": "9MGL", "drug_name": "GSK3326595", "lig_id": "A1BLM", "mechanism": "SAM-cooperative", "cns_class": "Peripheral"},
    {"pdb_id": "9MGQ", "drug_name": "GSK Cpd 47", "lig_id": "A1BLG", "mechanism": "SAM-cooperative", "cns_class": "Discovery"},
]

ANALOG_HYPOTHESES: list[dict[str, str]] = [
    # Series A: anchored on 1.95 A 9ZL4 (TNG456) — oxamide-to-glycinamide bioisosteres
    # resolving TPSA 117.0 A^2, Wager HBD 4, and Brenk diketo_group alert
    {
        "analog_id": "PRMT5-CNS-1",
        "series": "Series A (9ZL4 TNG456)",
        "parent_pdb": "9ZL4",
        "parent_drug": "TNG456",
        "parent_lig_id": "A1C4I",
        "modification": "Glycinamide + isothiazolopyridine + 4-F-phenyl (-1 HBD, -32.9 A^2 TPSA, Brenk=0)",
        "smiles": "C[C@H](c1ccc(cc1)F)N(C)C(=O)CNc2cnc(c3c2snc3)N",
    },
    {
        "analog_id": "PRMT5-CNS-2",
        "series": "Series A (9ZL4 TNG456)",
        "parent_pdb": "9ZL4",
        "parent_drug": "TNG456",
        "parent_lig_id": "A1C4I",
        "modification": "Glycinamide + 5-Me-2-aminopyridine + 5-CF3-pyridin-2-yl (-1 HBD, -32.9 A^2 TPSA)",
        "smiles": "C[C@H](c1ccc(cn1)C(F)(F)F)N(C)C(=O)CNc2cnc(c(c2)C)N",
    },
    {
        "analog_id": "PRMT5-CNS-3",
        "series": "Series A (9ZL4 TNG456)",
        "parent_pdb": "9ZL4",
        "parent_drug": "TNG456",
        "parent_lig_id": "A1C4I",
        "modification": "Glycinamide + pyrazolopyridine core + 4-F-phenyl (-17.1 A^2 TPSA, -64 Da, Brenk=0)",
        "smiles": "C[C@H](c1ccc(cc1)F)N(C)C(=O)CNc2cnc(c3c2[nH]nc3)N",
    },
    {
        "analog_id": "PRMT5-CNS-4",
        "series": "Series A (9ZL4 TNG456)",
        "parent_pdb": "9ZL4",
        "parent_drug": "TNG456",
        "parent_lig_id": "A1C4I",
        "modification": "Glycinamide + 5-Me-2-aminopyridine + 4-CHF2-phenyl (-1 HBD, -45.8 A^2 TPSA)",
        "smiles": "C[C@H](c1ccc(cc1)C(F)F)N(C)C(=O)CNc2cnc(c(c2)C)N",
    },
    # Series B: anchored on 2.06 A 9YD6 (GTA182) — lipophilicity/MW-trimmed tricyclic amides
    # resolving GTA182 cLogP 4.38 & MW 458.4 Da ceiling while preserving rigid amide core
    {
        "analog_id": "PRMT5-TRI-1",
        "series": "Series B (9YD6 GTA182)",
        "parent_pdb": "9YD6",
        "parent_drug": "GTA182",
        "parent_lig_id": "A1CUT",
        "modification": "N-methyl amide + 5-F-pyridin-2-yl (-76 Da, -1.41 cLogP, TPSA 89.4 A^2)",
        "smiles": "C[C@H](c1ccc(cn1)F)N(C)C(=O)c2cc3c(cc2F)nc(c4n3cnc4)N",
    },
    {
        "analog_id": "PRMT5-TRI-2",
        "series": "Series B (9YD6 GTA182)",
        "parent_pdb": "9YD6",
        "parent_drug": "GTA182",
        "parent_lig_id": "A1CUT",
        "modification": "N-methyl amide + 5-Me-pyridin-2-yl (-80 Da, -1.24 cLogP, TPSA 89.4 A^2)",
        "smiles": "C[C@H](c1ccc(cn1)C)N(C)C(=O)c2cc3c(cc2F)nc(c4n3cnc4)N",
    },
    {
        "analog_id": "PRMT5-TRI-3",
        "series": "Series B (9YD6 GTA182)",
        "parent_pdb": "9YD6",
        "parent_drug": "GTA182",
        "parent_lig_id": "A1CUT",
        "modification": "N-methyl amide + 5-OMe-pyridin-2-yl (-64 Da, -1.54 cLogP, TPSA 98.6 A^2)",
        "smiles": "C[C@H](c1ccc(cn1)OC)N(C)C(=O)c2cc3c(cc2F)nc(c4n3cnc4)N",
    },
    {
        "analog_id": "PRMT5-TRI-4",
        "series": "Series B (9YD6 GTA182)",
        "parent_pdb": "9YD6",
        "parent_drug": "GTA182",
        "parent_lig_id": "A1CUT",
        "modification": "Des-fluoro tricyclic + N-methyl + 5-CHF2-pyrimidin-2-yl (-61 Da, -1.35 cLogP)",
        "smiles": "C[C@H](c1ncc(cn1)C(F)F)N(C)C(=O)c2cc3c(cc2)nc(c4n3cnc4)N",
    },
]

# AutoDock Vina empirical radii & weights (Trott & Olson 2010) used as an uncalibrated
# static rigid-receptor contact proxy (arbitrary units, NOT docking free energy)
XS_RADII = {"C": 1.90, "N": 1.80, "O": 1.70, "S": 2.00, "P": 2.10, "F": 1.50, "CL": 1.80, "BR": 2.00, "I": 2.20}
W_G1, W_G2, W_REP, W_HYD, W_HB, W_ROT = -0.035579, -0.005156, 0.840245, -0.035069, -0.587439, 0.05846
SFG_TAIL_9_ATOMS = ["CD", "NE", "CG", "CB", "CA", "N", "C", "O", "OXT"]

# Canonical pH 7.4 receptor heavy-atom typing for standard amino acids + MTA cofactor:
#   - C_H: carbon bonded exclusively to carbon/hydrogen (never bonded to N/O/S/P/halogens)
#   - HBD: genuine hydrogen-bond donor heavy atom (at least 1 polar N-H or O-H)
#   - HBA: genuine hydrogen-bond acceptor heavy atom (available lone pair on N or O)
_PROT_CH_ATOMS: dict[str, set[str]] = {
    "ALA": {"CB"},
    "ARG": {"CB", "CG"},
    "ASN": {"CB"},
    "ASP": {"CB"},
    "CYS": set(),
    "GLN": {"CB", "CG"},
    "GLU": {"CB", "CG"},
    "GLY": set(),
    "HIS": {"CB"},
    "ILE": {"CB", "CG1", "CG2", "CD1"},
    "LEU": {"CB", "CG", "CD1", "CD2"},
    "LYS": {"CB", "CG", "CD"},
    "MET": {"CB"},
    "PHE": {"CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "PRO": {"CB", "CG"},
    "SER": set(),
    "THR": {"CG2"},
    "TRP": {"CB", "CG", "CD2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"CB", "CG", "CD1", "CD2", "CE1", "CE2"},
    "VAL": {"CB", "CG1", "CG2"},
}
_PROT_SIDECHAIN_HBD: dict[str, set[str]] = {
    "ARG": {"NE", "NH1", "NH2"},
    "ASN": {"ND2"},
    "GLN": {"NE2"},
    "HIS": {"ND1", "NE2"},
    "LYS": {"NZ"},
    "SER": {"OG"},
    "THR": {"OG1"},
    "TRP": {"NE1"},
    "TYR": {"OH"},
}
_PROT_SIDECHAIN_HBA: dict[str, set[str]] = {
    "ASN": {"OD1"},
    "ASP": {"OD1", "OD2"},
    "GLN": {"OE1"},
    "GLU": {"OE1", "OE2"},
    "HIS": {"ND1", "NE2"},
    "SER": {"OG"},
    "THR": {"OG1"},
    "TYR": {"OH"},
}
# MTA: all carbons are bonded to N, O, or S5' (all C_P -> 0 C_H atoms)
_MTA_HBD = {"N6", "O2'", "O3'"}
_MTA_HBA = {"N1", "N3", "N7", "O2'", "O3'", "O4'"}


def type_receptor_atoms(rec_atoms: list[dict[str, Any]]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return boolean arrays (is_hyd, is_hbd, is_hba) for rigid PRMT5 + MTA heavy atoms."""
    n = len(rec_atoms)
    is_hyd = np.zeros(n, dtype=bool)
    is_hbd = np.zeros(n, dtype=bool)
    is_hba = np.zeros(n, dtype=bool)
    for i, a in enumerate(rec_atoms):
        comp = a["comp_id"]
        aid = a["atom_id"]
        el = a["element"]
        if comp == "MTA":
            is_hbd[i] = aid in _MTA_HBD
            is_hba[i] = aid in _MTA_HBA
            continue
        if el == "C":
            is_hyd[i] = aid in _PROT_CH_ATOMS.get(comp, set())
        elif el in ("CL", "BR", "I"):
            is_hyd[i] = True
        elif el == "N":
            if aid == "N":
                is_hbd[i] = (comp != "PRO")
            else:
                is_hbd[i] = aid in _PROT_SIDECHAIN_HBD.get(comp, set())
                is_hba[i] = aid in _PROT_SIDECHAIN_HBA.get(comp, set())
        elif el == "O":
            if aid in ("O", "OXT"):
                is_hba[i] = True
            else:
                is_hbd[i] = aid in _PROT_SIDECHAIN_HBD.get(comp, set())
                is_hba[i] = aid in _PROT_SIDECHAIN_HBA.get(comp, set())
    return is_hyd, is_hbd, is_hba


def type_ligand_heavy_atoms(mol: Chem.Mol, heavy_indices: list[int]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact Vina/X-Score typing for ligand heavy atoms (C_H vs C_P, F excluded from hyd, true HBD/HBA)."""
    n = len(heavy_indices)
    is_hyd = np.zeros(n, dtype=bool)
    is_hbd = np.zeros(n, dtype=bool)
    is_hba = np.zeros(n, dtype=bool)
    for k, idx in enumerate(heavy_indices):
        atom = mol.GetAtomWithIdx(idx)
        z = atom.GetAtomicNum()
        fc = atom.GetFormalCharge()
        heavy_nbs = [nb for nb in atom.GetNeighbors() if nb.GetAtomicNum() > 1]
        if z == 6:
            # C_H iff bonded ONLY to carbon/hydrogen (no heteroatom neighbor)
            is_hyd[k] = all(nb.GetAtomicNum() == 6 for nb in heavy_nbs)
        elif z in (17, 35, 53):  # Cl, Br, I (F explicitly excluded from hydrophobic)
            is_hyd[k] = True
        elif z == 8:  # Oxygen
            tot_h = atom.GetTotalNumHs(includeNeighbors=True)
            is_hbd[k] = tot_h >= 1
            is_hba[k] = fc <= 0
        elif z == 7:  # Nitrogen
            tot_h = atom.GetTotalNumHs(includeNeighbors=True)
            is_hbd[k] = tot_h >= 1
            # True HBA nitrogen: neutral/anionic N excluding amide/sulfonamide N, pyrrole-like [nH],
            # and resonance-delocalized exocyclic arylamine conjugated into azaheterocycle ring
            is_amide = any(
                nb.GetAtomicNum() in (6, 16)
                and any(
                    b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(nb).GetAtomicNum() == 8
                    for b in nb.GetBonds()
                )
                for nb in heavy_nbs
            )
            if fc > 0 or is_amide:
                is_hba[k] = False
            elif atom.GetIsAromatic():
                # Aromatic ring pyridine/pyrimidine/isothiazole-type N (H0, degree 2) is HBA; [nH] is donor-only
                is_hba[k] = (tot_h == 0) and (len(heavy_nbs) == 2)
            else:
                # Sp3 amine (aliphatic or aniline/aminopyridine): aliphatic amine is HBA;
                # sp2-conjugated aryl-NH2/NH lone pair is delocalized into aromatic ring (donor-only in Vina)
                has_arom_nb = any(nb.GetIsAromatic() for nb in heavy_nbs)
                is_hba[k] = not has_arom_nb
    return is_hyd, is_hbd, is_hba


def fetch_cached(url: str, cache_path: Path) -> str:
    if cache_path.exists() and cache_path.stat().st_size > 0:
        return cache_path.read_text(encoding="utf-8")
    r = requests.get(url, headers=HEADERS, timeout=45)
    r.raise_for_status()
    cache_path.write_text(r.text, encoding="utf-8")
    time.sleep(0.1)
    return r.text


def get_ccd_smiles(lig_id: str) -> str:
    raw = fetch_cached(f"https://data.rcsb.org/rest/v1/core/chemcomp/{lig_id}", CCD_CACHE / f"{lig_id}.json")
    data = json.loads(raw)
    for desc in data.get("pdbx_chem_comp_descriptor", []):
        if desc.get("type") == "SMILES_CANONICAL" and desc.get("program") == "OpenEye OEToolkits":
            return desc["descriptor"].replace("[NH3+]", "N")
    for desc in data.get("pdbx_chem_comp_descriptor", []):
        if "SMILES" in desc.get("type", ""):
            return desc["descriptor"].replace("[NH3+]", "N")
    raise ValueError(f"No SMILES found for CCD {lig_id}")


def build_filter_catalogs() -> tuple[FilterCatalog.FilterCatalog, FilterCatalog.FilterCatalog]:
    p_params = FilterCatalog.FilterCatalogParams()
    p_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    b_params = FilterCatalog.FilterCatalogParams()
    b_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    return FilterCatalog.FilterCatalog(p_params), FilterCatalog.FilterCatalog(b_params)


PAINS_CAT, BRENK_CAT = build_filter_catalogs()

# Transparent SMARTS-based strongest basic center pKa proxy for Wager et al. (2010) CNS-MPO:
_ALIPH_AMINE = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=C);!$(N#C)]")
_AMINO_AZAHET = Chem.MolFromSmarts("[NX3;H2]c1ncccc1")
_AMINO_QUIN_FUSED = Chem.MolFromSmarts("[NX3;H2]c(n)c")


def estimate_basic_pka(mol: Chem.Mol) -> float:
    """Rule-based strongest basic pKa proxy (aliphatic amine ~9.2, 2-aminoazaheterocycle ~6.8, neutral <=5.5)."""
    if mol.HasSubstructMatch(_ALIPH_AMINE):
        return 9.2
    if mol.HasSubstructMatch(_AMINO_AZAHET) or mol.HasSubstructMatch(_AMINO_QUIN_FUSED):
        return 6.8
    return 5.5


def compute_rdkit_props(smiles: str) -> dict[str, Any]:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    can_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    mw = float(Descriptors.MolWt(mol))
    clogp = float(Crippen.MolLogP(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    hbd_lip = int(Lipinski.NumHDonors(mol))
    hbd_wager = int(sum(a.GetTotalNumHs() for a in mol.GetAtoms() if a.GetAtomicNum() in (7, 8)))
    hba = int(Lipinski.NumHAcceptors(mol))
    rot = int(Lipinski.NumRotatableBonds(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    qed = float(QED.qed(mol))
    pka = estimate_basic_pka(mol)
    clogd = clogp - math.log10(1.0 + 10.0 ** (pka - 7.4))

    def lin_desc(x: float, lo: float, hi: float) -> float:
        if x <= lo:
            return 1.0
        if x >= hi:
            return 0.0
        return (hi - x) / (hi - lo)

    def tpsa_func(x: float) -> float:
        if x <= 20.0:
            return 0.0
        if x < 40.0:
            return (x - 20.0) / 20.0
        if x <= 90.0:
            return 1.0
        if x < 120.0:
            return (120.0 - x) / 30.0
        return 0.0

    # Exact Wager et al. (2010) ACS Chem. Neurosci. 6-parameter desirability sum (0.0-6.0)
    mpo = (
        lin_desc(mw, 360.0, 500.0)
        + lin_desc(clogp, 3.0, 5.0)
        + lin_desc(clogd, 2.0, 4.0)
        + tpsa_func(tpsa)
        + lin_desc(float(hbd_wager), 0.5, 3.5)
        + lin_desc(pka, 8.0, 10.0)
    )
    pains_hits = PAINS_CAT.GetMatches(mol)
    brenk_hits = BRENK_CAT.GetMatches(mol)
    pains = len(pains_hits)
    brenk = len(brenk_hits)
    brenk_names = ";".join(sorted({m.GetDescription() for m in brenk_hits})) if brenk_hits else "None"
    chiral = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    cip_str = ";".join(f"{idx}:{cfg}" for idx, cfg in chiral) if chiral else "Achiral"
    return {
        "canonical_smiles": can_smi,
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "mw": round(mw, 2),
        "clogp": round(clogp, 2),
        "clogd74_proxy": round(clogd, 2),
        "tpsa": round(tpsa, 2),
        "hbd_lipinski": hbd_lip,
        "hbd_wager": hbd_wager,
        "hba": hba,
        "rot_bonds": rot,
        "fsp3": round(fsp3, 3),
        "qed": round(qed, 3),
        "pka_proxy": round(pka, 1),
        "cns_mpo": round(mpo, 2),
        "pains_alerts": pains,
        "brenk_alerts": brenk,
        "brenk_alert_names": brenk_names,
        "stereocenters_cip": cip_str,
    }


def parse_cif_atoms(path: Path) -> list[dict[str, Any]]:
    cols: list[str] = []
    atoms: list[dict[str, Any]] = []
    in_loop = False
    reading = False
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if s == "loop_":
                in_loop = True; cols = []; reading = False; continue
            if in_loop and s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1]); reading = True; continue
            if reading:
                if not s or s.startswith("#") or s.startswith("_") or s == "loop_":
                    break
                parts = shlex.split(s) if ("'" in s or '"' in s) else s.split()
                if len(parts) < len(cols):
                    continue
                row = dict(zip(cols, parts))
                el = row.get("type_symbol", "").strip().upper()
                if el in ("H", "D"):
                    continue
                if row.get("label_alt_id", ".") not in (".", "?", "A"):
                    continue
                comp = row.get("auth_comp_id", row.get("label_comp_id", "")).strip().upper()
                if comp in ("HOH", "WAT", "DOD"):
                    continue
                atoms.append(
                    {
                        "group": row["group_PDB"],
                        "atom_id": row.get("auth_atom_id", row.get("label_atom_id", "")).strip(),
                        "comp_id": comp,
                        "chain": row.get("auth_asym_id", row.get("label_asym_id", "")).strip(),
                        "seq_id": int(row["auth_seq_id"]) if row.get("auth_seq_id", "").lstrip("-").isdigit() else -1,
                        "element": el,
                        "coord": np.array([float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])], dtype=np.float64),
                    }
                )
    return atoms


def build_crystal_ligand_mol(pdb_id: str, lig_id: str, smiles: str) -> tuple[Chem.Mol, list[dict[str, Any]], dict[int, np.ndarray]]:
    """Build RDKit 3D Mol for the crystal ligand by matching CCD atom names + bond topology."""
    atoms = parse_cif_atoms(PDB_CACHE / f"{pdb_id}.cif")
    lig_atoms = [a for a in atoms if a["group"] == "HETATM" and a["chain"] == "A" and a["comp_id"] == lig_id]
    ccd_raw = json.loads((CCD_CACHE / f"{lig_id}.json").read_text(encoding="utf-8"))

    # Fetch CCD CIF to get exact atom_id bond connectivity
    ccd_cif = fetch_cached(f"https://files.rcsb.org/ligands/download/{lig_id}.cif", CCD_CACHE / f"{lig_id}.cif")
    # Parse _chem_comp_bond from CCD CIF
    bonds: list[tuple[str, str, str]] = []
    cols: list[str] = []
    in_loop = False
    reading = False
    for line in ccd_cif.splitlines():
        s = line.strip()
        if s == "loop_":
            in_loop = True; cols = []; reading = False; continue
        if in_loop and s.startswith("_chem_comp_bond."):
            cols.append(s.split(".", 1)[1]); reading = True; continue
        if reading:
            if not s or s.startswith("#") or s.startswith("_") or s == "loop_":
                break
            parts = shlex.split(s) if ("'" in s or '"' in s) else s.split()
            if len(parts) >= len(cols):
                row = dict(zip(cols, parts))
                bonds.append((row["atom_id_1"], row["atom_id_2"], row.get("value_order", "SING").upper()))

    # Build RWMol from crystal heavy atoms + CCD bonds, then assign bond orders from template SMILES
    rw = Chem.RWMol()
    name_to_idx: dict[str, int] = {}
    for a in lig_atoms:
        el = a["element"].capitalize()
        at = Chem.Atom(el)
        idx = rw.AddAtom(at)
        name_to_idx[a["atom_id"]] = idx

    bt_map = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE, "TRIP": Chem.BondType.TRIPLE, "AROM": Chem.BondType.AROMATIC}
    for a1, a2, order in bonds:
        if a1 in name_to_idx and a2 in name_to_idx:
            i1, i2 = name_to_idx[a1], name_to_idx[a2]
            if rw.GetBondBetweenAtoms(i1, i2) is None:
                rw.AddBond(i1, i2, bt_map.get(order, Chem.BondType.SINGLE))

    mol_raw = rw.GetMol()
    conf = Chem.Conformer(mol_raw.GetNumAtoms())
    for a in lig_atoms:
        idx = name_to_idx[a["atom_id"]]
        x, y, z = a["coord"]
        conf.SetAtomPosition(idx, (float(x), float(y), float(z)))
    mol_raw.AddConformer(conf, assignId=True)

    template = Chem.MolFromSmiles(smiles)
    mol_3d = AllChem.AssignBondOrdersFromTemplate(template, mol_raw)
    ca_map = {a["seq_id"]: a["coord"] for a in atoms if a["group"] == "ATOM" and a["chain"] == "A" and a["atom_id"] == "CA"}
    return mol_3d, atoms, ca_map


def kabsch_align(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    cP, cQ = P.mean(axis=0), Q.mean(axis=0)
    H = (P - cP).T @ (Q - cQ)
    U, _, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1.0
        R = Vt.T @ U.T
    return R, cQ - cP @ R.T


def typed_vina_style_proxy_score(
    lig_coords: np.ndarray,
    lig_elements: list[str],
    lig_hyd: np.ndarray,
    lig_hbd: np.ndarray,
    lig_hba: np.ndarray,
    rec_coords: np.ndarray,
    rec_elements: list[str],
    rec_hyd: np.ndarray,
    rec_hbd: np.ndarray,
    rec_hba: np.ndarray,
    n_rot: int,
) -> float:
    """Uncalibrated typed Vina-style empirical static rigid-receptor contact proxy (a.u.).

    Uses Trott & Olson (2010) 5-term functional form with explicit X-Score heavy-atom typing:
      - Hydrophobic pairs: strictly C_H/Cl/Br/I vs C_H/Cl/Br/I (C_P polar carbons and F excluded).
      - Hydrogen-bond pairs: strictly (Lig_HBD & Rec_HBA) | (Lig_HBA & Rec_HBD) (never A-A or D-D).
    Note: Uncalibrated static contact score in arbitrary units (NOT AutoDock Vina docking and
    NOT calibrated binding free energy).
    """
    dmat = np.linalg.norm(lig_coords[:, None, :] - rec_coords[None, :, :], axis=2)
    l_rad = np.array([XS_RADII.get(e, 1.90) for e in lig_elements])
    r_rad = np.array([XS_RADII.get(e, 1.90) for e in rec_elements])
    mask = (dmat <= 8.0) & (dmat > 1e-4)
    ii, jj = np.where(mask)
    if len(ii) == 0:
        return 0.0
    d = dmat[ii, jj]
    ds = d - (l_rad[ii] + r_rad[jj])
    g1 = np.exp(-((ds / 0.5) ** 2))
    g2 = np.exp(-(((ds - 3.0) / 2.0) ** 2))
    rep = np.where(ds < 0.0, ds * ds, 0.0)

    is_hyd = lig_hyd[ii] & rec_hyd[jj]
    hyd = np.where(is_hyd, np.where(ds <= 0.5, 1.0, np.where(ds < 1.5, 1.5 - ds, 0.0)), 0.0)

    is_hb = (lig_hbd[ii] & rec_hba[jj]) | (lig_hba[ii] & rec_hbd[jj])
    hb = np.where(is_hb, np.where(ds <= -0.7, 1.0, np.where(ds < 0.0, -ds / 0.7, 0.0)), 0.0)

    raw = float(np.sum(W_G1 * g1 + W_G2 * g2 + W_REP * rep + W_HYD * hyd + W_HB * hb))
    return round(raw / (1.0 + W_ROT * max(0, n_rot)), 3)


def fit_analog_in_pocket(
    analog_smi: str,
    parent_mol_3d: Chem.Mol,
    rec_coords: np.ndarray,
    rec_elements: list[str],
    rec_hyd: np.ndarray,
    rec_hbd: np.ndarray,
    rec_hba: np.ndarray,
    lys333_nz_coord: np.ndarray,
    R_7s1p: np.ndarray,
    t_7s1p: np.ndarray,
    sfg_7s1p_tail9: np.ndarray,
    sfg_7s1p_ne: np.ndarray,
    R_9mgq: np.ndarray,
    t_9mgq: np.ndarray,
    sfg_9mgq_tail9: np.ndarray,
    sfg_9mgq_ne: np.ndarray,
    n_confs: int = 24,
    seed: int = 2026,
) -> dict[str, Any]:
    """MCS-constrained ETKDGv3 + MMFF94s + rigid-pocket Kabsch superposition & typed proxy scoring."""
    mol = Chem.MolFromSmiles(analog_smi)
    if mol is None:
        raise ValueError(f"Invalid analog SMILES: {analog_smi}")
    n_rot = int(Lipinski.NumRotatableBonds(mol))

    mcs = rdFMCS.FindMCS(
        [parent_mol_3d, mol],
        ringMatchesRingOnly=True,
        completeRingsOnly=False,
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareOrder,
        timeout=10,
    )
    mcs_mol = Chem.MolFromSmarts(mcs.smartsString)
    parent_match = parent_mol_3d.GetSubstructMatch(mcs_mol)
    analog_match = mol.GetSubstructMatch(mcs_mol)
    assert len(parent_match) >= 12 and len(parent_match) == len(analog_match), f"Weak MCS match: {len(parent_match)}"

    p_conf = parent_mol_3d.GetConformer()
    coord_map = {a_idx: p_conf.GetAtomPosition(p_idx) for p_idx, a_idx in zip(parent_match, analog_match)}
    p_mcs_coords = np.array(
        [[p_conf.GetAtomPosition(p_idx).x, p_conf.GetAtomPosition(p_idx).y, p_conf.GetAtomPosition(p_idx).z]
         for p_idx in parent_match],
        dtype=np.float64,
    )

    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.useRandomCoords = True
    params.SetCoordMap(coord_map)
    cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=n_confs, params=params))
    if not cids:
        params2 = AllChem.ETKDGv3()
        params2.randomSeed = seed
        cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=n_confs, params=params2))

    heavy_indices = [i for i in range(mol_h.GetNumAtoms()) if mol_h.GetAtomWithIdx(i).GetAtomicNum() > 1]
    heavy_els = [mol_h.GetAtomWithIdx(i).GetSymbol().upper() for i in heavy_indices]
    lig_hyd, lig_hbd, lig_hba = type_ligand_heavy_atoms(mol_h, heavy_indices)

    best_pose: dict[str, Any] | None = None
    for cid in cids:
        c_obj = mol_h.GetConformer(cid)
        a_mcs_raw = np.array(
            [[c_obj.GetAtomPosition(i).x, c_obj.GetAtomPosition(i).y, c_obj.GetAtomPosition(i).z]
             for i in analog_match],
            dtype=np.float64,
        )
        Rm, tm = kabsch_align(a_mcs_raw, p_mcs_coords)
        for idx in range(mol_h.GetNumAtoms()):
            pt = np.array([c_obj.GetAtomPosition(idx).x, c_obj.GetAtomPosition(idx).y, c_obj.GetAtomPosition(idx).z])
            pt_al = pt @ Rm.T + tm
            c_obj.SetAtomPosition(idx, (float(pt_al[0]), float(pt_al[1]), float(pt_al[2])))

        mp = AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant="MMFF94s")
        mmff_e = 0.0
        if mp is not None:
            ff = AllChem.MMFFGetMoleculeForceField(mol_h, mp, confId=cid)
            if ff is not None:
                for p_idx, a_idx in zip(parent_match, analog_match):
                    ff.MMFFAddPositionConstraint(a_idx, 0.25, 50.0)
                ff.Minimize(maxIts=300)
                mmff_e = float(ff.CalcEnergy())

        c_obj = mol_h.GetConformer(cid)
        a_mcs = np.array(
            [[c_obj.GetAtomPosition(i).x, c_obj.GetAtomPosition(i).y, c_obj.GetAtomPosition(i).z]
             for i in analog_match],
            dtype=np.float64,
        )
        Rm2, tm2 = kabsch_align(a_mcs, p_mcs_coords)
        all_h_coords = np.array(
            [[c_obj.GetAtomPosition(i).x, c_obj.GetAtomPosition(i).y, c_obj.GetAtomPosition(i).z]
             for i in heavy_indices],
            dtype=np.float64,
        ) @ Rm2.T + tm2
        mcs_al = a_mcs @ Rm2.T + tm2
        mcs_rmsd = float(np.sqrt(np.mean(np.sum((mcs_al - p_mcs_coords) ** 2, axis=1))))

        # Evaluate rigid-pocket clashes against PRMT5 + MTA
        dmat_rec = np.linalg.norm(all_h_coords[:, None, :] - rec_coords[None, :, :], axis=2)
        min_d_rec = float(np.min(dmat_rec))
        clashes_25 = int(np.sum(dmat_rec < 2.50))
        clashes_22 = int(np.sum(dmat_rec < 2.20))

        # Distance from Lys333.NZ to nearest ligand HBA (captures oxamide carbonyl H-bond loss in Series A)
        hba_coords = all_h_coords[lig_hba]
        d_lys333_hba = float(np.min(np.linalg.norm(hba_coords - lys333_nz_coord, axis=1))) if len(hba_coords) else 99.0

        # Properly typed uncalibrated static Vina-style contact proxy score (a.u.)
        proxy_score = typed_vina_style_proxy_score(
            all_h_coords, heavy_els, lig_hyd, lig_hbd, lig_hba,
            rec_coords, rec_elements, rec_hyd, rec_hbd, rec_hba, n_rot,
        )

        # Evaluate SAM/SFG steric rejection on superposed 7S1P and 9MGQ
        sup_7s1p = all_h_coords @ R_7s1p.T + t_7s1p
        d_7s1p_ne = float(np.min(np.linalg.norm(sup_7s1p - sfg_7s1p_ne, axis=1)))
        dmat_7s1p = np.linalg.norm(sup_7s1p[:, None, :] - sfg_7s1p_tail9[None, :, :], axis=2)
        cl_7s1p_25 = int(np.sum(dmat_7s1p < 2.50))
        cl_7s1p_30 = int(np.sum(dmat_7s1p < 3.00))

        sup_9mgq = all_h_coords @ R_9mgq.T + t_9mgq
        d_9mgq_ne = float(np.min(np.linalg.norm(sup_9mgq - sfg_9mgq_ne, axis=1)))
        dmat_9mgq = np.linalg.norm(sup_9mgq[:, None, :] - sfg_9mgq_tail9[None, :, :], axis=2)
        cl_9mgq_25 = int(np.sum(dmat_9mgq < 2.50))
        cl_9mgq_30 = int(np.sum(dmat_9mgq < 3.00))

        cand = {
            "cid": cid,
            "mcs_atoms": len(parent_match),
            "mcs_rmsd_A": round(mcs_rmsd, 3),
            "mmff94s_kcal_mol": round(mmff_e, 2),
            "min_dist_prmt5_mta_A": round(min_d_rec, 2),
            "clashes_prmt5_mta_lt25": clashes_25,
            "clashes_prmt5_mta_lt22": clashes_22,
            "d_lys333_nz_to_hba_A": round(d_lys333_hba, 2),
            "typed_contact_proxy_au": proxy_score,
            "min_dist_7s1p_sfg_ne_A": round(d_7s1p_ne, 2),
            "clashes_7s1p_sfg_lt25": cl_7s1p_25,
            "clashes_7s1p_sfg_lt30": cl_7s1p_30,
            "min_dist_9mgq_sfg_ne_A": round(d_9mgq_ne, 2),
            "clashes_9mgq_sfg_lt25": cl_9mgq_25,
            "clashes_9mgq_sfg_lt30": cl_9mgq_30,
        }
        key = (cand["clashes_prmt5_mta_lt25"], round(cand["typed_contact_proxy_au"], 2), cand["mcs_rmsd_A"])
        if best_pose is None or key < best_pose["_rank"]:
            cand["_rank"] = key
            best_pose = cand

    assert best_pose is not None
    best_pose.pop("_rank", None)
    return best_pose


def main() -> None:
    print("[1/3] Computing RDKit descriptors & Wager CNS-MPO across 14 co-crystal benchmarks...")
    bench_rows: list[dict[str, Any]] = []
    bench_by_pdb: dict[str, dict[str, Any]] = {}
    for b in BENCHMARKS:
        smi = get_ccd_smiles(b["lig_id"])
        props = compute_rdkit_props(smi)
        row = {
            "pdb_id": b["pdb_id"],
            "drug_name": b["drug_name"],
            "lig_id": b["lig_id"],
            "mechanism": b["mechanism"],
            "cns_class": b["cns_class"],
            **props,
        }
        bench_rows.append(row)
        bench_by_pdb[b["pdb_id"]] = row

    print("[2/3] Building rigid PRMT5+MTA pockets (9ZL4, 9YD6) & SFG references (7S1P, 9MGQ)...")
    # Load SFG reference coords
    atoms_7s1p = parse_cif_atoms(PDB_CACHE / "7S1P.cif")
    ca_7s1p = {a["seq_id"]: a["coord"] for a in atoms_7s1p if a["group"] == "ATOM" and a["chain"] == "A" and a["atom_id"] == "CA"}
    sfg_7s1p_map = {a["atom_id"]: a["coord"] for a in atoms_7s1p if a["group"] == "HETATM" and a["comp_id"] == "SFG" and a["chain"] == "A"}
    sfg_7s1p_tail9 = np.vstack([sfg_7s1p_map[k] for k in SFG_TAIL_9_ATOMS])
    sfg_7s1p_ne = sfg_7s1p_map["NE"]

    atoms_9mgq = parse_cif_atoms(PDB_CACHE / "9MGQ.cif")
    ca_9mgq = {a["seq_id"]: a["coord"] for a in atoms_9mgq if a["group"] == "ATOM" and a["chain"] == "A" and a["atom_id"] == "CA"}
    sfg_9mgq_map = {a["atom_id"]: a["coord"] for a in atoms_9mgq if a["group"] == "HETATM" and a["comp_id"] == "SFG" and a["chain"] == "A"}
    sfg_9mgq_tail9 = np.vstack([sfg_9mgq_map[k] for k in SFG_TAIL_9_ATOMS])
    sfg_9mgq_ne = sfg_9mgq_map["NE"]

    parent_ctx: dict[str, dict[str, Any]] = {}
    parent_controls: dict[str, dict[str, Any]] = {}
    for pid, lid in [("9ZL4", "A1C4I"), ("9YD6", "A1CUT")]:
        p_smi = bench_by_pdb[pid]["canonical_smiles"]
        p_mol_3d, atoms, ca_p = build_crystal_ligand_mol(pid, lid, p_smi)
        rec = [
            a for a in atoms
            if (a["group"] == "ATOM" and a["chain"] == "A")
            or (a["group"] == "HETATM" and a["chain"] == "A" and a["comp_id"] == "MTA")
        ]
        rec_coords = np.vstack([a["coord"] for a in rec])
        rec_els = [a["element"] for a in rec]
        rec_hyd, rec_hbd, rec_hba = type_receptor_atoms(rec)
        lys333_nz = next(
            a["coord"] for a in rec if a["group"] == "ATOM" and a["seq_id"] == 333 and a["atom_id"] == "NZ"
        )

        # Catalytic-core Kabsch alignment (297-637) to 7S1P and 9MGQ
        comm_7 = sorted(r for r in (set(ca_p) & set(ca_7s1p)) if 297 <= r <= 637)
        R7, t7 = kabsch_align(np.array([ca_p[r] for r in comm_7]), np.array([ca_7s1p[r] for r in comm_7]))
        comm_9 = sorted(r for r in (set(ca_p) & set(ca_9mgq)) if 297 <= r <= 637)
        R9, t9 = kabsch_align(np.array([ca_p[r] for r in comm_9]), np.array([ca_9mgq[r] for r in comm_9]))

        # Native crystal pose typed Vina-style contact proxy score (a.u.)
        p_conf = p_mol_3d.GetConformer()
        p_heavy_idx = list(range(p_mol_3d.GetNumAtoms()))
        p_coords = np.array([[p_conf.GetAtomPosition(i).x, p_conf.GetAtomPosition(i).y, p_conf.GetAtomPosition(i).z]
                             for i in p_heavy_idx], dtype=np.float64)
        p_els = [p_mol_3d.GetAtomWithIdx(i).GetSymbol().upper() for i in p_heavy_idx]
        p_hyd, p_hbd, p_hba = type_ligand_heavy_atoms(p_mol_3d, p_heavy_idx)
        native_proxy = typed_vina_style_proxy_score(
            p_coords, p_els, p_hyd, p_hbd, p_hba,
            rec_coords, rec_els, rec_hyd, rec_hbd, rec_hba, bench_by_pdb[pid]["rot_bonds"],
        )
        p_hba_coords = p_coords[p_hba]
        native_d_lys333 = round(float(np.min(np.linalg.norm(p_hba_coords - lys333_nz, axis=1))), 2)

        # MCS-tethered MMFF94s coordinate-relaxation control (validates force-field geometry preservation,
        # NOT unbiased pose redocking, since 100% of parent heavy atoms are MCS-tethered)
        relax = fit_analog_in_pocket(
            p_smi, p_mol_3d, rec_coords, rec_els, rec_hyd, rec_hbd, rec_hba, lys333_nz,
            R7, t7, sfg_7s1p_tail9, sfg_7s1p_ne,
            R9, t9, sfg_9mgq_tail9, sfg_9mgq_ne,
            n_confs=24, seed=2026,
        )
        parent_controls[pid] = {
            "drug_name": bench_by_pdb[pid]["drug_name"],
            "control_type": "MCS-tethered MMFF94s coordinate-relaxation control (100% heavy-atom MCS tether; geometry-preservation check, not unbiased redocking)",
            "native_typed_contact_proxy_au": native_proxy,
            "native_d_lys333_nz_to_hba_A": native_d_lys333,
            "relaxed_mcs_rmsd_A": relax["mcs_rmsd_A"],
            "relaxed_clashes_lt25": relax["clashes_prmt5_mta_lt25"],
            "relaxed_typed_contact_proxy_au": relax["typed_contact_proxy_au"],
            "relaxed_min_dist_7s1p_sfg_ne_A": relax["min_dist_7s1p_sfg_ne_A"],
            "relaxed_min_dist_9mgq_sfg_ne_A": relax["min_dist_9mgq_sfg_ne_A"],
        }
        parent_ctx[pid] = {
            "mol_3d": p_mol_3d,
            "rec_coords": rec_coords,
            "rec_els": rec_els,
            "rec_hyd": rec_hyd,
            "rec_hbd": rec_hbd,
            "rec_hba": rec_hba,
            "lys333_nz": lys333_nz,
            "R7": R7, "t7": t7,
            "R9": R9, "t9": t9,
            "native_proxy": native_proxy,
        }

    print("[3/3] Validating 8 unsynthesized matched-pair analog hypotheses in 3D...")
    analog_rows: list[dict[str, Any]] = []
    for idx, ah in enumerate(ANALOG_HYPOTHESES):
        pid = ah["parent_pdb"]
        ctx = parent_ctx[pid]
        props = compute_rdkit_props(ah["smiles"])
        fit = fit_analog_in_pocket(
            ah["smiles"], ctx["mol_3d"], ctx["rec_coords"], ctx["rec_els"],
            ctx["rec_hyd"], ctx["rec_hbd"], ctx["rec_hba"], ctx["lys333_nz"],
            ctx["R7"], ctx["t7"], sfg_7s1p_tail9, sfg_7s1p_ne,
            ctx["R9"], ctx["t9"], sfg_9mgq_tail9, sfg_9mgq_ne,
            n_confs=24, seed=2026 + idx,
        )
        parent_mpo = bench_by_pdb[pid]["cns_mpo"]
        delta_mpo = round(props["cns_mpo"] - parent_mpo, 2)
        delta_proxy = round(fit["typed_contact_proxy_au"] - ctx["native_proxy"], 3)
        delta_rot = int(props["rot_bonds"] - bench_by_pdb[pid]["rot_bonds"])
        # Verify explicit stereocenter matches parent (R) with zero unassigned centers
        stereo_ok = ("?" not in props["stereocenters_cip"]) and ("R" in props["stereocenters_cip"])
        passes_all = (
            fit["clashes_prmt5_mta_lt25"] == 0
            and fit["min_dist_9mgq_sfg_ne_A"] < 2.50
            and fit["clashes_9mgq_sfg_lt25"] >= 1
            and props["pains_alerts"] == 0
            and props["brenk_alerts"] == 0
            and props["cns_mpo"] >= 4.0
            and stereo_ok
        )
        row = {
            "analog_id": ah["analog_id"],
            "series": ah["series"],
            "parent_pdb": pid,
            "parent_drug": ah["parent_drug"],
            "modification": ah["modification"],
            **props,
            "delta_rot_bonds_vs_parent": delta_rot,
            "delta_cns_mpo_vs_parent": delta_mpo,
            "mcs_atoms": fit["mcs_atoms"],
            "mcs_rmsd_A": fit["mcs_rmsd_A"],
            "min_dist_prmt5_mta_A": fit["min_dist_prmt5_mta_A"],
            "clashes_prmt5_mta_lt25": fit["clashes_prmt5_mta_lt25"],
            "d_lys333_nz_to_hba_A": fit["d_lys333_nz_to_hba_A"],
            "typed_contact_proxy_au": fit["typed_contact_proxy_au"],
            "delta_contact_proxy_vs_parent_au": delta_proxy,
            "min_dist_7s1p_sfg_ne_A": fit["min_dist_7s1p_sfg_ne_A"],
            "clashes_7s1p_sfg_lt30": fit["clashes_7s1p_sfg_lt30"],
            "min_dist_9mgq_sfg_ne_A": fit["min_dist_9mgq_sfg_ne_A"],
            "clashes_9mgq_sfg_lt25": fit["clashes_9mgq_sfg_lt25"],
            "stereocenters_verified": stereo_ok,
            "passes_all_3d_medchem_gates": passes_all,
        }
        analog_rows.append(row)

    def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(ROOT / "prmt5_benchmarks_rdkit.csv", bench_rows)
    write_csv(ROOT / "prmt5_analogs_rdkit.csv", analog_rows)

    cns_b = [r for r in bench_rows if r["cns_class"] == "CNS-active"]
    per_b = [r for r in bench_rows if r["cns_class"] == "Peripheral" and r["mechanism"] == "MTA-cooperative"]
    audit = {
        "n_benchmarks": len(bench_rows),
        "n_analogs": len(analog_rows),
        "n_analogs_passing_all_gates": sum(1 for r in analog_rows if r["passes_all_3d_medchem_gates"]),
        "n_analogs_stereocenters_verified": sum(1 for r in analog_rows if r["stereocenters_verified"]),
        "scoring_epistemology": (
            "typed_contact_proxy_au is an uncalibrated static rigid-receptor Vina-style empirical "
            "contact score in arbitrary units (a.u.) using exact X-Score/Vina atom typing (C_H vs C_P, "
            "F excluded from hydrophobic atoms, H-bonds restricted to genuine HBD-HBA pairs). "
            "It is NOT AutoDock Vina docking and NOT calibrated binding free energy (kcal/mol)."
        ),
        "cns_mpo_formula_reference": "Wager et al., ACS Chem. Neurosci. 2010 (6-parameter desirability: MW [360-500], cLogP [3-5], cLogD7.4 [2-4], TPSA [20-40-90-120], Wager HBD [NH+OH H count, 0.5-3.5], strongest basic pKa proxy [8-10]).",
        "pka_proxy_rules": {
            "aliphatic_amine": 9.2,
            "2_aminoazaheterocycle_or_fused_amino_pyrimidine": 6.8,
            "neutral_default": 5.5,
            "clogd74_formula": "cLogP - log10(1 + 10^(pKa_proxy - 7.4))",
        },
        "benchmark_group_medians": {
            "cns_active_mta_n": len(cns_b),
            "cns_active_mw_median": round(float(np.median([r["mw"] for r in cns_b])), 2),
            "cns_active_tpsa_median": round(float(np.median([r["tpsa"] for r in cns_b])), 2),
            "cns_active_cns_mpo_median": round(float(np.median([r["cns_mpo"] for r in cns_b])), 2),
            "peripheral_mta_n": len(per_b),
            "peripheral_mw_median": round(float(np.median([r["mw"] for r in per_b])), 2),
            "peripheral_tpsa_median": round(float(np.median([r["tpsa"] for r in per_b])), 2),
            "peripheral_cns_mpo_median": round(float(np.median([r["cns_mpo"] for r in per_b])), 2),
        },
        "parent_relaxation_controls": parent_controls,
        "analog_summary": [
            {
                "analog_id": r["analog_id"],
                "parent_drug": r["parent_drug"],
                "mw": r["mw"],
                "clogp": r["clogp"],
                "tpsa": r["tpsa"],
                "hbd_wager": r["hbd_wager"],
                "rot_bonds": r["rot_bonds"],
                "delta_rot_bonds": r["delta_rot_bonds_vs_parent"],
                "fsp3": r["fsp3"],
                "cns_mpo": r["cns_mpo"],
                "delta_cns_mpo": r["delta_cns_mpo_vs_parent"],
                "stereocenters_cip": r["stereocenters_cip"],
                "mcs_rmsd_A": r["mcs_rmsd_A"],
                "clashes_lt25": r["clashes_prmt5_mta_lt25"],
                "d_lys333_nz_to_hba_A": r["d_lys333_nz_to_hba_A"],
                "d_9mgq_sfg_ne_A": r["min_dist_9mgq_sfg_ne_A"],
                "clashes_9mgq_sfg_lt25": r["clashes_9mgq_sfg_lt25"],
                "typed_contact_proxy_au": r["typed_contact_proxy_au"],
                "delta_contact_proxy_au": r["delta_contact_proxy_vs_parent_au"],
                "passes": r["passes_all_3d_medchem_gates"],
            }
            for r in analog_rows
        ],
    }
    (ROOT / "prmt5_rdkit_3d_audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")

    print("\n=== MCS-TETHERED MMFF94s COORDINATE-RELAXATION CONTROLS ===")
    for pid, ctrl in parent_controls.items():
        print(
            f"  {pid} ({ctrl['drug_name']}): native_proxy={ctrl['native_typed_contact_proxy_au']} a.u., "
            f"native_dLys333_HBA={ctrl['native_d_lys333_nz_to_hba_A']} A, "
            f"relax_RMSD={ctrl['relaxed_mcs_rmsd_A']} A, clashes={ctrl['relaxed_clashes_lt25']}, "
            f"relax_proxy={ctrl['relaxed_typed_contact_proxy_au']} a.u., dNE9={ctrl['relaxed_min_dist_9mgq_sfg_ne_A']} A"
        )

    print("\n=== 8 UNSYNTHESIZED 3D-VALIDATED ANALOG HYPOTHESES ===")
    for r in analog_rows:
        print(
            f"  {r['analog_id']:12s} | {r['parent_drug']:6s} | MW={r['mw']:5.1f} cLogP={r['clogp']:4.2f} "
            f"TPSA={r['tpsa']:5.1f} HBDw={r['hbd_wager']} rot={r['rot_bonds']}({r['delta_rot_bonds_vs_parent']:+d}) "
            f"MPO={r['cns_mpo']:4.2f} ({r['delta_cns_mpo_vs_parent']:+4.2f}) | "
            f"RMSD={r['mcs_rmsd_A']:.2f} cl={r['clashes_prmt5_mta_lt25']} minRec={r['min_dist_prmt5_mta_A']:.2f} "
            f"dLys333={r['d_lys333_nz_to_hba_A']:.2f} dNE9={r['min_dist_9mgq_sfg_ne_A']:.2f} clSFG9={r['clashes_9mgq_sfg_lt25']} "
            f"Proxy={r['typed_contact_proxy_au']:6.2f} ({r['delta_contact_proxy_vs_parent_au']:+5.2f}) "
            f"CIP={r['stereocenters_cip']} PAINS={r['pains_alerts']} Brenk={r['brenk_alerts']} PASS={r['passes_all_3d_medchem_gates']}"
        )


if __name__ == "__main__":
    main()
