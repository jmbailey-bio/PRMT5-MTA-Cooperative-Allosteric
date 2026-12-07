#!/usr/bin/env python3
"""15-Structure Human PRMT5:MEP50 Cross-Program Structural & Cooperativity Forensics.

Downloads live mmCIF files from RCSB PDB for 15 human PRMT5:MEP50 crystal structures
(1.71-2.85 A) spanning 6 clinical/discovery programs, computes:
  1. Kabsch C-alpha alignment on the 341-residue catalytic core (297-637) and full
     shared 613-residue PRMT5 backbone (14-637) against 7S1P (holo SFG) and 9ZL3.
  2. 160-point Fibonacci-sphere Shrake-Rupley SASA (+ 960-point convergence audit):
     total inhibitor BSA, % burial, direct pairwise & marginal inhibitor-cofactor
     (MTA/SFG) BSA, direct inhibitor-PRMT5 BSA, and MEP50/ASU symmetry ablation.
  3. Direct SAM/Sinefungin steric rejection metric against superposed 7S1P (2.21 A)
     and cross-checked 9MGQ (1.85 A) SFG non-adenosine tail atoms (explicitly
     separating the catalytic-channel-facing transferable-methyl mimic SFG.NE and
     sulfonium mimic SFG.CD from the 7 homocysteine tail atoms CG-CB-CA-N-C-O-OXT).
  4. Key catalytic/loop distances (Glu435, Glu444, Phe327, Trp579, Ser578, Leu437,
     Lys333) and consensus pocket Jaccard similarity matrix.
  5. Live UniProt PRMT1-9 paralog 5-motif-anchored catalytic-domain affine-gap
     BLOSUM62 alignment across all consensus pocket residues (>= 7/14 complexes),
     anchoring canonical PRMT active-site motifs (alpha-Y Gatekeeper/K333, Motif I,
     Post-I, Double-E E-X8-E loop, and FSW/THW/DHW/TCW loop).
  6. Live NCBI ClinVar PRMT5 missense variant 3D mapping onto 9YD6, 9ZL4, 9T43,
     9MGL, and 7S1P.

Outputs:
  - prmt5_sasa_summary.csv
  - prmt5_pocket_contacts.csv
  - prmt5_clinvar_3d.csv
  - prmt5_forensics_audit.json
"""

from __future__ import annotations

import csv
import json
import math
import re
import shlex
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import requests
from scipy import stats

ROOT = Path(__file__).resolve().parent
CACHE_DIR = ROOT / ".cache"
PDB_CACHE = CACHE_DIR / "pdb"
UNIPROT_CACHE = CACHE_DIR / "uniprot"
CLINVAR_CACHE = CACHE_DIR / "clinvar"

for _d in (PDB_CACHE, UNIPROT_CACHE, CLINVAR_CACHE):
    _d.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "PRMT5-MTA-Structural-Forensics/1.0 (Academic Research)"}

# 15 human PRMT5:MEP50 crystal structures spanning 6 programs
STRUCTURES: list[dict[str, Any]] = [
    {
        "pdb_id": "9YD6",
        "drug_name": "GTA182",
        "program": "Apeiron",
        "scaffold_class": "MTA-cooperative (CNS)",
        "mechanism": "MTA-cooperative",
        "cns_class": "CNS-active",
        "lig_id": "A1CUT",
        "cof_id": "MTA",
        "pmid": "43018552",
        "release_date": "2026-11-25",
    },
    {
        "pdb_id": "9T43",
        "drug_name": "AZD3470",
        "program": "AstraZeneca",
        "scaffold_class": "MTA-cooperative (Peripheral)",
        "mechanism": "MTA-cooperative",
        "cns_class": "Peripheral",
        "lig_id": "A1JTI",
        "cof_id": "MTA",
        "pmid": "42172174",
        "release_date": "2026-06-10",
    },
    {
        "pdb_id": "9ZL4",
        "drug_name": "TNG456",
        "program": "Tango",
        "scaffold_class": "MTA-cooperative (CNS)",
        "mechanism": "MTA-cooperative",
        "cns_class": "CNS-active",
        "lig_id": "A1C4I",
        "cof_id": "MTA",
        "pmid": "42150143",
        "release_date": "2026-05-27",
    },
    {
        "pdb_id": "9ZL3",
        "drug_name": "Tango Cpd 18",
        "program": "Tango",
        "scaffold_class": "MTA-cooperative (CNS lead)",
        "mechanism": "MTA-cooperative",
        "cns_class": "CNS-active",
        "lig_id": "A1C37",
        "cof_id": "MTA",
        "pmid": "42150143",
        "release_date": "2026-05-27",
    },
    {
        "pdb_id": "9PXZ",
        "drug_name": "Gilead tertiary amide Cpd 6",
        "program": "Gilead",
        "scaffold_class": "MTA-cooperative (Discovery)",
        "mechanism": "MTA-cooperative",
        "cns_class": "Discovery",
        "lig_id": "A1CMW",
        "cof_id": "MTA",
        "pmid": "41429045",
        "release_date": "2026-01-07",
    },
    {
        "pdb_id": "9PY0",
        "drug_name": "Bis-acyl hydrazide Cpd 12",
        "program": "Gilead",
        "scaffold_class": "MTA-cooperative (Discovery)",
        "mechanism": "MTA-cooperative",
        "cns_class": "Discovery",
        "lig_id": "A1CMZ",
        "cof_id": "MTA",
        "pmid": "41429045",
        "release_date": "2026-01-07",
    },
    {
        "pdb_id": "9N3R",
        "drug_name": "TNG462",
        "program": "Tango",
        "scaffold_class": "MTA-cooperative (Peripheral)",
        "mechanism": "MTA-cooperative",
        "cns_class": "Peripheral",
        "lig_id": "A1BV0",
        "cof_id": "MTA",
        "pmid": "40035511",
        "release_date": "2025-03-12",
    },
    {
        "pdb_id": "8VEY",
        "drug_name": "TNG908",
        "program": "Tango",
        "scaffold_class": "MTA-cooperative (CNS)",
        "mechanism": "MTA-cooperative",
        "cns_class": "CNS-active",
        "lig_id": "A1AAV",
        "cof_id": "MTA",
        "pmid": "38595098",
        "release_date": "2024-04-24",
    },
    {
        "pdb_id": "9C10",
        "drug_name": "AMG 193",
        "program": "Amgen",
        "scaffold_class": "MTA-cooperative (Peripheral)",
        "mechanism": "MTA-cooperative",
        "cns_class": "Peripheral",
        "lig_id": "A1ATH",
        "cof_id": "MTA",
        "pmid": "39282709",
        "release_date": "2024-10-02",
    },
    {
        "pdb_id": "9MRE",
        "drug_name": "AM-9747",
        "program": "Amgen",
        "scaffold_class": "MTA-cooperative (Discovery)",
        "mechanism": "MTA-cooperative",
        "cns_class": "Peripheral",
        "lig_id": "A1BQW",
        "cof_id": "MTA",
        "pmid": "40102181",
        "release_date": "2025-03-26",
    },
    {
        "pdb_id": "7S1S",
        "drug_name": "MRTX1719 (BMS-986504)",
        "program": "Mirati/BMS",
        "scaffold_class": "MTA-cooperative (Peripheral)",
        "mechanism": "MTA-cooperative",
        "cns_class": "Peripheral",
        "lig_id": "85K",
        "cof_id": "MTA",
        "pmid": "35041419",
        "release_date": "2022-01-26",
    },
    {
        "pdb_id": "9EYX",
        "drug_name": "AZ-PRMT5i-1 (Cpd 28)",
        "program": "AstraZeneca",
        "scaffold_class": "MTA-cooperative (Discovery)",
        "mechanism": "MTA-cooperative",
        "cns_class": "Peripheral",
        "lig_id": "A1H73",
        "cof_id": "MTA",
        "pmid": "39080842",
        "release_date": "2024-08-14",
    },
    {
        "pdb_id": "9MGL",
        "drug_name": "GSK3326595",
        "program": "Tango/GSK-bench",
        "scaffold_class": "SAM-cooperative (1st-gen)",
        "mechanism": "SAM-cooperative",
        "cns_class": "Peripheral",
        "lig_id": "A1BLM",
        "cof_id": "MTA",
        "pmid": "39919252",
        "release_date": "2025-03-05",
    },
    {
        "pdb_id": "9MGQ",
        "drug_name": "GSK Cpd 47",
        "program": "Tango/GSK-bench",
        "scaffold_class": "SAM-cooperative (SFG ternary)",
        "mechanism": "SAM-cooperative",
        "cns_class": "Discovery",
        "lig_id": "A1BLG",
        "cof_id": "SFG",
        "pmid": "39919252",
        "release_date": "2025-03-05",
    },
    {
        "pdb_id": "7S1P",
        "drug_name": "Holo SFG Reference",
        "program": "Mirati/BMS",
        "scaffold_class": "Cofactor Reference",
        "mechanism": "Holo-cofactor",
        "cns_class": "Reference",
        "lig_id": None,
        "cof_id": "SFG",
        "pmid": "35041419",
        "release_date": "2022-03-16",
    },
]

VDW_RADII: dict[str, float] = {
    "H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47,
    "P": 1.80, "S": 1.80, "CL": 1.75, "BR": 1.85, "I": 1.98,
    "B": 1.92, "SE": 1.90,
}

# Exact SFG non-adenosine tail atom definitions (verified against 7S1P and 9MGQ mmCIFs):
# SFG shares 18 adenosine core atoms with MTA (C1'-C5', O2'-O4', N1/C2/N3/C4/C5/C6/N6/N7/C8/N9).
# The 9 non-adenosine SAM-mimetic tail atoms are:
#   CD (sulfonium S+ mimic), NE (transferable methyl CE mimic pointing into Arg channel),
#   and the 7 homocysteine alpha-amino-carboxyl tail atoms: CG, CB, CA, N, C, O, OXT.
SFG_TAIL_9_ATOMS = ["CD", "NE", "CG", "CB", "CA", "N", "C", "O", "OXT"]
SFG_HOMOCYS_7_ATOMS = ["CG", "CB", "CA", "N", "C", "O", "OXT"]
SFG_METHYL_MIMIC_ATOM = "NE"

KEY_RESIDUES = [
    ("Phe327", 327),
    ("Lys333", 333),
    ("Glu435", 435),
    ("Leu437", 437),
    ("Glu444", 444),
    ("Ser578", 578),
    ("Trp579", 579),
]

PRMT_PARALOGS: list[tuple[str, str]] = [
    ("PRMT5", "O14744"),
    ("PRMT1", "Q99873"),
    ("PRMT2", "P55345"),
    ("PRMT3", "O60678"),
    ("CARM1", "Q86X55"),
    ("PRMT6", "Q96LA8"),
    ("PRMT7", "Q9NVM4"),
    ("PRMT8", "Q9NR22"),
    ("PRMT9", "Q6P2P2"),
]

AA3_TO_1: dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

# Standard NCBI BLOSUM62 substitution matrix
_BLOSUM62_ORDER = "ARNDCQEGHILKMFPSTWYV"
_BLOSUM62_ROWS = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0],
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3],
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3],
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3],
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2],
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2],
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3],
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3],
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1],
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2],
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1],
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2],
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2],
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0],
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3],
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1],
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4],
]
BLOSUM62: dict[tuple[str, str], int] = {
    (a, b): _BLOSUM62_ROWS[i][j]
    for i, a in enumerate(_BLOSUM62_ORDER)
    for j, b in enumerate(_BLOSUM62_ORDER)
}


def fetch_cached(url: str, cache_path: Path, timeout: int = 45) -> str:
    if cache_path.exists() and cache_path.stat().st_size > 0:
        return cache_path.read_text(encoding="utf-8")
    r = requests.get(url, headers=HEADERS, timeout=timeout)
    r.raise_for_status()
    cache_path.write_text(r.text, encoding="utf-8")
    time.sleep(0.12)
    return r.text


def parse_cif_atoms(path: Path) -> list[dict[str, Any]]:
    """Parse heavy atoms from mmCIF _atom_site loop (conformer A / unsplit only)."""
    cols: list[str] = []
    atoms: list[dict[str, Any]] = []
    in_loop = False
    reading = False
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if s == "loop_":
                in_loop = True
                cols = []
                reading = False
                continue
            if in_loop and s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1])
                reading = True
                continue
            if reading:
                if not s or s.startswith("#") or s.startswith("_") or s == "loop_":
                    break
                parts = shlex.split(s) if ("'" in s or '"' in s) else s.split()
                if len(parts) < len(cols):
                    continue
                row = dict(zip(cols, parts))
                el = row.get("type_symbol", "").strip().upper()
                if el == "H" or el == "D":
                    continue
                alt = row.get("label_alt_id", ".")
                if alt not in (".", "?", "A"):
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
                        "coord": np.array(
                            [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])],
                            dtype=np.float64,
                        ),
                        "b_factor": float(row.get("B_iso_or_equiv", "0.0") or 0.0),
                    }
                )
    return atoms


def parse_cif_symmetry_mates(path: Path) -> dict[str, Any]:
    """Parse _pdbx_struct_assembly and _pdbx_struct_oper_list (handles wrapped lines)."""
    text = path.read_text(encoding="utf-8")
    m_olig = re.search(r"_pdbx_struct_assembly\.oligomeric_details\s+([^\n]+)", text)
    m_cnt = re.search(r"_pdbx_struct_assembly\.oligomeric_count\s+(\d+)", text)
    opers: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    cols: list[str] = []
    tokens: list[str] = []
    in_loop = False
    reading = False
    for line in text.splitlines():
        s = line.strip()
        if s == "loop_":
            in_loop = True
            cols = []
            tokens = []
            reading = False
            continue
        if in_loop and s.startswith("_pdbx_struct_oper_list."):
            cols.append(s.split(".", 1)[1])
            reading = True
            continue
        if reading:
            if not s or s.startswith("#") or s.startswith("_") or s == "loop_":
                break
            tokens.extend(shlex.split(s))
            while len(tokens) >= len(cols) and cols:
                rec_toks = tokens[: len(cols)]
                tokens = tokens[len(cols) :]
                row = dict(zip(cols, rec_toks))
                oid = row.get("id", "")
                if "matrix[1][1]" in row:
                    try:
                        mat = np.array(
                            [
                                [float(row["matrix[1][1]"]), float(row["matrix[1][2]"]), float(row["matrix[1][3]"])],
                                [float(row["matrix[2][1]"]), float(row["matrix[2][2]"]), float(row["matrix[2][3]"])],
                                [float(row["matrix[3][1]"]), float(row["matrix[3][2]"]), float(row["matrix[3][3]"])],
                            ],
                            dtype=np.float64,
                        )
                        vec = np.array(
                            [float(row["vector[1]"]), float(row["vector[2]"]), float(row["vector[3]"])],
                            dtype=np.float64,
                        )
                        opers[oid] = (mat, vec)
                    except ValueError:
                        pass
    return {
        "oligomeric_details": m_olig.group(1).strip().strip("'\"") if m_olig else "unknown",
        "oligomeric_count": int(m_cnt.group(1)) if m_cnt else 0,
        "operators": opers,
    }


def fibonacci_sphere(n_points: int = 160) -> np.ndarray:
    """Deterministic cell-centered equal-area unit-sphere Fibonacci lattice (N, 3)."""
    idx = np.arange(n_points, dtype=np.float64)
    y = 1.0 - ((idx + 0.5) / float(n_points)) * 2.0
    r = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    golden_angle = math.pi * (3.0 - math.sqrt(5.0))
    theta = golden_angle * idx
    return np.column_stack([np.cos(theta) * r, y, np.sin(theta) * r])


def compute_group_sasa(
    target_coords: np.ndarray,
    target_elements: list[str],
    context_coords: np.ndarray,
    context_elements: list[str],
    probe_radius: float = 1.40,
    n_points: int = 160,
) -> float:
    """Vectorized exact Shrake-Rupley SASA (A^2) of target atoms within context+target atoms."""
    if len(target_coords) == 0:
        return 0.0
    unit_pts = fibonacci_sphere(n_points)
    t_rad = np.array([VDW_RADII.get(e, 1.70) + probe_radius for e in target_elements], dtype=np.float64)

    if len(context_coords) > 0:
        all_coords = np.vstack([target_coords, context_coords])
        c_rad = np.array([VDW_RADII.get(e, 1.70) + probe_radius for e in context_elements], dtype=np.float64)
        all_rad = np.concatenate([t_rad, c_rad])
    else:
        all_coords = target_coords
        all_rad = t_rad

    total_sasa = 0.0
    n_target = len(target_coords)
    for i in range(n_target):
        c0 = target_coords[i]
        r0 = t_rad[i]
        # Candidate neighbors whose expanded spheres intersect sphere i
        diff = all_coords - c0
        d2 = np.sum(diff * diff, axis=1)
        max_d = r0 + all_rad
        mask = (d2 < max_d * max_d)
        mask[i] = False
        nb_coords = all_coords[mask]
        nb_r2 = all_rad[mask] ** 2
        if len(nb_coords) == 0:
            exposed = n_points
        else:
            test_pts = c0 + r0 * unit_pts  # (P, 3)
            # Squared distances (P, M)
            delta = test_pts[:, None, :] - nb_coords[None, :, :]
            dist2 = np.sum(delta * delta, axis=2)
            buried = np.any(dist2 < nb_r2[None, :], axis=1)
            exposed = int(n_points - np.sum(buried))
        total_sasa += 4.0 * math.pi * (r0 * r0) * (exposed / float(n_points))
    return float(total_sasa)


def kabsch_align(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Return (R, t, rmsd) mapping P onto Q via P @ R.T + t."""
    cP = P.mean(axis=0)
    cQ = Q.mean(axis=0)
    H = (P - cP).T @ (Q - cQ)
    U, _, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1.0
        R = Vt.T @ U.T
    t = cQ - cP @ R.T
    aligned = P @ R.T + t
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - Q) ** 2, axis=1))))
    return R, t, rmsd


def get_chain_ca_map(atoms: list[dict[str, Any]], chain: str = "A") -> dict[int, np.ndarray]:
    return {
        a["seq_id"]: a["coord"]
        for a in atoms
        if a["group"] == "ATOM" and a["chain"] == chain and a["atom_id"] == "CA"
    }


def extract_subset(atoms: list[dict[str, Any]], predicate) -> tuple[np.ndarray, list[str], list[dict[str, Any]]]:
    sel = [a for a in atoms if predicate(a)]
    if not sel:
        return np.zeros((0, 3), dtype=np.float64), [], []
    coords = np.vstack([a["coord"] for a in sel])
    els = [a["element"] for a in sel]
    return coords, els, sel


# 3D-crystal-verified canonical PRMT active-site motif anchors (1-based inclusive UniProt coords)
# Active catalytic domain span + 5 conserved structural blocks verified against PRMT5 (7S1P),
# PRMT1 (6NT2, 38-CA anchor RMSD = 1.16 A), PRMT7 (4C4A), and PRMT9 (6PDM):
#   1. alpha-Y Gatekeeper + K333/R anchor (PRMT5 324-334: YEVFEKDPIKY)
#   2. Motif I SAM-binding loop           (PRMT5 361-369: LMVLGAGRG)
#   3. Post-I beta2-alphaB acidic anchor  (PRMT5 390-393: AVEK)
#   4. Double-E catalytic loop (E-X8-E)   (PRMT5 435-444: ELLGSFADNE)
#   5. FSW/THW/DHW/TCW substrate loop     (PRMT5 577-580: FSWF)
# Tandem-duplicated PRMT7 (Q9NVM4) and PRMT9 (Q6P2P2) are restricted to their catalytically
# active N-terminal PRMT modules (PRMT7 1-355; PRMT9 120-485, active T430-C431-W432 loop in
# PDB 6PDM vs inactive C-terminal pseudodimer S807-H808-W809 35.6 A from the active site).
PRMT_MOTIF_ANCHORS: dict[str, dict[str, Any]] = {
    "PRMT5": {"cat_span": (290, 637), "anchors": [(324, 334), (361, 369), (390, 393), (435, 444), (577, 580)]},
    "PRMT1": {"cat_span": (40, 371),  "anchors": [(63, 73),   (92, 100),  (116, 119), (162, 171), (310, 313)]},
    "PRMT2": {"cat_span": (90, 433),  "anchors": [(112, 122), (141, 149), (166, 169), (211, 220), (368, 371)]},
    "PRMT3": {"cat_span": (208, 531), "anchors": [(230, 240), (259, 267), (283, 286), (329, 338), (478, 481)]},
    "CARM1": {"cat_span": (137, 465), "anchors": [(159, 169), (188, 196), (212, 215), (257, 266), (413, 416)]},
    "PRMT6": {"cat_span": (35, 375),  "anchors": [(57, 67),   (86, 94),   (110, 113), (155, 164), (316, 319)]},
    "PRMT7": {"cat_span": (1, 355),   "anchors": [(35, 45),   (68, 76),   (92, 95),   (144, 153), (312, 315)]},
    "PRMT8": {"cat_span": (63, 394),  "anchors": [(86, 96),   (115, 123), (139, 142), (185, 194), (333, 336)]},
    "PRMT9": {"cat_span": (120, 485), "anchors": [(153, 163), (181, 189), (205, 208), (255, 264), (430, 433)]},
}


def affine_global_align_blosum62(
    seq1: str,
    seq2: str,
    gap_open: float = -9.0,
    gap_extend: float = -0.5,
    free_left_seq2: bool = False,
    free_right_seq2: bool = False,
) -> tuple[float, str, str]:
    """Gotoh affine-gap Needleman-Wunsch alignment with optional free end gaps on seq2."""
    n, m = len(seq1), len(seq2)
    NEG = -1e9
    M = np.full((n + 1, m + 1), NEG, dtype=np.float64)
    Ix = np.full((n + 1, m + 1), NEG, dtype=np.float64)
    Iy = np.full((n + 1, m + 1), NEG, dtype=np.float64)
    tb_M = np.zeros((n + 1, m + 1), dtype=np.int8)
    tb_Ix = np.zeros((n + 1, m + 1), dtype=np.int8)
    tb_Iy = np.zeros((n + 1, m + 1), dtype=np.int8)

    M[0, 0] = 0.0
    for i in range(1, n + 1):
        Ix[i, 0] = gap_open + (i - 1) * gap_extend
        tb_Ix[i, 0] = 1 if i == 1 else 2
    for j in range(1, m + 1):
        if free_left_seq2:
            M[0, j] = 0.0
            Iy[0, j] = 0.0
        else:
            Iy[0, j] = gap_open + (j - 1) * gap_extend
        tb_Iy[0, j] = 1 if j == 1 else 3

    for i in range(1, n + 1):
        a = seq1[i - 1]
        for j in range(1, m + 1):
            b = seq2[j - 1]
            o_x = M[i - 1, j] + gap_open
            e_x = Ix[i - 1, j] + gap_extend
            if o_x >= e_x:
                Ix[i, j] = o_x
                tb_Ix[i, j] = 1
            else:
                Ix[i, j] = e_x
                tb_Ix[i, j] = 2

            o_y = M[i, j - 1] + gap_open
            e_y = Iy[i, j - 1] + gap_extend
            if o_y >= e_y:
                Iy[i, j] = o_y
                tb_Iy[i, j] = 1
            else:
                Iy[i, j] = e_y
                tb_Iy[i, j] = 3

            sub = float(BLOSUM62.get((a, b), -4))
            c1 = M[i - 1, j - 1] + sub
            c2 = Ix[i - 1, j - 1] + sub
            c3 = Iy[i - 1, j - 1] + sub
            if c1 >= c2 and c1 >= c3:
                M[i, j] = c1
                tb_M[i, j] = 1
            elif c2 >= c3:
                M[i, j] = c2
                tb_M[i, j] = 2
            else:
                M[i, j] = c3
                tb_M[i, j] = 3

    if free_right_seq2:
        best_j = m
        best_st = 1
        best_score = NEG
        for j in range(m + 1):
            for st, arr in ((1, M), (2, Ix), (3, Iy)):
                if arr[n, j] > best_score:
                    best_score = float(arr[n, j])
                    best_j = j
                    best_st = st
    else:
        best_score, best_st = max((float(M[n, m]), 1), (float(Ix[n, m]), 2), (float(Iy[n, m]), 3))
        best_j = m

    i, j, state = n, best_j, best_st
    aln1: list[str] = []
    aln2: list[str] = []
    while i > 0 or (not free_left_seq2 and j > 0):
        if i == 0:
            aln1.append("-")
            aln2.append(seq2[j - 1])
            j -= 1
        elif j == 0:
            aln1.append(seq1[i - 1])
            aln2.append("-")
            i -= 1
        elif state == 1:
            t = int(tb_M[i, j])
            aln1.append(seq1[i - 1])
            aln2.append(seq2[j - 1])
            i -= 1
            j -= 1
            state = t
        elif state == 2:
            t = int(tb_Ix[i, j])
            aln1.append(seq1[i - 1])
            aln2.append("-")
            i -= 1
            state = 1 if t == 1 else 2
        else:
            t = int(tb_Iy[i, j])
            aln1.append("-")
            aln2.append(seq2[j - 1])
            j -= 1
            state = 1 if t == 1 else 3

    aln1.reverse()
    aln2.reverse()
    return best_score, "".join(aln1), "".join(aln2)


def motif_anchored_prmt_align(
    prmt5_seq: str, paralog_seq: str, paralog_gene: str
) -> tuple[float, str, str]:
    """Piecewise BLOSUM62 alignment anchored on 5 crystal-verified PRMT catalytic motifs."""
    p5_spec = PRMT_MOTIF_ANCHORS["PRMT5"]
    p2_spec = PRMT_MOTIF_ANCHORS[paralog_gene]
    p5_s, p5_e = p5_spec["cat_span"]
    p2_s, p2_e = p2_spec["cat_span"]
    a5_list = p5_spec["anchors"]
    a2_list = p2_spec["anchors"]

    parts1: list[str] = []
    parts2: list[str] = []
    total_score = 0.0

    # N-terminal segment before Anchor 1 (free left gap on paralog)
    sc0, x1, x2 = affine_global_align_blosum62(
        prmt5_seq[p5_s - 1 : a5_list[0][0] - 1],
        paralog_seq[p2_s - 1 : a2_list[0][0] - 1],
        free_left_seq2=True,
    )
    total_score += sc0
    parts1.append(x1)
    parts2.append(x2)

    for k in range(len(a5_list)):
        s1, e1 = a5_list[k]
        s2, e2 = a2_list[k]
        assert (e1 - s1) == (e2 - s2), f"Anchor length mismatch in {paralog_gene} block {k}"
        blk1 = prmt5_seq[s1 - 1 : e1]
        blk2 = paralog_seq[s2 - 1 : e2]
        total_score += sum(float(BLOSUM62.get((c1, c2), -4)) for c1, c2 in zip(blk1, blk2))
        parts1.append(blk1)
        parts2.append(blk2)
        if k + 1 < len(a5_list):
            ns1 = a5_list[k + 1][0]
            ns2 = a2_list[k + 1][0]
            sck, y1, y2 = affine_global_align_blosum62(
                prmt5_seq[e1 : ns1 - 1],
                paralog_seq[e2 : ns2 - 1],
            )
            total_score += sck
            parts1.append(y1)
            parts2.append(y2)

    # C-terminal segment after Anchor 5 (free right gap on paralog)
    scf, z1, z2 = affine_global_align_blosum62(
        prmt5_seq[a5_list[-1][1] : p5_e],
        paralog_seq[a2_list[-1][1] : p2_e],
        free_right_seq2=True,
    )
    total_score += scf
    parts1.append(z1)
    parts2.append(z2)
    return total_score, "".join(parts1), "".join(parts2)


def fetch_uniprot_fasta(acc: str) -> str:
    txt = fetch_cached(
        f"https://rest.uniprot.org/uniprotkb/{acc}.fasta",
        UNIPROT_CACHE / f"{acc}.fasta",
    )
    return "".join(line.strip() for line in txt.splitlines() if line and not line.startswith(">"))


def fetch_clinvar_prmt5_missense(prmt5_seq: str) -> list[dict[str, Any]]:
    es_path = CLINVAR_CACHE / "prmt5_esearch.json"
    es_txt = fetch_cached(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term=PRMT5[gene]&retmax=500&retmode=json",
        es_path,
    )
    ids = json.loads(es_txt).get("esearchresult", {}).get("idlist", [])
    if not ids:
        return []
    summaries: dict[str, Any] = {}
    for start in range(0, len(ids), 100):
        chunk = ids[start : start + 100]
        cp = CLINVAR_CACHE / f"prmt5_esummary_{start}.json"
        url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
            f"?db=clinvar&id={','.join(chunk)}&retmode=json"
        )
        data = json.loads(fetch_cached(url, cp)).get("result", {})
        for cid in chunk:
            if cid in data:
                summaries[cid] = data[cid]

    p_re = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)")
    variants: list[dict[str, Any]] = []
    seen_hgvs: set[str] = set()
    for cid in ids:
        rec = summaries.get(cid, {})
        title = rec.get("title", "")
        cons = rec.get("molecular_consequence_list", []) or []
        if "missense variant" not in [c.lower() for c in cons]:
            continue
        m = p_re.search(title)
        if not m:
            continue
        wt3, pos_s, mut3 = m.group(1).upper(), m.group(2), m.group(3).upper()
        if wt3 not in AA3_TO_1 or mut3 not in AA3_TO_1:
            continue
        pos = int(pos_s)
        wt1 = AA3_TO_1[wt3]
        mut1 = AA3_TO_1[mut3]
        if wt1 == mut1:
            continue
        # Verify exact match to canonical PRMT5 UniProt O14744 sequence
        if not (1 <= pos <= len(prmt5_seq)) or prmt5_seq[pos - 1] != wt1:
            continue
        p_label = f"{wt1}{pos}{mut1}"
        if p_label in seen_hgvs:
            continue
        seen_hgvs.add(p_label)
        germ_cls = (rec.get("germline_classification") or {}).get("description", "") or ""
        onco_cls = (rec.get("oncogenicity_classification") or {}).get("description", "") or ""
        clin_imp = (rec.get("clinical_impact_classification") or {}).get("description", "") or ""
        sig = germ_cls or onco_cls or clin_imp or "Not provided"
        review = (rec.get("germline_classification") or {}).get("review_status", "") or ""
        traits = []
        for ts in (rec.get("germline_classification") or {}).get("trait_set", []) or []:
            tn = ts.get("trait_name", "")
            if tn and tn.lower() not in ("not provided", "not specified"):
                traits.append(tn)
        variants.append(
            {
                "clinvar_id": str(cid),
                "accession": rec.get("accession", ""),
                "title": title,
                "variant": p_label,
                "wt_aa": wt1,
                "pos": pos,
                "mut_aa": mut1,
                "clinical_significance": sig,
                "review_status": review,
                "traits": "; ".join(sorted(set(traits))) if traits else "Not specified",
            }
        )
    variants.sort(key=lambda x: (x["pos"], x["mut_aa"]))
    return variants


def main() -> None:
    print("[1/5] Downloading & parsing 15 human PRMT5:MEP50 crystal structures from RCSB PDB...")
    parsed_atoms: dict[str, list[dict[str, Any]]] = {}
    rcsb_meta: dict[str, dict[str, Any]] = {}
    ca_maps: dict[str, dict[int, np.ndarray]] = {}

    for st in STRUCTURES:
        pid = st["pdb_id"]
        meta_txt = fetch_cached(
            f"https://data.rcsb.org/rest/v1/core/entry/{pid}",
            PDB_CACHE / f"{pid}_entry.json",
        )
        meta = json.loads(meta_txt)
        rcsb_meta[pid] = meta
        cif_path = PDB_CACHE / f"{pid}.cif"
        fetch_cached(f"https://files.rcsb.org/download/{pid}.cif", cif_path)
        atoms = parse_cif_atoms(cif_path)
        parsed_atoms[pid] = atoms
        ca_maps[pid] = get_chain_ca_map(atoms, chain="A")

    # Determine shared CA residues across all 15 structures
    shared_full = sorted(set.intersection(*(set(m.keys()) for m in ca_maps.values())))
    shared_cat = [r for r in shared_full if 297 <= r <= 637]
    print(f"    Shared full PRMT5 CA residues: {len(shared_full)} ({min(shared_full)}-{max(shared_full)})")
    print(f"    Shared catalytic Rossmann+beta-barrel core CA residues: {len(shared_cat)} ({min(shared_cat)}-{max(shared_cat)})")

    # Reference coordinates for 7S1P (holo SFG), 9MGQ (ternary SFG), and 9ZL3 (highest-res 1.71 A)
    ref_7s1p_cat = np.array([ca_maps["7S1P"][r] for r in shared_cat])
    ref_9mgq_cat = np.array([ca_maps["9MGQ"][r] for r in shared_cat])
    ref_9zl3_cat = np.array([ca_maps["9ZL3"][r] for r in shared_cat])
    ref_7s1p_full = np.array([ca_maps["7S1P"][r] for r in shared_full])

    sfg_7s1p = {
        a["atom_id"]: a["coord"]
        for a in parsed_atoms["7S1P"]
        if a["group"] == "HETATM" and a["comp_id"] == "SFG" and a["chain"] == "A"
    }
    sfg_9mgq = {
        a["atom_id"]: a["coord"]
        for a in parsed_atoms["9MGQ"]
        if a["group"] == "HETATM" and a["comp_id"] == "SFG" and a["chain"] == "A"
    }

    print("[2/5] Computing Kabsch alignments, 160-pt/960-pt Shrake-Rupley SASA, and SAM/SFG steric rejection...")
    summary_rows: list[dict[str, Any]] = []
    pocket_contact_sets: dict[str, set[int]] = {}
    pocket_residue_details: dict[int, dict[str, Any]] = defaultdict(lambda: {"resn": "", "complexes": {}, "min_dists": []})
    convergence_diffs: list[float] = []
    convergence_rel_pcts: list[tuple[float, str]] = []
    mta_cs_cg_audit: dict[str, dict[str, float]] = {}

    for st in STRUCTURES:
        pid = st["pdb_id"]
        atoms = parsed_atoms[pid]
        meta = rcsb_meta[pid]
        res_a = float(meta["rcsb_entry_info"]["resolution_combined"][0])
        rel_date = meta["rcsb_accession_info"]["initial_release_date"][:10]
        exp_method = (meta.get("exptl") or [{}])[0].get("method", "X-RAY DIFFRACTION")

        # Catalytic-core and full-backbone Kabsch alignments
        mob_cat = np.array([ca_maps[pid][r] for r in shared_cat])
        mob_full = np.array([ca_maps[pid][r] for r in shared_full])
        R_7s1p, t_7s1p, rmsd_7s1p_cat = kabsch_align(mob_cat, ref_7s1p_cat)
        _, _, rmsd_7s1p_full = kabsch_align(mob_full, ref_7s1p_full)
        R_9mgq, t_9mgq, rmsd_9mgq_cat = kabsch_align(mob_cat, ref_9mgq_cat)
        _, _, rmsd_9zl3_cat = kabsch_align(mob_cat, ref_9zl3_cat)

        prmt5_c, prmt5_e, prmt5_atoms = extract_subset(
            atoms, lambda a: a["group"] == "ATOM" and a["chain"] == "A"
        )
        mep50_c, mep50_e, _ = extract_subset(
            atoms, lambda a: a["group"] == "ATOM" and a["chain"] == "B"
        )
        cof_c, cof_e, cof_atoms = extract_subset(
            atoms, lambda a: a["group"] == "HETATM" and a["chain"] == "A" and a["comp_id"] == st["cof_id"]
        )
        cof_map = {a["atom_id"]: a["coord"] for a in cof_atoms}

        # Cofactor burial against PRMT5 (and ligand if present)
        cof_sasa_free = compute_group_sasa(cof_c, cof_e, np.zeros((0, 3)), [], n_points=160)
        cof_sasa_prot = compute_group_sasa(cof_c, cof_e, prmt5_c, prmt5_e, n_points=160)

        if st["lig_id"] is None:
            # Holo 7S1P reference
            cof_bsa = cof_sasa_free - cof_sasa_prot
            summary_rows.append(
                {
                    "pdb_id": pid,
                    "drug_name": st["drug_name"],
                    "program": st["program"],
                    "mechanism": st["mechanism"],
                    "cns_class": st["cns_class"],
                    "lig_id": "NONE",
                    "cof_id": st["cof_id"],
                    "resolution_A": round(res_a, 2),
                    "release_date": rel_date,
                    "pmid": st["pmid"],
                    "rmsd_7s1p_cat_A": round(rmsd_7s1p_cat, 3),
                    "rmsd_7s1p_full_A": round(rmsd_7s1p_full, 3),
                    "rmsd_9zl3_cat_A": round(rmsd_9zl3_cat, 3),
                    "lig_heavy_atoms": 0,
                    "lig_sasa_free_A2": 0.0,
                    "lig_bsa_total_A2": 0.0,
                    "lig_bsa_total_960_A2": 0.0,
                    "lig_burial_pct": 0.0,
                    "lig_bsa_prmt5_direct_A2": 0.0,
                    "lig_bsa_cof_direct_A2": 0.0,
                    "lig_bsa_cof_marginal_A2": 0.0,
                    "cof_direct_share_pct": 0.0,
                    "lig_bsa_mep50_A2": 0.0,
                    "cof_burial_pct": round(100.0 * cof_bsa / cof_sasa_free, 2),
                    "min_dist_cof_sulfur_A": np.nan,
                    "min_dist_cof_methyl_A": np.nan,
                    "d_mta_cs_7s1p_sfg_cg_A": np.nan,
                    "d_mta_cs_9mgq_sfg_cg_A": np.nan,
                    "min_dist_7s1p_sfg_ne_A": np.nan,
                    "min_dist_7s1p_sfg_tail9_A": np.nan,
                    "clashes_7s1p_lt25": 0,
                    "clashes_7s1p_lt30": 0,
                    "closest_lig_atom_7s1p_ne": "",
                    "min_dist_9mgq_sfg_ne_A": np.nan,
                    "clashes_9mgq_lt25": 0,
                    "clashes_9mgq_lt30": 0,
                    "d_Phe327_A": np.nan,
                    "d_Lys333_A": np.nan,
                    "d_Glu435_A": np.nan,
                    "d_Leu437_A": np.nan,
                    "d_Glu444_A": np.nan,
                    "d_Ser578_A": np.nan,
                    "d_Trp579_A": np.nan,
                    "n_pocket_residues_4A": 0,
                    "jaccard_vs_9ZL4": np.nan,
                    "jaccard_vs_9YD6": np.nan,
                    "jaccard_vs_9MGL": np.nan,
                    "mean_lig_bfactor": np.nan,
                }
            )
            continue

        lig_c, lig_e, lig_atoms = extract_subset(
            atoms, lambda a: a["group"] == "HETATM" and a["chain"] == "A" and a["comp_id"] == st["lig_id"]
        )
        assert len(lig_atoms) > 0, f"No ligand atoms for {pid} {st['lig_id']}"

        # 160-point SASA decomposition
        lig_free = compute_group_sasa(lig_c, lig_e, np.zeros((0, 3)), [], n_points=160)
        prmt5_cof_c = np.vstack([prmt5_c, cof_c])
        prmt5_cof_e = prmt5_e + cof_e
        lig_bound = compute_group_sasa(lig_c, lig_e, prmt5_cof_c, prmt5_cof_e, n_points=160)
        lig_prmt5_only = compute_group_sasa(lig_c, lig_e, prmt5_c, prmt5_e, n_points=160)
        lig_cof_only = compute_group_sasa(lig_c, lig_e, cof_c, cof_e, n_points=160)
        lig_mep50_only = compute_group_sasa(lig_c, lig_e, mep50_c, mep50_e, n_points=160)

        # 960-point convergence audit
        lig_free_960 = compute_group_sasa(lig_c, lig_e, np.zeros((0, 3)), [], n_points=960)
        lig_bound_960 = compute_group_sasa(lig_c, lig_e, prmt5_cof_c, prmt5_cof_e, n_points=960)
        bsa_total = lig_free - lig_bound
        bsa_total_960 = lig_free_960 - lig_bound_960
        abs_diff_960 = abs(bsa_total - bsa_total_960)
        convergence_diffs.append(abs_diff_960)
        convergence_rel_pcts.append((100.0 * abs_diff_960 / bsa_total, pid))

        bsa_prmt5_direct = lig_free - lig_prmt5_only
        bsa_cof_direct = lig_free - lig_cof_only
        bsa_cof_marginal = lig_prmt5_only - lig_bound
        bsa_mep50 = lig_free - lig_mep50_only

        cof_sasa_tern = compute_group_sasa(cof_c, cof_e, np.vstack([prmt5_c, lig_c]), prmt5_e + lig_e, n_points=160)
        cof_burial_pct = 100.0 * (cof_sasa_free - cof_sasa_tern) / cof_sasa_free

        # Minimum distance to cofactor sulfur (MTA.S5' / SFG.CD) & methyl (MTA.CS / SFG.NE)
        if st["cof_id"] == "MTA":
            d_cof_s = float(np.min(np.linalg.norm(lig_c - cof_map["S5'"], axis=1)))
            d_cof_m = float(np.min(np.linalg.norm(lig_c - cof_map["CS"], axis=1)))
            cs_sup_7s1p = cof_map["CS"] @ R_7s1p.T + t_7s1p
            cs_sup_9mgq = cof_map["CS"] @ R_9mgq.T + t_9mgq
            d_cs_cg_7s1p = float(np.linalg.norm(cs_sup_7s1p - sfg_7s1p["CG"]))
            d_cs_cg_9mgq = float(np.linalg.norm(cs_sup_9mgq - sfg_9mgq["CG"]))
            mta_cs_cg_audit[pid] = {
                "mechanism": st["mechanism"],
                "d_mta_cs_7s1p_sfg_cg_A": round(d_cs_cg_7s1p, 2),
                "d_mta_cs_9mgq_sfg_cg_A": round(d_cs_cg_9mgq, 2),
            }
        else:
            d_cof_s = float(np.min(np.linalg.norm(lig_c - cof_map["CD"], axis=1)))
            d_cof_m = float(np.min(np.linalg.norm(lig_c - cof_map["NE"], axis=1)))
            d_cs_cg_7s1p = np.nan
            d_cs_cg_9mgq = np.nan

        # Superpose ligand onto 7S1P (catalytic-core Kabsch) and measure SFG steric clash
        lig_sup_7s1p = lig_c @ R_7s1p.T + t_7s1p
        dists_ne_7s1p = np.linalg.norm(lig_sup_7s1p - sfg_7s1p["NE"], axis=1)
        idx_ne = int(np.argmin(dists_ne_7s1p))
        d_7s1p_ne = float(dists_ne_7s1p[idx_ne])
        closest_atom_ne = f"{lig_atoms[idx_ne]['atom_id']}({lig_atoms[idx_ne]['element']})"

        tail9_7s1p_coords = np.vstack([sfg_7s1p[k] for k in SFG_TAIL_9_ATOMS])
        dmat_7s1p = np.linalg.norm(lig_sup_7s1p[:, None, :] - tail9_7s1p_coords[None, :, :], axis=2)
        d_7s1p_tail9 = float(np.min(dmat_7s1p))
        cl_7s1p_25 = int(np.sum(dmat_7s1p < 2.50))
        cl_7s1p_30 = int(np.sum(dmat_7s1p < 3.00))

        # Cross-check on 9MGQ (1.85 A ternary SFG)
        lig_sup_9mgq = lig_c @ R_9mgq.T + t_9mgq
        d_9mgq_ne = float(np.min(np.linalg.norm(lig_sup_9mgq - sfg_9mgq["NE"], axis=1)))
        tail9_9mgq_coords = np.vstack([sfg_9mgq[k] for k in SFG_TAIL_9_ATOMS])
        dmat_9mgq = np.linalg.norm(lig_sup_9mgq[:, None, :] - tail9_9mgq_coords[None, :, :], axis=2)
        cl_9mgq_25 = int(np.sum(dmat_9mgq < 2.50))
        cl_9mgq_30 = int(np.sum(dmat_9mgq < 3.00))

        # Per-residue minimum heavy-atom distances (chain A)
        res_coords: dict[int, list[np.ndarray]] = defaultdict(list)
        res_names: dict[int, str] = {}
        for a in prmt5_atoms:
            res_coords[a["seq_id"]].append(a["coord"])
            res_names[a["seq_id"]] = a["comp_id"]

        pocket_set: set[int] = set()
        res_min_d: dict[int, float] = {}
        for seq_id, pts in res_coords.items():
            rc = np.vstack(pts)
            md = float(np.min(np.linalg.norm(lig_c[:, None, :] - rc[None, :, :], axis=2)))
            res_min_d[seq_id] = md
            if md <= 4.0:
                pocket_set.add(seq_id)
                pocket_residue_details[seq_id]["resn"] = res_names[seq_id]
                pocket_residue_details[seq_id]["complexes"][pid] = round(md, 2)
                pocket_residue_details[seq_id]["min_dists"].append(md)
        pocket_contact_sets[pid] = pocket_set

        mean_bf = float(np.mean([a["b_factor"] for a in lig_atoms]))

        row = {
            "pdb_id": pid,
            "drug_name": st["drug_name"],
            "program": st["program"],
            "mechanism": st["mechanism"],
            "cns_class": st["cns_class"],
            "lig_id": st["lig_id"],
            "cof_id": st["cof_id"],
            "resolution_A": round(res_a, 2),
            "release_date": rel_date,
            "pmid": st["pmid"],
            "rmsd_7s1p_cat_A": round(rmsd_7s1p_cat, 3),
            "rmsd_7s1p_full_A": round(rmsd_7s1p_full, 3),
            "rmsd_9zl3_cat_A": round(rmsd_9zl3_cat, 3),
            "lig_heavy_atoms": len(lig_atoms),
            "lig_sasa_free_A2": round(lig_free, 2),
            "lig_bsa_total_A2": round(bsa_total, 2),
            "lig_bsa_total_960_A2": round(bsa_total_960, 2),
            "lig_burial_pct": round(100.0 * bsa_total / lig_free, 2),
            "lig_bsa_prmt5_direct_A2": round(bsa_prmt5_direct, 2),
            "lig_bsa_cof_direct_A2": round(bsa_cof_direct, 2),
            "lig_bsa_cof_marginal_A2": round(bsa_cof_marginal, 2),
            "cof_direct_share_pct": round(100.0 * bsa_cof_direct / bsa_total, 2),
            "lig_bsa_mep50_A2": round(bsa_mep50, 2),
            "cof_burial_pct": round(cof_burial_pct, 2),
            "min_dist_cof_sulfur_A": round(d_cof_s, 2),
            "min_dist_cof_methyl_A": round(d_cof_m, 2),
            "d_mta_cs_7s1p_sfg_cg_A": round(d_cs_cg_7s1p, 2) if not math.isnan(d_cs_cg_7s1p) else np.nan,
            "d_mta_cs_9mgq_sfg_cg_A": round(d_cs_cg_9mgq, 2) if not math.isnan(d_cs_cg_9mgq) else np.nan,
            "min_dist_7s1p_sfg_ne_A": round(d_7s1p_ne, 2),
            "min_dist_7s1p_sfg_tail9_A": round(d_7s1p_tail9, 2),
            "clashes_7s1p_lt25": cl_7s1p_25,
            "clashes_7s1p_lt30": cl_7s1p_30,
            "closest_lig_atom_7s1p_ne": closest_atom_ne,
            "min_dist_9mgq_sfg_ne_A": round(d_9mgq_ne, 2),
            "clashes_9mgq_lt25": cl_9mgq_25,
            "clashes_9mgq_lt30": cl_9mgq_30,
            "n_pocket_residues_4A": len(pocket_set),
            "mean_lig_bfactor": round(mean_bf, 2),
        }
        for label, rnum in KEY_RESIDUES:
            row[f"d_{label}_A"] = round(res_min_d.get(rnum, np.nan), 2)
        summary_rows.append(row)

    # Populate Jaccard similarities vs 9ZL4, 9YD6, 9MGL
    def jaccard(a: set[int], b: set[int]) -> float:
        return round(len(a & b) / float(len(a | b)), 3) if (a or b) else 0.0

    for row in summary_rows:
        pid = row["pdb_id"]
        if pid in pocket_contact_sets:
            s = pocket_contact_sets[pid]
            row["jaccard_vs_9ZL4"] = jaccard(s, pocket_contact_sets["9ZL4"])
            row["jaccard_vs_9YD6"] = jaccard(s, pocket_contact_sets["9YD6"])
            row["jaccard_vs_9MGL"] = jaccard(s, pocket_contact_sets["9MGL"])

    # ASU symmetry audit on 9N3R (Chain A vs Chain C) & secondary ligand copy audit on 9ZL4 (B:401)
    a_9n3r = parsed_atoms["9N3R"]
    c_prmt5_c, c_prmt5_e, _ = extract_subset(a_9n3r, lambda a: a["group"] == "ATOM" and a["chain"] == "C")
    c_cof_c, c_cof_e, _ = extract_subset(a_9n3r, lambda a: a["group"] == "HETATM" and a["chain"] == "C" and a["comp_id"] == "MTA")
    c_lig_c, c_lig_e, _ = extract_subset(a_9n3r, lambda a: a["group"] == "HETATM" and a["chain"] == "C" and a["comp_id"] == "A1BV0")
    c_lig_free = compute_group_sasa(c_lig_c, c_lig_e, np.zeros((0, 3)), [], n_points=160)
    c_lig_bound = compute_group_sasa(c_lig_c, c_lig_e, np.vstack([c_prmt5_c, c_cof_c]), c_prmt5_e + c_cof_e, n_points=160)
    c_lig_cof = compute_group_sasa(c_lig_c, c_lig_e, c_cof_c, c_cof_e, n_points=160)
    row_9n3r_a = next(r for r in summary_rows if r["pdb_id"] == "9N3R")
    asu_9n3r_audit = {
        "chain_A_total_bsa_A2": row_9n3r_a["lig_bsa_total_A2"],
        "chain_C_total_bsa_A2": round(c_lig_free - c_lig_bound, 2),
        "delta_total_bsa_A2": round((c_lig_free - c_lig_bound) - row_9n3r_a["lig_bsa_total_A2"], 2),
        "chain_A_cof_direct_bsa_A2": row_9n3r_a["lig_bsa_cof_direct_A2"],
        "chain_C_cof_direct_bsa_A2": round(c_lig_free - c_lig_cof, 2),
        "delta_cof_direct_bsa_A2": round((c_lig_free - c_lig_cof) - row_9n3r_a["lig_bsa_cof_direct_A2"], 2),
    }

    # Secondary ligand copy audit on 9ZL4 (A1C4I B:401 on MEP50 surface)
    a_9zl4 = parsed_atoms["9ZL4"]
    b_lig_c, b_lig_e, _ = extract_subset(a_9zl4, lambda a: a["group"] == "HETATM" and a["chain"] == "B" and a["comp_id"] == "A1C4I")
    a_prmt5_c, a_prmt5_e, _ = extract_subset(a_9zl4, lambda a: a["group"] == "ATOM" and a["chain"] == "A")
    b_mep50_c, b_mep50_e, _ = extract_subset(a_9zl4, lambda a: a["group"] == "ATOM" and a["chain"] == "B")
    b_free = compute_group_sasa(b_lig_c, b_lig_e, np.zeros((0, 3)), [], n_points=160)
    b_on_mep50 = compute_group_sasa(b_lig_c, b_lig_e, b_mep50_c, b_mep50_e, n_points=160)
    b_min_dist_prmt5 = float(np.min(np.linalg.norm(b_lig_c[:, None, :] - a_prmt5_c[None, :, :], axis=2)))
    zl4_secondary_copy_audit = {
        "site": "A1C4I B:401 (crystal-packing / peripheral MEP50 surface site, excluded from catalytic pocket metrics)",
        "burial_on_mep50_A2": round(b_free - b_on_mep50, 2),
        "burial_pct_on_mep50": round(100.0 * (b_free - b_on_mep50) / b_free, 2),
        "min_dist_to_prmt5_chainA_A": round(b_min_dist_prmt5, 2),
    }

    # Biological assembly (heterooctamer 4x PRMT5:MEP50) ablation on 9YD6 and 9ZL3
    sym_audit: dict[str, Any] = {}
    for rep_pid, rep_lig in [("9YD6", "A1CUT"), ("9ZL3", "A1C37")]:
        sym_info = parse_cif_symmetry_mates(PDB_CACHE / f"{rep_pid}.cif")
        rep_atoms = parsed_atoms[rep_pid]
        lig_c, lig_e, _ = extract_subset(rep_atoms, lambda a: a["group"] == "HETATM" and a["chain"] == "A" and a["comp_id"] == rep_lig)
        prot_c, prot_e, _ = extract_subset(rep_atoms, lambda a: a["group"] == "ATOM" and a["chain"] in ("A", "B"))
        mate_min_dists = []
        mate_coords_list = []
        mate_els_list = []
        for oid, (mat, vec) in sym_info["operators"].items():
            # Skip identity operator
            if np.allclose(mat, np.eye(3), atol=1e-4) and np.allclose(vec, np.zeros(3), atol=1e-4):
                continue
            trans = prot_c @ mat.T + vec
            md = float(np.min(np.linalg.norm(lig_c[:, None, :] - trans[None, :, :], axis=2)))
            mate_min_dists.append(round(md, 2))
            if md < 10.0:
                mate_coords_list.append(trans)
                mate_els_list.extend(prot_e)
        if mate_coords_list:
            mc = np.vstack(mate_coords_list)
            bsa_mates = compute_group_sasa(lig_c, lig_e, np.zeros((0, 3)), [], n_points=160) - compute_group_sasa(lig_c, lig_e, mc, mate_els_list, n_points=160)
        else:
            bsa_mates = 0.0
        sym_audit[rep_pid] = {
            "oligomeric_details": sym_info["oligomeric_details"],
            "oligomeric_count": sym_info["oligomeric_count"],
            "n_symmetry_operators": len(sym_info["operators"]),
            "min_dist_lig_to_symmetry_protomers_A": min(mate_min_dists) if mate_min_dists else None,
            "lig_bsa_against_symmetry_protomers_A2": round(bsa_mates, 2),
        }

    # Mann-Whitney U test: 12 MTA-cooperative vs 2 SAM-cooperative on d_SFG_NE (7S1P and 9MGQ)
    mta_d_7s1p = [r["min_dist_7s1p_sfg_ne_A"] for r in summary_rows if r["mechanism"] == "MTA-cooperative"]
    sam_d_7s1p = [r["min_dist_7s1p_sfg_ne_A"] for r in summary_rows if r["mechanism"] == "SAM-cooperative"]
    mta_d_9mgq = [r["min_dist_9mgq_sfg_ne_A"] for r in summary_rows if r["mechanism"] == "MTA-cooperative"]
    sam_d_9mgq = [r["min_dist_9mgq_sfg_ne_A"] for r in summary_rows if r["mechanism"] == "SAM-cooperative"]
    mw_7s1p = stats.mannwhitneyu(mta_d_7s1p, sam_d_7s1p, alternative="less")
    mw_9mgq = stats.mannwhitneyu(mta_d_9mgq, sam_d_9mgq, alternative="less")

    # Also test MTA-direct BSA and PRMT5-direct BSA between MTA-cooperative and SAM-cooperative
    mta_cof_bsa = [r["lig_bsa_cof_direct_A2"] for r in summary_rows if r["mechanism"] == "MTA-cooperative"]
    sam_cof_bsa = [r["lig_bsa_cof_direct_A2"] for r in summary_rows if r["mechanism"] == "SAM-cooperative"]
    mta_prot_bsa = [r["lig_bsa_prmt5_direct_A2"] for r in summary_rows if r["mechanism"] == "MTA-cooperative"]
    mta_cs_7s1p_vals = [v["d_mta_cs_7s1p_sfg_cg_A"] for v in mta_cs_cg_audit.values() if v["mechanism"] == "MTA-cooperative"]
    mta_cs_9mgq_vals = [v["d_mta_cs_9mgq_sfg_cg_A"] for v in mta_cs_cg_audit.values() if v["mechanism"] == "MTA-cooperative"]

    print("[3/5] Running live UniProt PRMT1-9 5-motif-anchored catalytic-domain alignment...")
    paralog_seqs = {gene: fetch_uniprot_fasta(acc) for gene, acc in PRMT_PARALOGS}
    prmt5_seq = paralog_seqs["PRMT5"]
    cat_start, cat_end = PRMT_MOTIF_ANCHORS["PRMT5"]["cat_span"]
    cat_len = cat_end - cat_start + 1

    paralog_res_maps: dict[str, dict[int, str]] = {"PRMT5": {i + 1: aa for i, aa in enumerate(prmt5_seq)}}
    paralog_scores: dict[str, dict[str, Any]] = {}
    for gene, acc in PRMT_PARALOGS:
        if gene == "PRMT5":
            continue
        score, a1, a2 = motif_anchored_prmt_align(prmt5_seq, paralog_seqs[gene], gene)
        pos1 = cat_start
        rmap: dict[int, str] = {}
        matches = 0
        aligned_non_gap = 0
        for c1, c2 in zip(a1, a2):
            if c1 != "-":
                rmap[pos1] = c2
                if c2 != "-":
                    aligned_non_gap += 1
                    if c1 == c2:
                        matches += 1
                pos1 += 1
        assert pos1 - 1 == cat_end, f"Alignment span mismatch for {gene}"
        paralog_res_maps[gene] = rmap
        paralog_scores[gene] = {
            "uniprot": acc,
            "length": len(paralog_seqs[gene]),
            "active_cat_span": f"{PRMT_MOTIF_ANCHORS[gene]['cat_span'][0]}-{PRMT_MOTIF_ANCHORS[gene]['cat_span'][1]}",
            "blosum62_score": round(score, 1),
            "aligned_prmt5_start": cat_start,
            "aligned_prmt5_end": pos1 - 1,
            "aligned_non_gap_columns": aligned_non_gap,
            "aligned_column_identity_pct": round(100.0 * matches / max(1, aligned_non_gap), 1),
            "full_cat_domain_identity_pct": round(100.0 * matches / float(cat_len), 1),
        }

    # Sanity assertions: E435, E444, W579 must align at 100% (8/8) with zero gaps across FSW/THW
    for must_100, aa_req in [(435, "E"), (444, "E"), (579, "W")]:
        obs_aas = [paralog_res_maps[g][must_100] for g, _ in PRMT_PARALOGS[1:]]
        assert all(x == aa_req for x in obs_aas), f"Motif alignment failed at {aa_req}{must_100}: {obs_aas}"
    for no_gap_pos in (326, 327, 333, 435, 437, 439, 444, 577, 578, 579, 580):
        obs_aas = [paralog_res_maps[g][no_gap_pos] for g, _ in PRMT_PARALOGS[1:]]
        assert "-" not in obs_aas, f"Unexpected gap at PRMT5 pos {no_gap_pos}: {obs_aas}"

    # Build consensus pocket contacts CSV (>= 7/14 complexes, plus all residues in >= 1 complex flagged)
    pocket_rows: list[dict[str, Any]] = []
    for seq_id in sorted(pocket_residue_details.keys()):
        info = pocket_residue_details[seq_id]
        n_comp = len(info["complexes"])
        n_mta = sum(1 for pid in info["complexes"] if pid not in ("9MGL", "9MGQ"))
        n_sam = sum(1 for pid in info["complexes"] if pid in ("9MGL", "9MGQ"))
        wt_aa = prmt5_seq[seq_id - 1] if 1 <= seq_id <= len(prmt5_seq) else "?"
        prow: dict[str, Any] = {
            "prmt5_pos": seq_id,
            "resn3": info["resn"],
            "prmt5_aa": wt_aa,
            "n_complexes_of_14": n_comp,
            "n_mta_of_12": n_mta,
            "n_sam_of_2": n_sam,
            "is_consensus_ge7": n_comp >= 7,
            "mean_min_dist_A": round(float(np.mean(info["min_dists"])), 2),
        }
        ident_other = 0
        for gene, _ in PRMT_PARALOGS[1:]:
            aa_p = paralog_res_maps[gene].get(seq_id, "-")
            prow[f"{gene}_aa"] = aa_p
            if aa_p == wt_aa:
                ident_other += 1
        prow["paralog_identity_count_of_8"] = ident_other
        prow["paralog_conservation_pct"] = round(100.0 * ident_other / 8.0, 1)
        prow["is_prmt5_unique_anchor"] = (n_comp >= 7) and (ident_other == 0)
        pocket_rows.append(prow)

    print("[4/5] Fetching live NCBI ClinVar PRMT5 missense variants & mapping onto 5 3D complexes...")
    clinvar_vars = fetch_clinvar_prmt5_missense(prmt5_seq)
    map_pdbs = [
        ("9YD6", "A1CUT", "MTA"),
        ("9ZL4", "A1C4I", "MTA"),
        ("9T43", "A1JTI", "MTA"),
        ("9MGL", "A1BLM", "MTA"),
        ("7S1P", None, "SFG"),
    ]
    # Precompute residue heavy-atom coordinates for each of the 5 target PDBs
    pdb_res_coords: dict[str, dict[int, np.ndarray]] = {}
    pdb_lig_coords: dict[str, np.ndarray] = {}
    pdb_cof_coords: dict[str, np.ndarray] = {}
    for pid, lcode, cof in map_pdbs:
        at = parsed_atoms[pid]
        rmap_c: dict[int, list[np.ndarray]] = defaultdict(list)
        for a in at:
            if a["group"] == "ATOM" and a["chain"] == "A":
                rmap_c[a["seq_id"]].append(a["coord"])
        pdb_res_coords[pid] = {k: np.vstack(v) for k, v in rmap_c.items()}
        if lcode:
            pdb_lig_coords[pid], _, _ = extract_subset(
                at, lambda a, lc=lcode: a["group"] == "HETATM" and a["chain"] == "A" and a["comp_id"] == lc
            )
        pdb_cof_coords[pid], _, _ = extract_subset(
            at, lambda a, cf=cof: a["group"] == "HETATM" and a["chain"] == "A" and a["comp_id"] == cf
        )

    clinvar_rows: list[dict[str, Any]] = []
    for v in clinvar_vars:
        pos = v["pos"]
        crow = dict(v)
        modeled = pos in pdb_res_coords["9YD6"]
        crow["modeled_in_9YD6"] = modeled
        crow["domain"] = (
            "N-terminal TIM-barrel" if pos <= 292 else
            "Rossmann methyltransferase" if pos <= 485 else
            "C-terminal beta-barrel"
        )
        for pid, lcode, _ in map_pdbs:
            rc = pdb_res_coords[pid].get(pos)
            if rc is None:
                if lcode:
                    crow[f"d_{pid}_lig_A"] = np.nan
                crow[f"d_{pid}_cof_A"] = np.nan
            else:
                if lcode:
                    d_l = float(np.min(np.linalg.norm(rc[:, None, :] - pdb_lig_coords[pid][None, :, :], axis=2)))
                    crow[f"d_{pid}_lig_A"] = round(d_l, 2)
                d_c = float(np.min(np.linalg.norm(rc[:, None, :] - pdb_cof_coords[pid][None, :, :], axis=2)))
                crow[f"d_{pid}_cof_A"] = round(d_c, 2)
        all_site_dists = [
            crow.get("d_9YD6_lig_A"), crow.get("d_9YD6_cof_A"),
            crow.get("d_9ZL4_lig_A"), crow.get("d_9ZL4_cof_A"),
            crow.get("d_9T43_lig_A"), crow.get("d_9T43_cof_A"),
            crow.get("d_9MGL_lig_A"), crow.get("d_9MGL_cof_A"),
            crow.get("d_7S1P_cof_A"),
        ]
        min_any = min(
            [x for x in all_site_dists if isinstance(x, (int, float)) and not math.isnan(x)],
            default=np.nan,
        )
        crow["min_dist_any_site_A"] = round(min_any, 2) if not math.isnan(min_any) else np.nan
        crow["within_8A_active_site"] = (not math.isnan(min_any)) and (min_any <= 8.0)
        crow["within_5A_active_site"] = (not math.isnan(min_any)) and (min_any <= 5.0)
        clinvar_rows.append(crow)

    # Exact baseline probability of observing 0/45 variants <= 5.0 A under uniform residue sampling
    modeled_positions_9yd6 = sorted(pdb_res_coords["9YD6"].keys())
    n_res_within_5a_any = 0
    for pos in modeled_positions_9yd6:
        ds = []
        for pid, lcode, _ in map_pdbs:
            rc = pdb_res_coords[pid].get(pos)
            if rc is None:
                continue
            if lcode:
                ds.append(float(np.min(np.linalg.norm(rc[:, None, :] - pdb_lig_coords[pid][None, :, :], axis=2))))
            ds.append(float(np.min(np.linalg.norm(rc[:, None, :] - pdb_cof_coords[pid][None, :, :], axis=2))))
        if ds and min(ds) <= 5.0:
            n_res_within_5a_any += 1
    n_mod_cv = sum(1 for r in clinvar_rows if r["modeled_in_9YD6"])
    p_uniform_zero_5a = ((len(modeled_positions_9yd6) - n_res_within_5a_any) / float(len(modeled_positions_9yd6))) ** n_mod_cv

    print("[5/5] Writing CSVs and forensics audit JSON...")
    def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
        if not rows:
            return
        fields = list(rows[0].keys())
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            for r in rows:
                clean = {k: ("" if isinstance(val, float) and math.isnan(val) else val) for k, val in r.items()}
                w.writerow(clean)

    write_csv(ROOT / "prmt5_sasa_summary.csv", summary_rows)
    write_csv(ROOT / "prmt5_pocket_contacts.csv", pocket_rows)
    write_csv(ROOT / "prmt5_clinvar_3d.csv", clinvar_rows)

    consensus_rows = [r for r in pocket_rows if r["is_consensus_ge7"]]
    unique_anchors = [f"{r['prmt5_aa']}{r['prmt5_pos']}" for r in consensus_rows if r["is_prmt5_unique_anchor"]]
    unique_gap_free_anchors = [
        f"{r['prmt5_aa']}{r['prmt5_pos']}"
        for r in consensus_rows
        if r["is_prmt5_unique_anchor"] and all(r[f"{g}_aa"] != "-" for g, _ in PRMT_PARALOGS[1:])
    ]
    conserved_anchors = [f"{r['prmt5_aa']}{r['prmt5_pos']}" for r in consensus_rows if r["paralog_identity_count_of_8"] >= 6]
    near_site_vars = [r for r in clinvar_rows if r["within_8A_active_site"]]
    amg193_9c10_set = pocket_contact_sets["9C10"]
    amg193_unique_all = [
        f"{r['prmt5_aa']}{r['prmt5_pos']}"
        for r in consensus_rows
        if r["is_prmt5_unique_anchor"] and r["prmt5_pos"] in amg193_9c10_set
    ]
    amg193_unique_gap_free = [
        f"{r['prmt5_aa']}{r['prmt5_pos']}"
        for r in consensus_rows
        if r["is_prmt5_unique_anchor"]
        and all(r[f"{g}_aa"] != "-" for g, _ in PRMT_PARALOGS[1:])
        and r["prmt5_pos"] in amg193_9c10_set
    ]
    max_rel_pct, max_rel_pdb = max(convergence_rel_pcts)

    audit = {
        "n_structures_total": len(STRUCTURES),
        "n_inhibitor_complexes": 14,
        "n_mta_cooperative": 12,
        "n_sam_cooperative": 2,
        "n_holo_reference": 1,
        "shared_ca_full_count": len(shared_full),
        "shared_ca_full_range": f"{min(shared_full)}-{max(shared_full)}",
        "shared_ca_catalytic_count": len(shared_cat),
        "shared_ca_catalytic_range": f"{min(shared_cat)}-{max(shared_cat)}",
        "sasa_probe_radius_A": 1.40,
        "sasa_grid_primary": 160,
        "sasa_grid_convergence": 960,
        "sasa_160_vs_960_max_abs_diff_A2": round(max(convergence_diffs), 3),
        "sasa_160_vs_960_mean_abs_diff_A2": round(float(np.mean(convergence_diffs)), 3),
        "sasa_160_vs_960_max_rel_diff_pct": round(max_rel_pct, 2),
        "sasa_160_vs_960_max_rel_diff_pdb": max_rel_pdb,
        "sfg_non_adenosine_tail9_atoms": SFG_TAIL_9_ATOMS,
        "sfg_homocysteine_tail7_atoms": SFG_HOMOCYS_7_ATOMS,
        "sfg_transferable_methyl_mimic_atom": SFG_METHYL_MIMIC_ATOM,
        "mta_cs_to_sfg_cg_7s1p_range_A": [round(min(mta_cs_7s1p_vals), 2), round(max(mta_cs_7s1p_vals), 2)],
        "mta_cs_to_sfg_cg_7s1p_median_A": round(float(np.median(mta_cs_7s1p_vals)), 2),
        "mta_cs_to_sfg_cg_9mgq_range_A": [round(min(mta_cs_9mgq_vals), 2), round(max(mta_cs_9mgq_vals), 2)],
        "mta_cs_to_sfg_cg_9mgq_median_A": round(float(np.median(mta_cs_9mgq_vals)), 2),
        "mta_cs_to_sfg_cg_per_pdb": mta_cs_cg_audit,
        "mta_cooperative_sfg_ne_7s1p_median_A": round(float(np.median(mta_d_7s1p)), 2),
        "mta_cooperative_sfg_ne_7s1p_range_A": [round(min(mta_d_7s1p), 2), round(max(mta_d_7s1p), 2)],
        "sam_cooperative_sfg_ne_7s1p_range_A": [round(min(sam_d_7s1p), 2), round(max(sam_d_7s1p), 2)],
        "mannwhitney_7s1p_sfg_ne_U": float(mw_7s1p.statistic),
        "mannwhitney_7s1p_sfg_ne_p": round(float(mw_7s1p.pvalue), 6),
        "mta_cooperative_sfg_ne_9mgq_median_A": round(float(np.median(mta_d_9mgq)), 2),
        "mta_cooperative_sfg_ne_9mgq_range_A": [round(min(mta_d_9mgq), 2), round(max(mta_d_9mgq), 2)],
        "sam_cooperative_sfg_ne_9mgq_range_A": [round(min(sam_d_9mgq), 2), round(max(sam_d_9mgq), 2)],
        "mannwhitney_9mgq_sfg_ne_U": float(mw_9mgq.statistic),
        "mannwhitney_9mgq_sfg_ne_p": round(float(mw_9mgq.pvalue), 6),
        "mta_cooperative_cof_direct_bsa_mean_A2": round(float(np.mean(mta_cof_bsa)), 2),
        "mta_cooperative_cof_direct_bsa_range_A2": [round(min(mta_cof_bsa), 2), round(max(mta_cof_bsa), 2)],
        "mta_cooperative_prmt5_direct_bsa_range_A2": [round(min(mta_prot_bsa), 2), round(max(mta_prot_bsa), 2)],
        "sam_cooperative_cof_direct_bsa_range_A2": [round(min(sam_cof_bsa), 2), round(max(sam_cof_bsa), 2)],
        "asu_9n3r_symmetry_audit": asu_9n3r_audit,
        "zl4_secondary_ligand_audit": zl4_secondary_copy_audit,
        "biological_assembly_heterooctamer_audit": sym_audit,
        "paralog_alignment_method": (
            "5-motif-anchored piecewise Gotoh affine-gap BLOSUM62 alignment (alpha-Y Gatekeeper/K333, "
            "Motif I, Post-I, Double-E E-X8-E, and FSW/THW/DHW/TCW substrate loop; tandem-duplicated "
            "PRMT7 and PRMT9 restricted to active N-terminal catalytic modules, verified against PDB "
            "6NT2 [38-CA RMSD 1.16 A], 4C4A, and 6PDM)."
        ),
        "paralog_alignments": paralog_scores,
        "n_total_pocket_residues_ge1": len(pocket_rows),
        "n_consensus_pocket_residues_ge7": len(consensus_rows),
        "prmt5_unique_selectivity_anchors": unique_anchors,
        "prmt5_unique_gap_free_motif_anchors": unique_gap_free_anchors,
        "amg193_9c10_unique_anchors_le4A": amg193_unique_all,
        "amg193_9c10_unique_gap_free_anchors_le4A": amg193_unique_gap_free,
        "highly_conserved_catalytic_anchors_ge6_of_8": conserved_anchors,
        "clinvar_total_missense_canonical": len(clinvar_rows),
        "clinvar_modeled_in_9YD6": n_mod_cv,
        "prmt5_modeled_residues_9YD6": len(modeled_positions_9yd6),
        "prmt5_modeled_residues_within_5A_any_site": n_res_within_5a_any,
        "clinvar_uniform_p_zero_within_5A": round(p_uniform_zero_5a, 4),
        "clinvar_within_8A_active_site": [
            {
                "variant": r["variant"],
                "significance": r["clinical_significance"],
                "d_9YD6_lig_A": r["d_9YD6_lig_A"],
                "d_9ZL4_lig_A": r["d_9ZL4_lig_A"],
                "d_9T43_lig_A": r["d_9T43_lig_A"],
                "d_9MGL_lig_A": r["d_9MGL_lig_A"],
                "d_9YD6_cof_A": r["d_9YD6_cof_A"],
                "d_7S1P_cof_A": r["d_7S1P_cof_A"],
                "min_dist_any_site_A": r["min_dist_any_site_A"],
            }
            for r in near_site_vars
        ],
    }
    (ROOT / "prmt5_forensics_audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")

    # Concise printout
    print("\n=== SUMMARY TABLE (14 INHIBITOR COMPLEXES + 7S1P) ===")
    for r in summary_rows:
        if r["lig_id"] == "NONE":
            print(f"{r['pdb_id']} | {r['drug_name']:24s} | res={r['resolution_A']:.2f} | SFG burial={r['cof_burial_pct']:.1f}%")
            continue
        print(
            f"{r['pdb_id']} | {r['drug_name']:24s} | res={r['resolution_A']:.2f} | "
            f"BSA={r['lig_bsa_total_A2']:6.1f} ({r['lig_burial_pct']:4.1f}%) | "
            f"CofBSA={r['lig_bsa_cof_direct_A2']:5.1f} ({r['cof_direct_share_pct']:4.1f}%) | "
            f"dS={r['min_dist_cof_sulfur_A']:.2f} dNE7={r['min_dist_7s1p_sfg_ne_A']:.2f} dNE9={r['min_dist_9mgq_sfg_ne_A']:.2f} "
            f"cl9(<2.5)={r['clashes_9mgq_lt25']} | J_ZL4={r['jaccard_vs_9ZL4']:.2f}"
        )
    print(f"\n160 vs 960 SASA max abs diff: {audit['sasa_160_vs_960_max_abs_diff_A2']} A^2")
    print(f"Consensus pocket residues (>=7/14): {audit['n_consensus_pocket_residues_ge7']}")
    print(f"PRMT5-unique selectivity anchors (0/8 paralogs): {unique_anchors}")
    print(f"Conserved catalytic anchors (>=6/8 paralogs): {conserved_anchors}")
    print(f"ClinVar canonical missense: {audit['clinvar_total_missense_canonical']}, within 8A of active site: {len(near_site_vars)}")
    for v in audit["clinvar_within_8A_active_site"]:
        print("  ClinVar <=8A:", v)


if __name__ == "__main__":
    main()
