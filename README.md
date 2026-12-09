# Structural Determinants of MTA-Cooperative PRMT5 Inhibition, Translational Clinical Trajectory, and Brain-Penetrant Analog Design

Not yet passed internal AI review.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24941980.svg)](https://doi.org/10.5281/zenodo.24941980)
[![Verified Reproducible](https://github.com/jmbailey-bio/PRMT5-MTA-Cooperative-Allosteric/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/PRMT5-MTA-Cooperative-Allosteric/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Jacob M. Bailey (Independent Researcher; ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Zenodo Preprint DOI:** [10.5281/zenodo.24941980](https://doi.org/10.5281/zenodo.24941980)  
**Date:** December 7, 2026  

## Overview

This repository contains the complete reproducible codebase, empirical CSV/JSON datasets, 300-DPI publication figures, and typeset preprint ([PRMT5_MTA_Cooperative_Allosteric_Preprint.pdf](PRMT5_MTA_Cooperative_Allosteric_Preprint.pdf)) examining the structural, genetic, clinical, pharmacovigilance, and medicinal chemistry determinants of MTA-cooperative PRMT5 inhibition in *MTAP*-deleted cancers and glioblastoma.

## Key Quantitative Findings

| Modality | Scope | Headline Result |
| :--- | :--- | :--- |
| **3D Structural Forensics** | 15 human PRMT5:MEP50 crystal structures (1.71–2.85 Å; 6 discovery programs) | 12/12 MTA-cooperative inhibitors place a nitrogen atom 1.32–2.74 Å from superposed ternary sinefungin NE (PDB 9MGQ; median 2.25 Å) vs 3.61–3.74 Å for SAM-cooperative comparators (one-sided Mann–Whitney *U* = 0.0, *p* = 0.011); direct inhibitor–MTA BSA = 32.7–42.6 Å² (mean 35.7 Å²); MEP50 & heterooctamer mate BSA = 0.0 Å². |
| **Paralog Selectivity & Constraint** | 5-motif-anchored PRMT1–9 BLOSUM62 + Open Targets v4 + 48 ClinVar missense variants | 3/17 consensus pocket residues are universally conserved (E435, E444, W579 = 8/8 paralogs) while 9/17 are strictly PRMT5-unique (8 gap-free catalytic-motif anchors V326, F327, K333, L437, S439, F577, S578, F580 plus L312); *PRMT5* (LOEUF 0.275), *MAT2A* (0.177), *PRMT1* (0.222), and *CARM1* (0.301) are highly LoF-constrained; 0/45 modeled ClinVar missense variants fall ≤ 5.0 Å of the active site (*P*<sub>uniform</sub> = 0.035). |
| **Clinical Pipeline Audit** | ClinicalTrials.gov API v2 (54 interventional trials, N = 8,094) | 41/43 (95.3%) MTA-cooperative trials active vs 4/11 (36.4%) first-generation trials (Fisher *p* = 5.74 × 10⁻⁵; noting calendar-era confounding); 37/38 (97.4%) MTA-cooperative oncology trials universally require *MTAP* deletion (38/38 including conditional PTCL prescreening in NCT06137144); 2 Phase 2/3 registrational trials; 25/38 combination trials; 8 trials spanning CNS/GBM cohorts (3 active dedicated, 4 active multi-tumor, 1 terminated). |
| **Real-World Safety Baseline** | 8-Quarter FDA CDER FAERS (2024Q4–2026Q3, 2,881,294 unique cases) + DailyMed SPL | Both `CNS_Tumor` (TMZ N = 997 vs VOR N = 480: thrombocytopenia ROR 6.52, Haldane neutropenia ROR 59.84, Pancytopenia/Leukopenia/BMF ROR 44.64, null anemia ROR 0.67) and PS-linked `Strict_Glioma_Only` (N = 688 vs 233: ROR 9.64 / 23.12 / 42.52) separate cytotoxic cytopenias from vorasidenib transaminitis (29.4–41.6% vs 2.1–2.2%). Non-causal spontaneous reporting baseline without exposure denominators. |
| **CNS Analog Modeling** | 14 co-crystal benchmarks + 8 unsynthesized `1:R`-verified matched-pair hypotheses (PDB 9ZL4 & 9YD6) | 8/8 analogs pass 0 PRMT5:MTA clashes (< 2.50 Å), preserved 9MGQ SFG.NE rejection (2.04–2.37 Å), 0 PAINS, 0 Brenk alerts, Pfizer CNS-MPO 4.17–4.90 (+0.71 to +1.79 over clinical parents TNG456 and GTA182), and uncalibrated typed Vina-style contact proxy −8.62 to −10.27 a.u. (prioritizing Series B PRMT5-TRI-1/TRI-2). |

## Repository Manifest

### Portable Analysis & Build Scripts
- `pdb_prmt5_mta_sasa.py` — 15-structure Kabsch alignment, 160-pt/960-pt Shrake–Rupley SASA, SAM/SFG steric rejection, `d(MTA.CS, SFG.CG)` rotation audit, heterooctamer & ASU symmetry ablations, 5-motif-anchored PRMT1–9 BLOSUM62 conservation, and ClinVar 3D mapping.
- `validate_prmt5_analogs_rdkit.py` — 14-benchmark RDKit/Wager CNS-MPO audit, MCS-tethered MMFF94s parent coordinate-relaxation controls, properly typed uncalibrated static Vina-style contact proxy, and 3D validation of 8 unsynthesized `1:R`-verified analogs.
- `clinical_genetics_prmt5_audit.py` — Live ClinicalTrials.gov v2 interventional trial audit (including `m?folfirinox`, pan-RAS `RO7673396`, Inclusion-only CNS/GBM scanning, and universal vs conditional MTAP tiering) and Open Targets Platform v4 gnomAD genetic constraint panel.
- `faers_epigenetic_glioma_safety.py` — 8-quarter official FDA CDER FAERS ASCII deduplicated active-comparator analysis across `All Indications`, `CNS_Tumor`, and PS-linked `Strict_Glioma_Only` strata (auto-downloads missing quarterly ZIPs under `.cache/faers_ascii/`) plus DailyMed SPL XML warning extraction.
- `make_prmt5_figures.py` — Generates all four 300-DPI multi-panel figures (including the 2×4 RDKit 2D chemical structure grid in Figure 4D) strictly from tracked CSV/JSON files.
- `build_pdf.py` — Compiles `PRMT5_MTA_Cooperative_Allosteric_Preprint.md` into `PRMT5_MTA_Cooperative_Allosteric_Preprint.pdf` with embedded PDF metadata and automated font, Unicode, and SMILES integrity checks.

### Empirical Outputs & Deliverables
- `prmt5_sasa_summary.csv`, `prmt5_pocket_contacts.csv`, `prmt5_clinvar_3d.csv`, `prmt5_forensics_audit.json`
- `prmt5_benchmarks_rdkit.csv`, `prmt5_analogs_rdkit.csv`, `prmt5_rdkit_3d_audit.json`
- `prmt5_clinical_trials.csv`, `prmt5_clinical_trials_summary.json`, `prmt5_opentargets_constraint.csv`, `prmt5_opentargets_summary.json`
- `faers_prmt5_context_results.csv`, `faers_prmt5_label_audit.csv`, `faers_prmt5_audit.json`
- `figures/Figure1_PRMT5_MTA_Cooperativity_and_SAM_Rejection.png`
- `figures/Figure2_PRMT1_9_Paralog_Conservation_and_ClinVar_3D.png`
- `figures/Figure3_PRMT5_Clinical_Pipeline_and_FAERS_Cytopenia.png`
- `figures/Figure4_PRMT5_CNS_MPO_and_RDKit_Analogs.png`
- `PRMT5_MTA_Cooperative_Allosteric_Preprint.md` & `PRMT5_MTA_Cooperative_Allosteric_Preprint.pdf`

## Reproduction

All scripts are self-contained and cache remote downloads automatically under `.cache/`:

```bash
DEPS="--python 3.12 --with rdkit --with numpy --with scipy --with pandas --with matplotlib --with pillow --with markdown --with pymupdf --with certifi --with requests"
uv run $DEPS pdb_prmt5_mta_sasa.py
uv run $DEPS validate_prmt5_analogs_rdkit.py
uv run $DEPS clinical_genetics_prmt5_audit.py
uv run $DEPS faers_epigenetic_glioma_safety.py
uv run $DEPS make_prmt5_figures.py
uv run $DEPS build_pdf.py
```

## License

Released under the [MIT License](LICENSE). All computational analog hypotheses are unassayed research proposals; FAERS analyses reflect voluntary spontaneous reporting disproportionality without patient-exposure denominators and do not constitute clinical or prescribing guidance.
