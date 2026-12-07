#!/usr/bin/env python3
"""8-Quarter Official FDA CDER FAERS (2024Q4-2026Q3) & DailyMed SPL Safety Audit.

Contextualizes bone-marrow cytopenia, hepatotoxicity, and glioma neurotoxicity across
approved epigenetic, metabolic, and glioma oncology comparators (TAZEMETOSTAT,
VORASIDENIB, IVOSIDENIB, TEMOZOLOMIDE) to establish a quantitative real-world safety
baseline for emerging MTA-cooperative and CNS-penetrant PRMT5 inhibitor programs.

Methodology:
  - Parses 8 official FDA CDER FAERS quarterly ASCII ZIPs (2024Q4-2026Q3), checking
    .cache/faers_ascii/faers_ascii_<Q>.zip first and auto-downloading from FDA FIS if absent.
  - Applies official FDA DELETED case removal + strict caseid deduplication retaining the
    highest integer primaryid (order-invariant across quarters), restricted to Primary
    Suspect (role_cod == 'PS') drug assignments.
  - Runs active-comparator disproportionality contrasts (2x2 ROR, 95% Woolf CI, two-sided
    Fisher's exact p, Benjamini-Hochberg FDR q) across 7 MedDRA PT outcome clusters
    (Thrombocytopenia, Neutropenia, Anemia, Pancytopenia/Leukopenia/BMF,
    Hepatotoxicity/Transaminitis, Neurotoxicity/Seizure, and Musculoskeletal Pain as a
    non-hematologic negative-control comparator), including both broader CNS_Tumor and
    PS-linked Strict_Glioma_Only (matched via indi_drug_seq) sensitivity strata plus a
    2024Q4-2026Q3 quarterly Weber-effect reporting audit.
  - Fetches live FDA DailyMed SPL XML (LOINC 34066-1 Boxed Warnings, 43685-7 Warnings
    and Precautions) for all 4 comparator drugs.

Epistemological Caveat:
  FAERS disproportionality (ROR) measures relative spontaneous reporting odds, NOT true
  clinical incidence or causal drug risk, and remains subject to confounding by indication,
  co-medication, notoriety, and post-launch Weber reporting dynamics.

Outputs:
  - faers_prmt5_context_results.csv
  - faers_prmt5_label_audit.csv
  - faers_prmt5_audit.json
"""

from __future__ import annotations

import csv
import io
import json
import math
import re
import time
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import requests
from scipy import stats

ROOT = Path(__file__).resolve().parent
CACHE_DIR = ROOT / ".cache"
FAERS_DIR = CACHE_DIR / "faers_ascii"
SPL_DIR = CACHE_DIR / "dailymed"
FAERS_DIR.mkdir(parents=True, exist_ok=True)
SPL_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "PRMT5-FAERS-Safety-Audit/1.0 (Academic Research)"}

QUARTERS = [
    "2024Q4", "2025Q1", "2025Q2", "2025Q3",
    "2025Q4", "2026Q1", "2026Q2", "2026Q3",
]

# Drug matching patterns against uppercased prod_ai and drugname
DRUG_PATTERNS: dict[str, re.Pattern[str]] = {
    "TAZEMETOSTAT": re.compile(r"\b(TAZEMETOSTAT|TAZVERIK)\b"),
    "VORASIDENIB": re.compile(r"\b(VORASIDENIB|VORANIGO)\b"),
    "IVOSIDENIB": re.compile(r"\b(IVOSIDENIB|TIBSOVO)\b"),
    "TEMOZOLOMIDE": re.compile(r"\b(TEMOZOLOMIDE|TEMODAR|TEMODAL)\b"),
}

# Broad CNS tumor indication regex against MedDRA indi_pt (CNS_Tumor stratum)
CNS_TUMOR_INDI_RE = re.compile(
    r"(GLIOMA|GLIOBLASTOMA|ASTROCYTOMA|OLIGODENDROGLIOMA|GLIOSARCOMA|BRAIN NEOPLASM|BRAIN CANCER|"
    r"CENTRAL NERVOUS SYSTEM NEOPLASM|MEDULLOBLASTOMA|EPENDYMOMA|DIFFUSE MIDLINE|DIPG|GBM)",
    flags=re.I,
)

# Strict glioma-only regex matched via indi_drug_seq directly to the PS drug (Strict_Glioma_Only stratum)
STRICT_GLIOMA_INDI_RE = re.compile(
    r"(GLIOMA|GLIOBLASTOMA|ASTROCYTOMA|OLIGODENDROGLIOMA|GLIOSARCOMA)",
    flags=re.I,
)

# MedDRA PT clusters (lowercase exact match)
OUTCOME_CLUSTERS: dict[str, set[str]] = {
    "Thrombocytopenia": {
        "thrombocytopenia", "platelet count decreased", "immune thrombocytopenia",
        "thrombocytopenic purpura", "megakaryocytes decreased",
    },
    "Neutropenia": {
        "neutropenia", "neutrophil count decreased", "febrile neutropenia",
        "agranulocytosis", "granulocytopenia", "neutropenic sepsis",
    },
    "Anemia": {
        "anaemia", "anemia", "haemoglobin decreased", "hemoglobin decreased",
        "red blood cell count decreased", "haemolytic anaemia", "hemolytic anemia",
        "normocytic anaemia", "macrocytic anaemia",
    },
    "Pancytopenia/Leukopenia/BMF": {
        "pancytopenia", "bone marrow failure", "myelosuppression", "bicytopenia",
        "cytopenia", "aplastic anaemia", "aplastic anemia", "leukopenia",
        "white blood cell count decreased", "lymphopenia", "lymphocyte count decreased",
    },
    "Hepatotoxicity/Transaminitis": {
        "alanine aminotransferase increased", "aspartate aminotransferase increased",
        "transaminases increased", "hepatotoxicity", "drug-induced liver injury",
        "hepatic enzyme increased", "liver function test increased",
        "liver function test abnormal", "hepatitis", "hyperbilirubinaemia",
        "blood bilirubin increased", "hepatic failure", "liver injury",
        "gamma-glutamyltransferase increased", "hepatocellular injury",
    },
    "Neurotoxicity/Seizure": {
        "seizure", "epilepsy", "convulsion", "generalised tonic-clonic seizure",
        "generalized tonic-clonic seizure", "partial seizures", "status epilepticus",
        "encephalopathy", "cerebral oedema", "brain oedema", "aphasia",
        "confusional state", "grand mal convulsion", "focal dyscognitive seizures",
    },
    "Musculoskeletal Pain (Null Comparator)": {
        "arthralgia", "myalgia", "back pain", "bone pain", "pain in extremity",
        "musculoskeletal pain", "neck pain",
    },
}


def ensure_faers_zip(q: str) -> Path:
    zpath = FAERS_DIR / f"faers_ascii_{q}.zip"
    if zpath.exists() and zpath.stat().st_size > 1_000_000:
        return zpath
    url = f"https://fis.fda.gov/content/Exports/faers_ascii_{q}.zip"
    print(f"    Downloading {url} -> {zpath.name} ...")
    with requests.get(url, headers=HEADERS, stream=True, timeout=180) as r:
        r.raise_for_status()
        with open(zpath, "wb") as out:
            for chunk in r.iter_content(chunk_size=1 << 20):
                if chunk:
                    out.write(chunk)
    return zpath


def find_zip_member(zf: zipfile.ZipFile, prefix: str) -> str | None:
    pu = prefix.upper()
    for name in zf.namelist():
        base = Path(name).name.upper()
        if base.startswith(pu) and base.endswith(".TXT"):
            return name
    return None


def iter_faers_table(zf: zipfile.ZipFile, member: str):
    with zf.open(member) as raw_fh:
        fh = io.TextIOWrapper(raw_fh, encoding="utf-8", errors="replace", newline="")
        header = [c.strip().lower() for c in fh.readline().rstrip("\r\n").split("$")]
        idx_map = {col: i for i, col in enumerate(header)}
        for line in fh:
            parts = line.rstrip("\r\n").split("$")
            if len(parts) >= len(header):
                yield idx_map, parts


def parse_faers_8q() -> dict[str, Any]:
    """Two-pass exact deduplicated parser across 8 official FAERS quarterly ZIPs."""
    # Pass 1: Collect deleted caseids and resolve latest primaryid per caseid across all 8 quarters
    deleted_cases: set[str] = set()
    case_latest: dict[str, tuple[int, str, str]] = {}  # caseid -> (primaryid_int, quarter, fda_dt)
    total_demo_rows = 0
    quarter_demo_counts: dict[str, int] = {}

    for q in QUARTERS:
        zpath = ensure_faers_zip(q)
        with zipfile.ZipFile(zpath) as zf:
            del_mem = find_zip_member(zf, "DELETE")
            if del_mem:
                with zf.open(del_mem) as dfh:
                    for line in io.TextIOWrapper(dfh, encoding="utf-8", errors="replace"):
                        cid = line.strip()
                        if cid and cid.isdigit():
                            deleted_cases.add(cid)
            demo_mem = find_zip_member(zf, "DEMO")
            assert demo_mem is not None, f"Missing DEMO in {zpath.name}"
            q_cnt = 0
            for idx, parts in iter_faers_table(zf, demo_mem):
                pid_s = parts[idx["primaryid"]].strip()
                cid = parts[idx["caseid"]].strip()
                if not pid_s.isdigit() or not cid:
                    continue
                pid_i = int(pid_s)
                fda_dt = parts[idx.get("fda_dt", 0)].strip() if "fda_dt" in idx else ""
                total_demo_rows += 1
                q_cnt += 1
                prev = case_latest.get(cid)
                if prev is None or pid_i > prev[0]:
                    case_latest[cid] = (pid_i, q, fda_dt)
            quarter_demo_counts[q] = q_cnt

    # Apply FDA deletions & log exact deletion arithmetic
    unique_caseids_before_deletion = len(case_latest)
    deleted_in_window = 0
    for cid in deleted_cases:
        if cid in case_latest:
            case_latest.pop(cid)
            deleted_in_window += 1

    valid_pids: dict[int, str] = {v[0]: v[1] for v in case_latest.values()}
    total_dedup_cases = len(valid_pids)
    assert unique_caseids_before_deletion - deleted_in_window == total_dedup_cases
    print(
        f"    Parsed {total_demo_rows:,} DEMO rows -> {unique_caseids_before_deletion:,} unique caseids "
        f"minus {deleted_in_window:,} (of {len(deleted_cases):,} FDA-deleted) = {total_dedup_cases:,} final cases."
    )

    # Pass 2: Extract Primary Suspect (PS) target drugs, their exact drug_seq links, indications (INDI), and reactions (REAC)
    pid_drugs: dict[int, set[str]] = defaultdict(set)
    pid_drug_seqs_by_drug: dict[int, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    for q in QUARTERS:
        zpath = FAERS_DIR / f"faers_ascii_{q}.zip"
        with zipfile.ZipFile(zpath) as zf:
            drug_mem = find_zip_member(zf, "DRUG")
            assert drug_mem is not None
            for idx, parts in iter_faers_table(zf, drug_mem):
                pid_s = parts[idx["primaryid"]].strip()
                if not pid_s.isdigit():
                    continue
                pid_i = int(pid_s)
                if pid_i not in valid_pids:
                    continue
                if parts[idx["role_cod"]].strip().upper() != "PS":
                    continue
                blob = (parts[idx["prod_ai"]] + " " + parts[idx["drugname"]]).upper()
                dseq = parts[idx["drug_seq"]].strip()
                for dname, pat in DRUG_PATTERNS.items():
                    if pat.search(blob):
                        pid_drugs[pid_i].add(dname)
                        pid_drug_seqs_by_drug[pid_i][dname].add(dseq)

    target_pids = set(pid_drugs.keys())
    pid_is_cns_tumor: set[int] = set()
    pid_strict_glioma_drugs: dict[int, set[str]] = defaultdict(set)
    pid_outcomes: dict[int, set[str]] = defaultdict(set)

    for q in QUARTERS:
        zpath = FAERS_DIR / f"faers_ascii_{q}.zip"
        with zipfile.ZipFile(zpath) as zf:
            indi_mem = find_zip_member(zf, "INDI")
            if indi_mem:
                for idx, parts in iter_faers_table(zf, indi_mem):
                    pid_s = parts[idx["primaryid"]].strip()
                    if not pid_s.isdigit():
                        continue
                    pid_i = int(pid_s)
                    if pid_i not in target_pids:
                        continue
                    indi_pt = parts[idx["indi_pt"]].strip()
                    indi_seq = parts[idx["indi_drug_seq"]].strip() if "indi_drug_seq" in idx else ""
                    if CNS_TUMOR_INDI_RE.search(indi_pt):
                        pid_is_cns_tumor.add(pid_i)
                    if STRICT_GLIOMA_INDI_RE.search(indi_pt):
                        for dname, seqs in pid_drug_seqs_by_drug[pid_i].items():
                            if indi_seq in seqs:
                                pid_strict_glioma_drugs[pid_i].add(dname)

            reac_mem = find_zip_member(zf, "REAC")
            assert reac_mem is not None
            for idx, parts in iter_faers_table(zf, reac_mem):
                pid_s = parts[idx["primaryid"]].strip()
                if not pid_s.isdigit():
                    continue
                pid_i = int(pid_s)
                if pid_i not in target_pids:
                    continue
                pt = parts[idx["pt"]].strip().lower()
                for cl_name, pt_set in OUTCOME_CLUSTERS.items():
                    if pt in pt_set:
                        pid_outcomes[pid_i].add(cl_name)

    return {
        "total_demo_rows": total_demo_rows,
        "unique_caseids_before_deletion": unique_caseids_before_deletion,
        "fda_deleted_list_total": len(deleted_cases),
        "fda_deleted_cases_present_in_window": deleted_in_window,
        "total_dedup_cases": total_dedup_cases,
        "quarter_demo_counts": quarter_demo_counts,
        "valid_pids": valid_pids,
        "pid_drugs": pid_drugs,
        "pid_is_cns_tumor": pid_is_cns_tumor,
        "pid_strict_glioma_drugs": pid_strict_glioma_drugs,
        "pid_outcomes": pid_outcomes,
    }


def compute_ror_2x2(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    """Exact 2x2 ROR, Woolf 95% CI (Haldane +0.5 only if any zero cell), two-sided Fisher exact p."""
    _, p_val = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    zero_corr = (a == 0 or b == 0 or c == 0 or d == 0)
    aa, bb, cc, dd = (a + 0.5, b + 0.5, c + 0.5, d + 0.5) if zero_corr else (float(a), float(b), float(c), float(d))
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_lo = math.exp(math.log(ror) - 1.95996398454 * se)
    ci_hi = math.exp(math.log(ror) + 1.95996398454 * se)
    return {
        "ror": round(ror, 3),
        "ci95_lo": round(ci_lo, 3),
        "ci95_hi": round(ci_hi, 3),
        "fisher_p": float(f"{p_val:.4e}"),
        "haldane_corrected": zero_corr,
    }


def bh_fdr(pvals: list[float]) -> list[float]:
    n = len(pvals)
    order = np.argsort(pvals)
    qvals = np.zeros(n, dtype=np.float64)
    prev = 1.0
    for rank_rev, idx in enumerate(order[::-1]):
        rank = n - rank_rev
        val = min(prev, pvals[idx] * n / float(rank))
        qvals[idx] = val
        prev = val
    return [float(f"{min(1.0, q):.4e}") for q in qvals]


def audit_dailymed_spl() -> list[dict[str, Any]]:
    """Fetch official DailyMed SPL XML for all 4 comparator drugs and extract boxed/precaution flags."""
    targets = [
        ("TAZEMETOSTAT", "tazemetostat", "TAZVERIK"),
        ("VORASIDENIB", "vorasidenib", "VORANIGO"),
        ("IVOSIDENIB", "ivosidenib", "TIBSOVO"),
        ("TEMOZOLOMIDE", "temozolomide", "TEMODAR"),
    ]
    rows: list[dict[str, Any]] = []
    sess = requests.Session()
    sess.headers.update(HEADERS)

    for drug_key, query_name, brand_hint in targets:
        meta_path = SPL_DIR / f"{query_name}_spls.json"
        if meta_path.exists():
            spls = json.loads(meta_path.read_text(encoding="utf-8"))
        else:
            r = sess.get(
                "https://dailymed.nlm.nih.gov/dailymed/services/v2/spls.json",
                params={"drug_name": query_name, "pagesize": 15},
                timeout=30,
            )
            r.raise_for_status()
            spls = r.json().get("data", [])
            meta_path.write_text(json.dumps(spls, indent=2), encoding="utf-8")
            time.sleep(0.12)

        chosen = next((s for s in spls if brand_hint.upper() in s.get("title", "").upper()), spls[0])
        setid = chosen["setid"]
        xml_path = SPL_DIR / f"{setid}.xml"
        if xml_path.exists():
            xml_txt = xml_path.read_text(encoding="utf-8")
        else:
            rx = sess.get(f"https://dailymed.nlm.nih.gov/dailymed/services/v2/spls/{setid}.xml", timeout=45)
            rx.raise_for_status()
            xml_txt = rx.text
            xml_path.write_text(xml_txt, encoding="utf-8")
            time.sleep(0.12)

        root = ET.fromstring(xml_txt)
        ns = {"hl7": "urn:hl7-org:v3"}

        def extract_loinc_section(code: str) -> tuple[str, list[str]]:
            chunks = []
            subtitles = []
            for sec in root.findall(".//hl7:section", ns):
                c = sec.find("hl7:code", ns)
                if c is not None and c.attrib.get("code") == code:
                    chunks.append(" ".join("".join(sec.itertext()).split()))
                    for t in sec.findall(".//hl7:title", ns):
                        st = " ".join("".join(t.itertext()).split())
                        if st and not st.upper().startswith("5 WARNINGS"):
                            subtitles.append(st)
            return " ".join(chunks), subtitles

        boxed, boxed_titles = extract_loinc_section("34066-1")
        _, warn_subtitles = extract_loinc_section("43685-7")
        headings_blob = (" ".join(boxed_titles) + " " + " ".join(warn_subtitles)).lower()

        rows.append(
            {
                "drug": drug_key,
                "brand_or_title": chosen.get("title", ""),
                "dailymed_setid": setid,
                "published_date": chosen.get("published_date", ""),
                "has_boxed_warning": bool(boxed.strip()),
                "boxed_warning_title": "; ".join(boxed_titles) if boxed_titles else "None",
                "warnings_precautions_headings": "; ".join(warn_subtitles) if warn_subtitles else "None",
                "warn_myelosuppression_cytopenia": bool(re.search(r"\b(myelosuppression|thrombocytopenia|neutropenia|pancytopenia|bone marrow)\b", headings_blob)),
                "warn_hepatotoxicity": bool(re.search(r"\b(hepatotoxicity|hepatic|liver injury|transaminitis)\b", headings_blob)),
                "warn_secondary_malignancy": bool(re.search(r"\b(secondary malignanc(?:y|ies)|myelodysplastic|acute myeloid leukemia)\b", headings_blob)),
                "warn_qtc_or_diff_syndrome": bool(re.search(r"\b(differentiation syndrome|qtc|qt interval prolongation)\b", headings_blob)),
                "warn_neurologic": bool(re.search(r"\b(seizure|encephalopathy|neurologic|guillain-barr)", headings_blob)),
            }
        )
    return rows


def main() -> None:
    print("[1/3] Parsing 8 official FDA CDER FAERS ASCII quarterly archives (2024Q4-2026Q3)...")
    faers = parse_faers_8q()
    pid_drugs: dict[int, set[str]] = faers["pid_drugs"]
    pid_is_cns_tumor: set[int] = faers["pid_is_cns_tumor"]
    pid_strict_glioma_drugs: dict[int, set[str]] = faers["pid_strict_glioma_drugs"]
    pid_outcomes: dict[int, set[str]] = faers["pid_outcomes"]
    valid_pids: dict[int, str] = faers["valid_pids"]

    # Build drug case cohorts (PS role, unique caseid)
    drug_pids: dict[str, set[int]] = {
        d: {pid for pid, ds in pid_drugs.items() if d in ds}
        for d in DRUG_PATTERNS
    }
    drug_pids["VORASIDENIB+IVOSIDENIB"] = drug_pids["VORASIDENIB"] | drug_pids["IVOSIDENIB"]

    # Broader CNS_Tumor subcohorts (glioma/GBM/astrocytoma/oligodendroglioma/medulloblastoma/ependymoma/CNS neoplasm)
    cns_tumor_pids: dict[str, set[int]] = {
        k: (v & pid_is_cns_tumor) for k, v in drug_pids.items()
    }

    # Strict_Glioma_Only subcohorts (glioma/GBM/astrocytoma/oligodendroglioma/gliosarcoma linked via indi_drug_seq to PS drug)
    strict_glioma_pids: dict[str, set[int]] = {
        d: {pid for pid in drug_pids[d] if d in pid_strict_glioma_drugs.get(pid, set())}
        for d in DRUG_PATTERNS
    }
    strict_glioma_pids["VORASIDENIB+IVOSIDENIB"] = (
        strict_glioma_pids["VORASIDENIB"] | strict_glioma_pids["IVOSIDENIB"]
    )

    stratum_map = {
        "All Indications": drug_pids,
        "CNS_Tumor": cns_tumor_pids,
        "Strict_Glioma_Only": strict_glioma_pids,
    }

    print("[2/3] Computing active-comparator RORs, 95% CIs, Fisher p, BH-FDR q, and temporal Weber trends...")
    contrasts: list[tuple[str, str, str, str]] = [
        ("All Indications", "TEMOZOLOMIDE", "VORASIDENIB+IVOSIDENIB", "Alkylator SOC vs IDH1/2 metabolic comparators"),
        ("All Indications", "TAZEMETOSTAT", "VORASIDENIB+IVOSIDENIB", "EZH2 methyltransferase vs IDH1/2 metabolic comparators"),
        ("All Indications", "TEMOZOLOMIDE", "TAZEMETOSTAT", "Alkylator SOC vs EZH2 methyltransferase comparator"),
        ("All Indications", "VORASIDENIB", "IVOSIDENIB", "CNS-penetrant IDH1/2 vs peripheral IDH1 comparator"),
        ("CNS_Tumor", "TEMOZOLOMIDE", "VORASIDENIB", "Primary CNS tumor stratum: alkylator vs CNS-active IDH1/2"),
        ("CNS_Tumor", "TEMOZOLOMIDE", "VORASIDENIB+IVOSIDENIB", "Primary CNS tumor stratum: alkylator vs pooled IDH1/2"),
        ("Strict_Glioma_Only", "TEMOZOLOMIDE", "VORASIDENIB", "PS-linked strict glioma/GBM/astrocytoma/oligodendroglioma/gliosarcoma sensitivity"),
        ("Strict_Glioma_Only", "TEMOZOLOMIDE", "VORASIDENIB+IVOSIDENIB", "PS-linked strict glioma sensitivity vs pooled IDH1/2"),
    ]

    result_rows: list[dict[str, Any]] = []
    for stratum, target_d, comp_d, desc in contrasts:
        src = stratum_map[stratum]
        # Strictly exclude rare co-reported PS overlap between target and comparator
        t_set = src[target_d] - src[comp_d]
        c_set = src[comp_d] - src[target_d]
        n_t = len(t_set)
        n_c = len(c_set)
        for out_name in OUTCOME_CLUSTERS:
            a = sum(1 for pid in t_set if out_name in pid_outcomes[pid])
            b = n_t - a
            c = sum(1 for pid in c_set if out_name in pid_outcomes[pid])
            d = n_c - c
            st = compute_ror_2x2(a, b, c, d)
            result_rows.append(
                {
                    "stratum": stratum,
                    "contrast": f"{target_d} vs {comp_d}",
                    "target_drug": target_d,
                    "comparator_drug": comp_d,
                    "outcome_cluster": out_name,
                    "target_events": a,
                    "target_total": n_t,
                    "target_pct": round(100.0 * a / max(1, n_t), 2),
                    "comp_events": c,
                    "comp_total": n_c,
                    "comp_pct": round(100.0 * c / max(1, n_c), 2),
                    "ror": st["ror"],
                    "ci95_lo": st["ci95_lo"],
                    "ci95_hi": st["ci95_hi"],
                    "fisher_p": st["fisher_p"],
                    "bh_fdr_q": 1.0,
                    "haldane_corrected": st["haldane_corrected"],
                    "contrast_rationale": desc,
                }
            )

    # Apply Benjamini-Hochberg FDR across all contrast x outcome tests
    qvals = bh_fdr([r["fisher_p"] for r in result_rows])
    for r, qv in zip(result_rows, qvals):
        r["bh_fdr_q"] = qv

    # Quarterly reporting counts (Weber-effect temporal audit)
    quarterly_counts: dict[str, dict[str, int]] = {}
    for d in ("TAZEMETOSTAT", "VORASIDENIB", "IVOSIDENIB", "TEMOZOLOMIDE"):
        qc = Counter(valid_pids[pid] for pid in drug_pids[d])
        quarterly_counts[d] = {q: qc.get(q, 0) for q in QUARTERS}

    print("[3/3] Auditing live FDA DailyMed SPL XML labels for all 4 comparator drugs...")
    label_rows = audit_dailymed_spl()

    def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(ROOT / "faers_prmt5_context_results.csv", result_rows)
    write_csv(ROOT / "faers_prmt5_label_audit.csv", label_rows)

    cohort_counts = {
        k: {
            "all_ps_cases": len(drug_pids[k]),
            "cns_tumor_ps_cases": len(cns_tumor_pids[k]),
            "cns_tumor_share_pct": round(100.0 * len(cns_tumor_pids[k]) / max(1, len(drug_pids[k])), 1),
            "strict_glioma_ps_cases": len(strict_glioma_pids[k]),
            "strict_glioma_share_pct": round(100.0 * len(strict_glioma_pids[k]) / max(1, len(drug_pids[k])), 1),
        }
        for k in ("TAZEMETOSTAT", "VORASIDENIB", "IVOSIDENIB", "VORASIDENIB+IVOSIDENIB", "TEMOZOLOMIDE")
    }

    audit = {
        "quarters": QUARTERS,
        "total_raw_demo_rows": faers["total_demo_rows"],
        "unique_caseids_before_deletion": faers["unique_caseids_before_deletion"],
        "fda_deleted_list_total": faers["fda_deleted_list_total"],
        "fda_deleted_cases_present_in_window": faers["fda_deleted_cases_present_in_window"],
        "total_deduplicated_cases": faers["total_dedup_cases"],
        "quarter_demo_counts": faers["quarter_demo_counts"],
        "role_filter": "Primary Suspect (PS) only; unique caseid retaining highest primaryid",
        "stratum_definitions": {
            "All Indications": "All unique PS reports regardless of indication.",
            "CNS_Tumor": "PS reports carrying a CNS/brain tumor indication PT (glioma, glioblastoma, astrocytoma, oligodendroglioma, gliosarcoma, brain neoplasm/cancer, CNS neoplasm, medulloblastoma, ependymoma, DIPG, GBM).",
            "Strict_Glioma_Only": "PS reports whose exact PS drug_seq matches indi_drug_seq for glioma, glioblastoma, astrocytoma, oligodendroglioma, or gliosarcoma.",
        },
        "cohort_counts": cohort_counts,
        "quarterly_ps_case_trends": quarterly_counts,
        "n_statistical_tests": len(result_rows),
        "n_fdr_significant_q_lt_005": sum(1 for r in result_rows if r["bh_fdr_q"] < 0.05),
        "epistemological_note": (
            "FAERS ROR quantifies relative spontaneous reporting odds across submitted reports without "
            "patient-exposure denominators; it cannot estimate true clinical incidence or prove causal risk "
            "and remains vulnerable to indication confounding, specialty-hub reporting asymmetry, concomitant "
            "cytotoxic/steroid therapy, and post-launch Weber notoriety trends."
        ),
    }
    (ROOT / "faers_prmt5_audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")

    print("\n=== FAERS COHORT COUNTS (2024Q4-2026Q3, PS, DEDUP CASEID) ===")
    for k, v in cohort_counts.items():
        print(
            f"  {k:24s}: N={v['all_ps_cases']:5d} | "
            f"CNS_Tumor={v['cns_tumor_ps_cases']:4d} ({v['cns_tumor_share_pct']:5.1f}%) | "
            f"Strict_Glioma={v['strict_glioma_ps_cases']:4d} ({v['strict_glioma_share_pct']:5.1f}%)"
        )
    print("\n=== QUARTERLY PS TRENDS (WEBER AUDIT) ===")
    for d, qd in quarterly_counts.items():
        print(f"  {d:14s}: " + " ".join(f"{q[-2:]}={qd[q]}" for q in QUARTERS))
    print("\n=== KEY ACTIVE-COMPARATOR DISPROPORTIONALITY RESULTS ===")
    for r in result_rows:
        sig = "*" if r["bh_fdr_q"] < 0.05 else " "
        print(
            f" {sig} {r['stratum'][:10]:10s} | {r['contrast']:38s} | {r['outcome_cluster'][:22]:22s} | "
            f"{r['target_events']:3d}/{r['target_total']:4d} ({r['target_pct']:5.1f}%) vs {r['comp_events']:3d}/{r['comp_total']:4d} ({r['comp_pct']:5.1f}%) | "
            f"ROR={r['ror']:6.2f} ({r['ci95_lo']:.2f}-{r['ci95_hi']:.2f}) q={r['bh_fdr_q']:.2e}"
        )
    print("\n=== DAILYMED SPL LABEL AUDIT ===")
    for lr in label_rows:
        print(
            f"  {lr['drug']:14s} | Boxed={str(lr['has_boxed_warning']):5s} | Myelo={str(lr['warn_myelosuppression_cytopenia']):5s} | "
            f"Hepato={str(lr['warn_hepatotoxicity']):5s} | SecMal={str(lr['warn_secondary_malignancy']):5s} | "
            f"QTc/DS={str(lr['warn_qtc_or_diff_syndrome']):5s} | Neuro={str(lr['warn_neurologic']):5s} | {lr['warnings_precautions_headings']}"
        )


if __name__ == "__main__":
    main()
