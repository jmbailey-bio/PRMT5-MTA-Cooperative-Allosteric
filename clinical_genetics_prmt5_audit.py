#!/usr/bin/env python3
"""Live ClinicalTrials.gov v2 PRMT5 Pipeline & Open Targets Platform v4 Constraint Audit.

1. Queries live ClinicalTrials.gov API v2 across PRMT5 and all clinical PRMT5 inhibitor
   identifiers (including 2025-2026 INNs: navlimetostat/BMS-986504/MRTX1719,
   anvumetostat/AMG 193, vopimetostat/TNG462, TNG456, TNG908, AZD3470, BGB-58067,
   IDE892, BAY 3713372, CTS3497, ABSK131, PEP08, GSK3326595/pemrametostat,
   JNJ-64619178/onametostat, PF-06939999, PRT543, PRT811, SCR-6920, JBI-778).
   Filters strictly to interventional PRMT5 inhibitor clinical trials, classifies each
   into MTA-Cooperative (2nd-gen) vs First-Gen SAM-Cooperative/Competitive, and tracks
   Phase, Status, Enrollment, MTAP-deletion biomarker selection, CNS/GBM inclusion,
   healthy-volunteer PK/DDI flag, and combination classes (KRAS/RAS, MAT2A, Chemo/ADC,
   ICI, Targeted).
2. Queries live Open Targets Platform v4 GraphQL for gnomAD genetic constraint
   (LOEUF, LoF o/e, pLI, missense Z, missense o/e, synonymous o/e) across PRMT5,
   WDR77 (MEP50), MTAP, MAT2A, CDKN2A, and paralogs PRMT1, CARM1, PRMT6, PRMT7.

Outputs:
  - prmt5_clinical_trials.csv
  - prmt5_clinical_trials_summary.json
  - prmt5_opentargets_constraint.csv
  - prmt5_opentargets_summary.json
"""

from __future__ import annotations

import csv
import json
import re
import time
from collections import Counter
from pathlib import Path
from typing import Any

import requests
from scipy import stats

ROOT = Path(__file__).resolve().parent
CACHE_DIR = ROOT / ".cache"
CT_CACHE = CACHE_DIR / "ctgov"
OT_CACHE = CACHE_DIR / "opentargets"
CT_CACHE.mkdir(parents=True, exist_ok=True)
OT_CACHE.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "PRMT5-Clinical-Genetics-Audit/1.0 (Academic Research)"}

CT_QUERIES = [
    "PRMT5", "AMG 193", "MRTX1719", "BMS-986504", "TNG908", "TNG462", "TNG456",
    "AZD3470", "GSK3326595", "JNJ-64619178", "PF-06939999", "PRT543", "PRT811",
    "Pemrametostat", "Onametostat", "Vopimetostat", "Anvumetostat", "Navlimetostat",
    "BGB-58067", "IDE892", "SCR-6920", "JBI-778", "BAY 3713372", "CTS3497",
    "ABSK131", "PEP08", "GTA182",
]

# Canonical PRMT5 agent catalog (strictly verified against ClinicalTrials.gov records)
MTA_COOP_AGENTS: list[tuple[str, str]] = [
    ("BMS-986504 / MRTX1719 (Navlimetostat)", r"\b(bms[- ]?986504|mrtx[- ]?1719|navlimetostat)\b"),
    ("AMG 193 (Anvumetostat)", r"\b(amg[- ]?193|anvumetostat)\b"),
    ("TNG462 (Vopimetostat)", r"\b(tng[- ]?462|vopimetostat)\b"),
    ("TNG456", r"\btng[- ]?456\b"),
    ("TNG908", r"\btng[- ]?908\b"),
    ("AZD3470", r"\bazd[- ]?3470\b"),
    ("BGB-58067", r"\bbgb[- ]?58067\b"),
    ("IDE892", r"\bide[- ]?892\b"),
    ("BAY 3713372", r"\bbay[- ]?3713372\b"),
    ("CTS3497", r"\bcts[- ]?3497\b"),
    ("ABSK131", r"\babsk[- ]?131\b"),
    ("PEP08", r"\bpep[- ]?08\b"),
    ("GTA182", r"\bgta[- ]?182\b"),
]

FIRSTGEN_AGENTS: list[tuple[str, str]] = [
    ("GSK3326595 (Pemrametostat)", r"\b(gsk[- ]?3326595|pemrametostat)\b"),
    ("JNJ-64619178 (Onametostat)", r"\b(jnj[- ]?64619178|onametostat)\b"),
    ("PF-06939999", r"\bpf[- ]?06939999\b"),
    ("PRT543", r"\bprt[- ]?543\b"),
    ("PRT811", r"\bprt[- ]?811\b"),
    ("SCR-6920", r"\bscr[- ]?6920\b"),
    ("JBI-778", r"\bjbi[- ]?778\b"),
]

CONSTRAINT_GENES = [
    ("PRMT5", "Primary synthetic-lethal target"),
    ("WDR77", "Obligate PRMT5 cofactor (MEP50)"),
    ("MTAP", "9p21.3 metabolic vulnerability biomarker"),
    ("MAT2A", "Upstream SAM synthase (synthetic-lethal partner)"),
    ("CDKN2A", "9p21.3 co-deleted tumor suppressor"),
    ("PRMT1", "Type I PRMT paralog"),
    ("CARM1", "Type I PRMT paralog (PRMT4)"),
    ("PRMT6", "Type I PRMT paralog"),
    ("PRMT7", "Type III PRMT paralog"),
]


def fetch_ctgov_studies() -> dict[str, dict[str, Any]]:
    cache_file = CT_CACHE / "all_prmt5_studies.json"
    if cache_file.exists() and cache_file.stat().st_size > 0:
        return json.loads(cache_file.read_text(encoding="utf-8"))

    seen: dict[str, dict[str, Any]] = {}
    sess = requests.Session()
    sess.headers.update(HEADERS)
    for q in CT_QUERIES:
        tok = None
        while True:
            params: dict[str, Any] = {"query.term": q, "pageSize": 100, "format": "json"}
            if tok:
                params["pageToken"] = tok
            r = sess.get("https://clinicaltrials.gov/api/v2/studies", params=params, timeout=45)
            r.raise_for_status()
            data = r.json()
            for st in data.get("studies", []):
                nct = st["protocolSection"]["identificationModule"]["nctId"]
                if nct not in seen:
                    seen[nct] = st
            tok = data.get("nextPageToken")
            if not tok:
                break
        time.sleep(0.08)

    cache_file.write_text(json.dumps(seen, indent=2), encoding="utf-8")
    return seen


def detect_agent(interventions_text: str, title_text: str) -> tuple[str, str] | None:
    """Match primary PRMT5 drug from intervention names first, then title."""
    for text in (interventions_text, title_text):
        low = text.lower()
        for name, pat in MTA_COOP_AGENTS:
            if re.search(pat, low):
                return name, "MTA-Cooperative"
        for name, pat in FIRSTGEN_AGENTS:
            if re.search(pat, low):
                return name, "First-Gen SAM-Cooperative/Competitive"
    return None


def classify_combos(int_names: list[str], full_text: str) -> list[str]:
    joined = " | ".join(int_names).lower()
    combos: list[str] = []
    if re.search(
        r"(?:\b(?:rmc[- ]?6236|rmc[- ]?9805|daraxonrasib|eras[- ]?0015|ro7673396|sotorasib|adagrasib|kras)\b|\bras\(on\))",
        joined,
    ):
        combos.append("KRAS/RAS(ON)")
    if re.search(r"\b(ide[- ]?397|s095035|bg[- ]?89894|mat2a)\b", joined):
        combos.append("MAT2A")
    if re.search(r"\b(pembrolizumab|nivolumab|ipilimumab|pumitamig|atezolizumab|durvalumab|pd-1|pd-l1)\b", joined):
        combos.append("ICI")
    if re.search(
        r"\b(docetaxel|gemcitabine|nab-paclitaxel|paclitaxel|m?folfirinox|cisplatin|carboplatin|pemetrexed|temozolomide|5-fu|azacitidine|datopotamab|izalontamab|sacituzumab|standard of care)\b",
        joined,
    ):
        combos.append("Chemo/ADC")
    if re.search(r"\b(abemaciclib|olaparib|lorlatinib|ripretinib)\b", joined):
        combos.append("Targeted (CDK4/6/PARP/TKI)")
    return combos


def audit_clinical_trials() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    raw = fetch_ctgov_studies()
    rows: list[dict[str, Any]] = []
    excluded: list[dict[str, str]] = []

    for nct, st in sorted(raw.items()):
        p = st["protocolSection"]
        dsm = p.get("designModule", {})
        if dsm.get("studyType") != "INTERVENTIONAL":
            excluded.append({"nct_id": nct, "reason": f"non-interventional ({dsm.get('studyType')})"})
            continue

        idm = p.get("identificationModule", {})
        stm = p.get("statusModule", {})
        condm = p.get("conditionsModule", {})
        intm = p.get("armsInterventionsModule", {})
        descm = p.get("descriptionModule", {})
        eligm = p.get("eligibilityModule", {})
        sponm = p.get("sponsorCollaboratorsModule", {})

        title = idm.get("briefTitle", "") or ""
        official = idm.get("officialTitle", "") or ""
        summary = descm.get("briefSummary", "") or ""
        elig_txt = eligm.get("eligibilityCriteria", "") or ""
        # Strictly isolate Inclusion Criteria text (excluding Exclusion Criteria)
        inc_txt = re.split(r"(?i)\bexclusion\s+criteria\b", elig_txt)[0]
        conds = condm.get("conditions", []) or []
        keywords = condm.get("keywords", []) or []
        arm_objs = intm.get("armGroups", []) or []
        arms_txt = " ".join(f"{a.get('label', '')} {a.get('description', '')}" for a in arm_objs)
        int_objs = intm.get("interventions", []) or []
        int_names = [i.get("name", "") for i in int_objs]
        int_joined = " ; ".join(int_names)

        matched = detect_agent(int_joined, title)
        if matched is None:
            excluded.append({"nct_id": nct, "reason": f"no PRMT5 inhibitor intervention ({title[:60]})"})
            continue

        agent, mechanism = matched
        full_blob = " ".join([title, official, summary, " ".join(conds), " ".join(keywords), arms_txt, inc_txt[:4000]]).lower()

        phases = dsm.get("phases") or ["NA"]
        phase_str = "/".join(phases)
        status = stm.get("overallStatus", "UNKNOWN")
        enroll = dsm.get("enrollmentInfo", {}).get("count")
        enroll_int = int(enroll) if isinstance(enroll, (int, float)) else 0
        start_date = (stm.get("startDateStruct") or {}).get("date", "")
        sponsor = (sponm.get("leadSponsor") or {}).get("name", "")

        is_hv = bool(eligm.get("healthyVolunteers")) and bool(
            re.search(r"\b(healthy|mass balance|food effect|drug interaction|relative bioavailability|tablet formulation|pharmacokinetics in healthy)\b", (title + " " + " ".join(conds)).lower())
        )
        has_mtap_mention = bool(re.search(r"\bmtap\b", full_blob)) and not is_hv
        # Distinguish universal MTAP-deletion requirement vs conditional cohort-specific prescreening
        # (e.g., NCT06137144 AZD3470 hematologic malignancies: r/r cHL unselected; conditional PTCL prescreening)
        is_conditional_mtap = has_mtap_mention and bool(
            re.search(r"if pre-?screening for mtap", inc_txt.lower())
        )
        mtap_tier = (
            "Conditional/Partial" if is_conditional_mtap
            else ("Universal" if has_mtap_mention else "None")
        )
        requires_mtap_universal = mtap_tier == "Universal"

        # Detect CNS/GBM inclusion across title, conditions, keywords, summary, armGroups, and Inclusion Criteria
        # (strictly excluding Exclusion Criteria text)
        cns_re = r"\b(glioblastoma|glioma|gbm|cns lymphoma|brain metastas|leptomeningeal|central nervous system tumor)\b"
        dedicated_cns_gbm = bool(
            re.search(cns_re, (title + " " + " ".join(conds) + " " + summary).lower())
        )
        # Strip explicit negative exclusion clauses embedded in inclusion sentences before checking inc_txt
        inc_clean = re.sub(r"\bexcluding\s+central\s+nervous\s+system\s+tumors\b", "", inc_txt.lower())
        cns_broad_blob = " ".join([title, " ".join(conds), " ".join(keywords), summary, arms_txt, inc_clean]).lower()
        includes_cns_gbm = bool(re.search(cns_re, cns_broad_blob))
        combos = classify_combos(int_names, full_blob)
        is_combo = len(combos) > 0

        rows.append(
            {
                "nct_id": nct,
                "agent": agent,
                "mechanism_class": mechanism,
                "phase": phase_str,
                "status": status,
                "enrollment": enroll_int,
                "start_date": start_date,
                "sponsor": sponsor,
                "is_healthy_volunteer_pk": is_hv,
                "mtap_biomarker_selected": has_mtap_mention,
                "mtap_selection_tier": mtap_tier,
                "dedicated_cns_gbm": dedicated_cns_gbm,
                "includes_cns_gbm": includes_cns_gbm,
                "is_combination": is_combo,
                "combo_classes": "; ".join(combos) if combos else "Monotherapy/PK",
                "interventions": "; ".join(int_names[:8]),
                "conditions": "; ".join(conds[:5]),
                "brief_title": title,
            }
        )

    # Aggregate statistics
    mta_rows = [r for r in rows if r["mechanism_class"] == "MTA-Cooperative"]
    fg_rows = [r for r in rows if r["mechanism_class"] != "MTA-Cooperative"]
    active_statuses = {"RECRUITING", "ACTIVE_NOT_RECRUITING", "NOT_YET_RECRUITING", "ENROLLING_BY_INVITATION"}

    mta_active = sum(1 for r in mta_rows if r["status"] in active_statuses)
    fg_active = sum(1 for r in fg_rows if r["status"] in active_statuses)
    mta_onc = [r for r in mta_rows if not r["is_healthy_volunteer_pk"]]
    fg_onc = [r for r in fg_rows if not r["is_healthy_volunteer_pk"]]

    # Fisher exact test: active trial proportion (MTA-cooperative vs First-Gen)
    tab_active = [[mta_active, len(mta_rows) - mta_active], [fg_active, len(fg_rows) - fg_active]]
    or_active, p_active = stats.fisher_exact(tab_active)

    # Fisher exact test: MTAP-deletion biomarker selection among oncology trials (universal & any)
    mta_mtap_any = sum(1 for r in mta_onc if r["mtap_biomarker_selected"])
    mta_mtap_univ = sum(1 for r in mta_onc if r["mtap_selection_tier"] == "Universal")
    mta_mtap_cond = [r["nct_id"] for r in mta_onc if r["mtap_selection_tier"] == "Conditional/Partial"]
    fg_mtap = sum(1 for r in fg_onc if r["mtap_biomarker_selected"])
    _, p_mtap_any = stats.fisher_exact([[mta_mtap_any, len(mta_onc) - mta_mtap_any], [fg_mtap, len(fg_onc) - fg_mtap]])
    _, p_mtap_univ = stats.fisher_exact([[mta_mtap_univ, len(mta_onc) - mta_mtap_univ], [fg_mtap, len(fg_onc) - fg_mtap]])

    combo_counter = Counter()
    for r in mta_onc:
        if r["is_combination"]:
            for c in r["combo_classes"].split("; "):
                combo_counter[c] += 1

    agent_summary = []
    for ag in sorted(set(r["agent"] for r in rows)):
        sub = [r for r in rows if r["agent"] == ag]
        agent_summary.append(
            {
                "agent": ag,
                "mechanism_class": sub[0]["mechanism_class"],
                "n_trials": len(sub),
                "n_active": sum(1 for r in sub if r["status"] in active_statuses),
                "n_completed_or_terminated": sum(1 for r in sub if r["status"] in {"COMPLETED", "TERMINATED", "WITHDRAWN"}),
                "total_enrollment": sum(r["enrollment"] for r in sub),
                "has_phase2_3": any("PHASE3" in r["phase"] for r in sub),
                "has_cns_gbm": any(r["includes_cns_gbm"] for r in sub),
            }
        )
    agent_summary.sort(key=lambda x: (-x["total_enrollment"], x["agent"]))

    summary = {
        "total_interventional_prmt5_trials": len(rows),
        "excluded_records_count": len(excluded),
        "mta_cooperative_trials": len(mta_rows),
        "mta_cooperative_oncology_trials": len(mta_onc),
        "mta_cooperative_hv_pk_trials": len(mta_rows) - len(mta_onc),
        "mta_cooperative_active_trials": mta_active,
        "mta_cooperative_active_pct": round(100.0 * mta_active / max(1, len(mta_rows)), 1),
        "mta_cooperative_total_enrollment": sum(r["enrollment"] for r in mta_rows),
        "mta_cooperative_oncology_enrollment": sum(r["enrollment"] for r in mta_onc),
        "mta_cooperative_phase2_3_trials": [r["nct_id"] for r in mta_rows if "PHASE3" in r["phase"]],
        "mta_cooperative_mtap_selected_onc_universal": mta_mtap_univ,
        "mta_cooperative_mtap_selected_onc_universal_pct": round(100.0 * mta_mtap_univ / max(1, len(mta_onc)), 1),
        "mta_cooperative_mtap_selected_onc_including_conditional": mta_mtap_any,
        "mta_cooperative_mtap_selected_onc_including_conditional_pct": round(100.0 * mta_mtap_any / max(1, len(mta_onc)), 1),
        "mta_cooperative_mtap_conditional_trials": mta_mtap_cond,
        "mta_cooperative_dedicated_cns_gbm_trials": [
            {"nct_id": r["nct_id"], "agent": r["agent"], "status": r["status"], "enrollment": r["enrollment"]}
            for r in mta_rows
            if r["dedicated_cns_gbm"]
        ],
        "mta_cooperative_cns_gbm_trials": [
            {
                "nct_id": r["nct_id"],
                "agent": r["agent"],
                "status": r["status"],
                "enrollment": r["enrollment"],
                "dedicated": r["dedicated_cns_gbm"],
            }
            for r in mta_rows
            if r["includes_cns_gbm"]
        ],
        "mta_cooperative_combo_trials": sum(1 for r in mta_onc if r["is_combination"]),
        "mta_cooperative_combo_class_counts": dict(combo_counter),
        "firstgen_trials": len(fg_rows),
        "firstgen_active_trials": fg_active,
        "firstgen_active_pct": round(100.0 * fg_active / max(1, len(fg_rows)), 1),
        "firstgen_total_enrollment": sum(r["enrollment"] for r in fg_rows),
        "firstgen_mtap_selected_onc": fg_mtap,
        "firstgen_cns_gbm_trials": [
            {
                "nct_id": r["nct_id"],
                "agent": r["agent"],
                "status": r["status"],
                "enrollment": r["enrollment"],
                "dedicated": r["dedicated_cns_gbm"],
            }
            for r in fg_rows
            if r["includes_cns_gbm"]
        ],
        "firstgen_classification_notes": {
            "JBI-778": "Classified as first-generation non-MTA-cooperative PRMT5 inhibitor (Jubilant Therapeutics SAM-competitive brain-penetrant PRMT5 inhibitor; NCT07751744 and NCT07755397 enroll without MTAP-deletion biomarker selection).",
            "SCR-6920": "Classified as first-generation non-MTA-cooperative PRMT5 inhibitor (Simcere oral PRMT5 inhibitor; NCT05528055 enrolls unselected solid tumors and NHL without MTAP-deletion selection).",
        },
        "fisher_active_mta_vs_firstgen_or": round(float(or_active), 2) if not (or_active == float("inf")) else "Inf",
        "fisher_active_mta_vs_firstgen_p": float(f"{p_active:.3e}"),
        "fisher_mtap_selection_universal_p": float(f"{p_mtap_univ:.3e}"),
        "fisher_mtap_selection_mta_vs_firstgen_p": float(f"{p_mtap_any:.3e}"),
        "by_agent": agent_summary,
    }
    return rows, summary


def audit_opentargets_constraint() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    cache_file = OT_CACHE / "prmt5_constraint_panel.json"
    if cache_file.exists() and cache_file.stat().st_size > 0:
        raw = json.loads(cache_file.read_text(encoding="utf-8"))
    else:
        # Resolve exact Ensembl IDs via Open Targets search
        search_q = """
        query($q: String!) {
          search(queryString: $q, entityNames: ["target"], page: {index: 0, size: 5}) {
            hits { id name entity object { ... on Target { approvedSymbol approvedName } } }
          }
        }
        """
        ens_map: dict[str, str] = {}
        sess = requests.Session()
        sess.headers.update(HEADERS)
        for sym, _ in CONSTRAINT_GENES:
            r = sess.post(
                "https://api.platform.opentargets.org/api/v4/graphql",
                json={"query": search_q, "variables": {"q": sym}},
                timeout=30,
            )
            r.raise_for_status()
            hits = r.json()["data"]["search"]["hits"]
            exact = next((h for h in hits if (h.get("object") or {}).get("approvedSymbol") == sym), hits[0])
            ens_map[sym] = exact["id"]
            time.sleep(0.08)

        target_q = """
        query($ids: [String!]!) {
          targets(ensemblIds: $ids) {
            id
            approvedSymbol
            approvedName
            geneticConstraint {
              constraintType
              exp
              obs
              oe
              oeLower
              oeUpper
              score
              upperBin
              upperBin6
            }
          }
        }
        """
        r2 = sess.post(
            "https://api.platform.opentargets.org/api/v4/graphql",
            json={"query": target_q, "variables": {"ids": list(ens_map.values())}},
            timeout=30,
        )
        r2.raise_for_status()
        raw = r2.json()["data"]["targets"]
        cache_file.write_text(json.dumps(raw, indent=2), encoding="utf-8")

    role_map = dict(CONSTRAINT_GENES)
    order_map = {g: i for i, (g, _) in enumerate(CONSTRAINT_GENES)}
    rows: list[dict[str, Any]] = []
    for t in sorted(raw, key=lambda x: order_map.get(x["approvedSymbol"], 99)):
        gc = {c["constraintType"]: c for c in (t.get("geneticConstraint") or [])}
        lof = gc.get("lof", {})
        mis = gc.get("mis", {})
        syn = gc.get("syn", {})
        rows.append(
            {
                "gene_symbol": t["approvedSymbol"],
                "ensembl_id": t["id"],
                "pathway_role": role_map.get(t["approvedSymbol"], ""),
                "lof_obs": lof.get("obs"),
                "lof_exp": round(lof["exp"], 2) if lof.get("exp") is not None else "",
                "lof_oe": round(lof["oe"], 3) if lof.get("oe") is not None else "",
                "loeuf": round(lof["oeUpper"], 3) if lof.get("oeUpper") is not None else "",
                "pli": round(lof["score"], 4) if lof.get("score") is not None else "",
                "lof_upper_bin": lof.get("upperBin"),
                "mis_obs": mis.get("obs"),
                "mis_exp": round(mis["exp"], 2) if mis.get("exp") is not None else "",
                "mis_oe": round(mis["oe"], 3) if mis.get("oe") is not None else "",
                "mis_z": round(mis["score"], 3) if mis.get("score") is not None else "",
                "syn_oe": round(syn["oe"], 3) if syn.get("oe") is not None else "",
            }
        )

    prmt5 = next(r for r in rows if r["gene_symbol"] == "PRMT5")
    mat2a = next(r for r in rows if r["gene_symbol"] == "MAT2A")
    mtap = next(r for r in rows if r["gene_symbol"] == "MTAP")
    wdr77 = next(r for r in rows if r["gene_symbol"] == "WDR77")

    summary = {
        "source": "Open Targets Platform v4 GraphQL (gnomAD geneticConstraint)",
        "n_genes": len(rows),
        "prmt5_loeuf": prmt5["loeuf"],
        "prmt5_pli": prmt5["pli"],
        "prmt5_mis_z": prmt5["mis_z"],
        "wdr77_loeuf": wdr77["loeuf"],
        "wdr77_pli": wdr77["pli"],
        "mat2a_loeuf": mat2a["loeuf"],
        "mat2a_pli": mat2a["pli"],
        "mat2a_mis_z": mat2a["mis_z"],
        "mtap_loeuf": mtap["loeuf"],
        "mtap_pli": mtap["pli"],
        "genes_highly_lof_constrained_loeuf_lt_035": [
            r["gene_symbol"] for r in rows if isinstance(r["loeuf"], (int, float)) and r["loeuf"] < 0.35
        ],
    }
    return rows, summary


def main() -> None:
    print("[1/2] Auditing live ClinicalTrials.gov v2 PRMT5 interventional pipeline...")
    ct_rows, ct_sum = audit_clinical_trials()
    with open(ROOT / "prmt5_clinical_trials.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(ct_rows[0].keys()))
        w.writeheader()
        w.writerows(ct_rows)
    (ROOT / "prmt5_clinical_trials_summary.json").write_text(json.dumps(ct_sum, indent=2) + "\n", encoding="utf-8")

    print("[2/2] Auditing live Open Targets Platform v4 gnomAD genetic constraint...")
    ot_rows, ot_sum = audit_opentargets_constraint()
    with open(ROOT / "prmt5_opentargets_constraint.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(ot_rows[0].keys()))
        w.writeheader()
        w.writerows(ot_rows)
    (ROOT / "prmt5_opentargets_summary.json").write_text(json.dumps(ot_sum, indent=2) + "\n", encoding="utf-8")

    print("\n=== CLINICALTRIALS.GOV v2 SUMMARY ===")
    print(json.dumps({k: v for k, v in ct_sum.items() if k != "by_agent"}, indent=2))
    print("\n=== TOP AGENTS ===")
    for a in ct_sum["by_agent"]:
        print(f"  {a['agent']:38s} | {a['mechanism_class'][:15]:15s} | trials={a['n_trials']:2d} (active={a['n_active']:2d}) | N={a['total_enrollment']:4d} | Ph2/3={a['has_phase2_3']} | CNS={a['has_cns_gbm']}")

    print("\n=== OPEN TARGETS v4 GNOMAD CONSTRAINT ===")
    for r in ot_rows:
        print(f"  {r['gene_symbol']:6s} ({r['ensembl_id']}) | LOEUF={str(r['loeuf']):>6s} | pLI={str(r['pli']):>6s} | misZ={str(r['mis_z']):>6s} | {r['pathway_role']}")


if __name__ == "__main__":
    main()
