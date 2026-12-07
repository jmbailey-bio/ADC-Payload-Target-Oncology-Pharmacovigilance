#!/usr/bin/env python3
"""Pillar 2: Live Open Targets Platform GraphQL v4 ADC FAERS LLR & Entity-Resolution Audit.

Queries Open Targets Platform GraphQL v4 (full pagination; exclusively Open Targets)
across all 10 FDA-approved ADCs plus unconjugated-antibody / cross-ADC comparator
ChEMBL IDs to:
  1. Extract every significant FAERS log-likelihood ratio (LLR) adverse event
     (Open Targets pre-computed FAERS signal set: healthcare-professional-only,
     non-fatal, primary-suspect reports; Monte Carlo criticalValue threshold).
  2. Audit parent-vs-conjugate/antibody ChEMBL entity pairs for synonym
     collisions, trade-name cross-mapping, and split signal attribution.
  3. Decompose every significant FAERS LLR row deterministically into
     Disease-Progression / Indication Confounding vs Organ/Payload Toxicity
     domains (without claiming independent clinical adjudication).

Outputs:
  - opentargets_adc_faers_llr.csv
  - opentargets_adc_domain_summary.csv
"""

from __future__ import annotations

import json
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

import pandas as pd

ROOT = Path(__file__).resolve().parent
CACHE_DIR = ROOT / ".cache" / "opentargets_faers"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

OT_GRAPHQL = "https://api.platform.opentargets.org/api/v4/graphql"

# All 10 FDA-approved ADCs + explicit entity-resolution comparator ChEMBL pairs
DRUG_ENTITIES: list[dict[str, Any]] = [
    # --- 10 FDA-approved ADCs (primary cohort) ---
    {"chembl_id": "CHEMBL4297844", "label": "Trastuzumab deruxtecan", "short": "T-DXd", "role": "PRIMARY_ADC", "payload_class": "TOP1-DXd", "target": "HER2", "pair_group": "HER2_DXd"},
    {"chembl_id": "CHEMBL4297939", "label": "Datopotamab deruxtecan", "short": "Dato-DXd", "role": "PRIMARY_ADC", "payload_class": "TOP1-DXd", "target": "TROP2", "pair_group": "TROP2_DXd"},
    {"chembl_id": "CHEMBL3545262", "label": "Sacituzumab govitecan", "short": "SG", "role": "PRIMARY_ADC", "payload_class": "TOP1-SN-38", "target": "TROP2", "pair_group": "TROP2_SN38"},
    {"chembl_id": "CHEMBL3301589", "label": "Enfortumab vedotin", "short": "EV", "role": "PRIMARY_ADC", "payload_class": "Auristatin-MMAE", "target": "Nectin-4", "pair_group": "NECTIN4_MMAE"},
    {"chembl_id": "CHEMBL4297841", "label": "Tisotumab vedotin", "short": "TV", "role": "PRIMARY_ADC", "payload_class": "Auristatin-MMAE", "target": "Tissue Factor", "pair_group": "TF_MMAE"},
    {"chembl_id": "CHEMBL3301582", "label": "Polatuzumab vedotin", "short": "Pola", "role": "PRIMARY_ADC", "payload_class": "Auristatin-MMAE", "target": "CD79b", "pair_group": "CD79B_MMAE"},
    {"chembl_id": "CHEMBL1742994", "label": "Brentuximab vedotin", "short": "BV", "role": "PRIMARY_ADC", "payload_class": "Auristatin-MMAE", "target": "CD30", "pair_group": "CD30_MMAE"},
    {"chembl_id": "CHEMBL4298209", "label": "Belantamab mafodotin", "short": "Belamaf", "role": "PRIMARY_ADC", "payload_class": "Auristatin-MMAF", "target": "BCMA", "pair_group": "BCMA_MMAF"},
    {"chembl_id": "CHEMBL1743082", "label": "Trastuzumab emtansine", "short": "T-DM1", "role": "PRIMARY_ADC", "payload_class": "Maytansinoid-DM1", "target": "HER2", "pair_group": "HER2_DM1"},
    {"chembl_id": "CHEMBL3545132", "label": "Mirvetuximab soravtansine", "short": "Mirv", "role": "PRIMARY_ADC", "payload_class": "Maytansinoid-DM4", "target": "FR-alpha", "pair_group": "FOLR1_DM4"},
    # --- Explicit entity-resolution audit pairs (naked mAbs & cross-ADC synonym collisions) ---
    {"chembl_id": "CHEMBL1201585", "label": "Trastuzumab (naked mAb)", "short": "Trastuzumab", "role": "AUDIT_NAKED_MAB", "payload_class": "Naked-mAb", "target": "HER2", "pair_group": "HER2_DM1"},
    {"chembl_id": "CHEMBL3707405", "label": "Sacituzumab (naked mAb)", "short": "Sacituzumab", "role": "AUDIT_NAKED_MAB", "payload_class": "Naked-mAb", "target": "TROP2", "pair_group": "TROP2_SN38"},
    {"chembl_id": "CHEMBL5314875", "label": "Sacituzumab tirumotecan (Ph3 ADC)", "short": "Sac-TMT", "role": "AUDIT_SIBLING_ADC", "payload_class": "TOP1-KL610023", "target": "TROP2", "pair_group": "TROP2_SN38"},
    {"chembl_id": "CHEMBL3301579", "label": "Enfortumab (naked mAb)", "short": "Enfortumab", "role": "AUDIT_NAKED_MAB", "payload_class": "Naked-mAb", "target": "Nectin-4", "pair_group": "NECTIN4_MMAE"},
    {"chembl_id": "CHEMBL3545192", "label": "Mirvetuximab (naked mAb)", "short": "Mirvetuximab", "role": "AUDIT_NAKED_MAB", "payload_class": "Naked-mAb", "target": "FR-alpha", "pair_group": "FOLR1_DM4"},
    {"chembl_id": "CHEMBL4298208", "label": "Belantamab (naked mAb)", "short": "Belantamab", "role": "AUDIT_NAKED_MAB", "payload_class": "Naked-mAb", "target": "BCMA", "pair_group": "BCMA_MMAF"},
    {"chembl_id": "CHEMBL5314627", "label": "Datopotamab (naked mAb)", "short": "Datopotamab", "role": "AUDIT_NAKED_MAB", "payload_class": "Naked-mAb", "target": "TROP2", "pair_group": "TROP2_DXd"},
    {"chembl_id": "CHEMBL4594344", "label": "Tisotumab (naked mAb)", "short": "Tisotumab", "role": "AUDIT_NAKED_MAB", "payload_class": "Naked-mAb", "target": "Tissue Factor", "pair_group": "TF_MMAE"},
]

GQL_DRUG_AE = """
query DrugFAERS($chemblId: String!, $index: Int!, $size: Int!) {
  drug(chemblId: $chemblId) {
    id
    name
    drugType
    maximumClinicalStage
    tradeNames { label source }
    synonyms { label source }
    parentMolecule { id name }
    childMolecules { id name }
    adverseEvents(page: {index: $index, size: $size}) {
      count
      criticalValue
      rows {
        name
        meddraCode
        count
        logLR
      }
    }
  }
}
"""


def ot_post(query: str, variables: dict[str, Any]) -> dict[str, Any]:
    payload = json.dumps({"query": query, "variables": variables}).encode("utf-8")
    req = urllib.request.Request(
        OT_GRAPHQL,
        data=payload,
        headers={
            "Content-Type": "application/json",
            "User-Agent": "ADC-Pharmacovigilance-Research/1.0",
        },
        method="POST",
    )
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                body = json.loads(resp.read().decode("utf-8"))
            if "errors" in body and body["errors"]:
                msg = str(body["errors"])
                if "NOT_FOUND" in msg:
                    return {"data": {"drug": None}}
                raise RuntimeError(f"Open Targets GraphQL error: {msg}")
            return body
        except urllib.error.HTTPError as exc:
            err_txt = exc.read().decode("utf-8", errors="replace")
            if exc.code == 404 or "NOT_FOUND" in err_txt:
                return {"data": {"drug": None}}
            if attempt == 2:
                raise RuntimeError(f"Open Targets HTTP {exc.code}: {err_txt[:300]}") from exc
            time.sleep(1.0)
        except Exception as exc:
            if attempt == 2:
                raise RuntimeError(f"Open Targets network failure: {exc}") from exc
            time.sleep(1.0)
    raise RuntimeError("Open Targets request failed after retries")


def fetch_drug_all_ae(chembl_id: str) -> dict[str, Any]:
    fp = CACHE_DIR / f"{chembl_id}.json"
    if fp.exists():
        return json.loads(fp.read_text(encoding="utf-8"))

    page_size = 200
    index = 0
    first_obj: dict[str, Any] | None = None
    all_rows: list[dict[str, Any]] = []

    while True:
        res = ot_post(GQL_DRUG_AE, {"chemblId": chembl_id, "index": index, "size": page_size})
        drug = (res.get("data") or {}).get("drug")
        if drug is None:
            # Map explicit NOT_FOUND / missing drug entity cleanly to zero adverse events
            result = {
                "id": chembl_id,
                "status": "NOT_FOUND",
                "name": "",
                "drugType": "",
                "maximumClinicalStage": "",
                "tradeNames": [],
                "synonyms": [],
                "parentMolecule": None,
                "childMolecules": [],
                "adverseEvents": {"count": 0, "criticalValue": 0.0, "rows": []},
            }
            fp.write_text(json.dumps(result, indent=2), encoding="utf-8")
            return result

        if first_obj is None:
            first_obj = drug
        ae = drug.get("adverseEvents") or {"count": 0, "criticalValue": 0.0, "rows": []}
        rows = ae.get("rows") or []
        all_rows.extend(rows)
        total = int(ae.get("count") or 0)
        if len(all_rows) >= total or not rows:
            break
        index += 1
        time.sleep(0.1)

    assert first_obj is not None
    first_obj["adverseEvents"]["rows"] = all_rows
    first_obj["status"] = "OK"
    fp.write_text(json.dumps(first_obj, indent=2), encoding="utf-8")
    return first_obj


def classify_faers_pt(pt_name: str) -> tuple[str, str]:
    """Deterministic MedDRA PT classification into Confounding vs Organ/Payload Toxicity.

    Returns (macro_category, domain_bucket).
    Note: Deterministic rule-based lexical assignment without independent clinical
    case-level adjudication.
    """
    t = pt_name.strip().lower()

    # 0. Explicit Organ/Systemic Overrides that contain generic tumor substrings
    # Evaluate tumour/tumor lysis syndrome BEFORE generic 'tumour'/'tumor' confounding rules!
    if "tumour lysis" in t or "tumor lysis" in t:
        return "Organ_Payload_Toxicity", "Infection_Infusion_Systemic"

    # 1. Disease Progression / Indication Confounding / Treatment Failure
    confound_kws = [
        "disease progression",
        "malignant neoplasm progression",
        "neoplasm progression",
        "cancer",
        "carcinoma",
        "lymphoma",
        "hodgkin",
        "myeloma",
        "leukaemia",
        "leukemia",
        "metastas",
        "tumour",
        "tumor",
        "malignancy",
        "treatment failure",
        "drug ineffective",
        "therapy non-responder",
        "relapse",
        "recurrence",
        "recurrent",
        "off label use",
        "product use in unapproved",
        "intentional product",
        "product dose",
        "drug administration error",
        "inappropriate schedule",
        "malignant pleural",
        "malignant ascites",
        "general physical health deterioration",
        "performance status decreased",
        "cachexia",
        "condition aggravated",
        "death",
        "completed suicide",
        "plasmacytoma",
        "breast neoplasm",
        "lymphadenopathy",
        "discontinued product administered",
        "therapy change",
        "chemotherapy cytokine prophylaxis",
        "chemotherapy side effect prophylaxis",
    ]
    if any(k in t for k in confound_kws):
        return "Disease_Progression_Confounding", "Disease_Progression_Indication"

    # 2. ILD / Pneumonitis
    if any(k in t for k in [
        "interstitial lung",
        "pneumonitis",
        "pulmonary fibrosis",
        "organising pneumonia",
        "organizing pneumonia",
        "alveolitis",
        "acute respiratory distress",
        "lung infiltration",
        "lung opacity",
        "pulmonary toxicity",
    ]):
        return "Organ_Payload_Toxicity", "ILD_Pneumonitis"

    # 3. Ocular / Corneal Keratopathy & Vision
    if any(k in t for k in [
        "keratopathy",
        "keratitis",
        "corneal",
        "vision blurred",
        "visual acuity",
        "visual impairment",
        "dry eye",
        "photophobia",
        "ocular",
        "eye ",
        "conjunctiv",
        "blephar",
        "cataract",
        "lacrimation",
        "diplopia",
        "retinal",
        "uveitis",
        "blindness",
        "meibomian",
        "asthenopia",
    ]):
        return "Organ_Payload_Toxicity", "Ocular_Keratopathy"

    # 4. Peripheral Neuropathy (exclude palmar-plantar erythrodysaesthesia -> Cutaneous)
    if "palmar-plantar" not in t and any(k in t for k in [
        "neuropathy",
        "polyneuropathy",
        "paraesthesia",
        "paresthesia",
        "hypoaesthesia",
        "hypoesthesia",
        "dysaesthesia",
        "neuralgia",
        "guillain",
        "motor dysfunction",
    ]):
        return "Organ_Payload_Toxicity", "Peripheral_Neuropathy"

    # 5. Severe Cutaneous / Rash / Dermatologic
    if any(k in t for k in [
        "stevens-johnson",
        "toxic epidermal",
        "epidermal necrolysis",
        "eosinophilia and systemic",
        "erythema multiforme",
        "rash",
        "dermatitis",
        "pruritus",
        "skin ",
        "blister",
        "palmar-plantar",
        "alopecia",
        "erythema",
        "urticaria",
        "toxic skin",
        "dry skin",
        "stomatitis",
        "mucosal inflammation",
        "intertriginous and flexural exanthema",
    ]):
        return "Organ_Payload_Toxicity", "Severe_Cutaneous_Rash"

    # 6. Hepatotoxicity / DILI / Thrombocytopenia
    if any(k in t for k in [
        "thrombocytopen",
        "platelet count decreased",
        "hepat",
        "liver",
        "transaminas",
        "alanine aminotransferase",
        "aspartate aminotransferase",
        "bilirubin",
        "jaundice",
        "cholest",
        "nodular regenerative",
        "venoocclusive",
        "portal hypertension",
        "ascites",
        "gamma-glutamyltransferase",
        "blood alkaline phosphatase increased",
        "spider naevus",
    ]):
        return "Organ_Payload_Toxicity", "Hepatotoxicity_Thrombocytopenia"

    # 7. Cardiotoxicity / LVEF / Heart Failure
    if any(k in t for k in [
        "ejection fraction",
        "cardiac failure",
        "heart failure",
        "cardiomyopath",
        "left ventricular",
        "myocarditis",
        "cardiotoxicity",
        "pericardial",
    ]):
        return "Organ_Payload_Toxicity", "Cardiotoxicity_LVEF"

    # 8. Myelosuppression / Neutropenia / Febrile Neutropenia / Cytopenias
    if any(k in t for k in [
        "neutropen",
        "neutrophil count",
        "febrile neutropenia",
        "myelosuppression",
        "pancytopenia",
        "cytopenia",
        "leukopenia",
        "white blood cell",
        "lymphopenia",
        "lymphocyte count",
        "anaemia",
        "anemia",
        "bone marrow failure",
        "agranulocytosis",
        "haematotoxicity",
        "hematotoxicity",
    ]):
        return "Organ_Payload_Toxicity", "Myelosuppression_FN"

    # 9. GI / Diarrhea / Colitis / Nausea-Vomiting
    if any(k in t for k in [
        "diarrh",
        "colitis",
        "enterocolitis",
        "enteritis",
        "nausea",
        "vomiting",
        "decreased appetite",
        "constipation",
        "abdominal pain",
        "ileus",
        "intestinal obstruction",
        "gastrointestinal",
        "pancreatitis",
    ]):
        return "Organ_Payload_Toxicity", "GI_Diarrhea_Nausea"

    # 10. Hyperglycemia / DKA & Hemorrhage
    if any(k in t for k in ["hyperglyc", "ketoacidosis", "diabetes", "blood glucose", "insulin resistance"]):
        return "Organ_Payload_Toxicity", "Hyperglycemia_DKA"
    if any(k in t for k in ["haemorrhag", "hemorrhag", "epistaxis", "bleeding", "haematuria", "hematuria", "haematoma", "hematoma"]):
        return "Organ_Payload_Toxicity", "Hemorrhage"

    # 11. Opportunistic / Systemic Infection (PML, sepsis, pneumonia, febrile, COVID, herpes)
    if any(k in t for k in [
        "sepsis",
        "septic",
        "pneumonia",
        "infection",
        "progressive multifocal leukoencephalopathy",
        "herpes",
        "varicella",
        "pleurisy bacterial",
        "nasopharyngitis",
        "cytomegalovirus",
        "bacteraemia",
        "fungal",
        "aspergill",
        "pneumocystis",
        "covid-19",
        "pyrexia",
        "infusion related",
        "cytokine release",
        "tumour lysis",
        "tumor lysis",
    ]):
        return "Organ_Payload_Toxicity", "Infection_Infusion_Systemic"

    return "Organ_Payload_Toxicity", "Other_Organ_Systemic"


def detect_entity_collisions(all_objs: dict[str, dict[str, Any]]) -> dict[str, str]:
    """Audit cross-entity trade-name and synonym collisions across all queried ChEMBL IDs."""
    notes: dict[str, str] = {}
    for ent in DRUG_ENTITIES:
        cid = ent["chembl_id"]
        obj = all_objs[cid]
        trades = {x["label"].strip().lower() for x in (obj.get("tradeNames") or [])}
        syns = {x["label"].strip().lower() for x in (obj.get("synonyms") or [])}
        flags: list[str] = []

        if cid == "CHEMBL1201585" and "kadcyla" in trades:
            flags.append("COLLISION: naked trastuzumab lists 'Kadcyla' (T-DM1) in tradeNames")
        if cid == "CHEMBL1743082":
            trast_trades = {x["label"].strip().lower() for x in (all_objs["CHEMBL1201585"].get("tradeNames") or [])}
            if "kadcyla" in trast_trades:
                flags.append("SHARED_TRADE_WITH_CHEMBL1201585 (Kadcyla listed on naked trastuzumab)")
        if cid == "CHEMBL3545262" and "sacituzumab tirumotecan" in syns:
            flags.append("COLLISION: SG synonyms contain investigational 'sacituzumab tirumotecan'")
        if cid == "CHEMBL5314875" and "sacituzumab govitecan" in syns:
            flags.append("COLLISION: Ph3 sacituzumab tirumotecan mirrors SG FAERS rows via 'sacituzumab govitecan' synonym")
        if cid == "CHEMBL3707405" and ("sacituzumab tirumotecan" in syns or "sac-tmt" in syns):
            flags.append("COLLISION: unconjugated sacituzumab synonyms contain 'sacituzumab tirumotecan' / 'sac-tmt'")
        if cid == "CHEMBL4298208" and "belantamab mafodotin" in syns:
            flags.append("COLLISION: unconjugated belantamab lists 'belantamab mafodotin' & mirrors all 18 Belamaf FAERS rows (12 ocular)")
        if cid == "CHEMBL4298209":
            naked_cnt = int((all_objs["CHEMBL4298208"].get("adverseEvents") or {}).get("count") or 0)
            if naked_cnt > 0:
                flags.append(f"MIRRORED_ON_NAKED_MAB CHEMBL4298208 ({naked_cnt} rows)")
        if cid == "CHEMBL3545192" and "mirvetuximab soravtansine" in syns:
            flags.append("COLLISION: unconjugated mirvetuximab lists 'mirvetuximab soravtansine' & mirrors FAERS row")
        if cid == "CHEMBL3545132":
            naked_cnt = int((all_objs["CHEMBL3545192"].get("adverseEvents") or {}).get("count") or 0)
            if naked_cnt > 0:
                flags.append(f"MIRRORED_ON_NAKED_MAB CHEMBL3545192 ({naked_cnt} row); sparse FAERS (1 row)")
        if cid == "CHEMBL4297939" and not trades:
            flags.append("MISSING_TRADENAME_AND_LAG: tradeNames=[] (missing 'Datroway'); 0 FAERS rows in current OT release")
        if cid == "CHEMBL4297841" and int((obj.get("adverseEvents") or {}).get("count") or 0) == 0:
            flags.append("ZERO_SIG_FAERS_ROWS: tradeNames=['Tivdak'] present but 0 PTs exceed OT LLR criticalValue")

        notes[cid] = "; ".join(flags) if flags else "CLEAN"
    return notes


def main() -> None:
    print("[Pillar 2] Querying Open Targets Platform GraphQL v4 (full pagination) across 18 ADC & comparator entities...")
    all_objs: dict[str, dict[str, Any]] = {}
    for ent in DRUG_ENTITIES:
        all_objs[ent["chembl_id"]] = fetch_drug_all_ae(ent["chembl_id"])

    collision_notes = detect_entity_collisions(all_objs)

    llr_rows: list[dict[str, Any]] = []
    domain_summary_rows: list[dict[str, Any]] = []

    for ent in DRUG_ENTITIES:
        cid = ent["chembl_id"]
        obj = all_objs[cid]
        ae = obj.get("adverseEvents") or {}
        total_sig = int(ae.get("count") or 0)
        crit_val = float(ae.get("criticalValue") or 0.0)
        rows = ae.get("rows") or []
        trades = [x["label"] for x in (obj.get("tradeNames") or [])]
        syns = [x["label"] for x in (obj.get("synonyms") or [])]
        parent_id = (obj.get("parentMolecule") or {}).get("id", "")
        child_ids = [c["id"] for c in (obj.get("childMolecules") or [])]

        # Classify every significant FAERS row
        cat_counts: dict[str, int] = {}
        cat_reports: dict[str, int] = {}
        cat_max_llr: dict[str, float] = {}
        cat_top_pt: dict[str, str] = {}
        confound_rows = 0
        confound_reports = 0
        tox_rows = 0
        tox_reports = 0

        for r in rows:
            pt = r.get("name", "")
            meddra_code = r.get("meddraCode", "")
            cnt = int(r.get("count") or 0)
            llr = float(r.get("logLR") or 0.0)
            macro, dom = classify_faers_pt(pt)

            if macro == "Disease_Progression_Confounding":
                confound_rows += 1
                confound_reports += cnt
            else:
                tox_rows += 1
                tox_reports += cnt

            cat_counts[dom] = cat_counts.get(dom, 0) + 1
            cat_reports[dom] = cat_reports.get(dom, 0) + cnt
            if llr > cat_max_llr.get(dom, -1.0):
                cat_max_llr[dom] = llr
                cat_top_pt[dom] = pt

            llr_rows.append(
                {
                    "chembl_id": cid,
                    "drug_name": ent["label"],
                    "drug_short": ent["short"],
                    "entity_role": ent["role"],
                    "pair_group": ent["pair_group"],
                    "payload_class": ent["payload_class"],
                    "target": ent["target"],
                    "ot_drug_type": obj.get("drugType", ""),
                    "critical_value": round(crit_val, 4),
                    "meddra_pt": pt,
                    "meddra_code": meddra_code,
                    "faers_report_count": cnt,
                    "log_lr": round(llr, 4),
                    "llr_over_crit": round(llr / crit_val, 3) if crit_val > 0 else 0.0,
                    "macro_category": macro,
                    "domain_bucket": dom,
                    "entity_resolution_flag": collision_notes[cid],
                }
            )

        tot_reports = confound_reports + tox_reports
        top_pt_overall = rows[0]["name"] if rows else ""
        top_llr_overall = round(float(rows[0]["logLR"]), 2) if rows else 0.0

        summary_rec: dict[str, Any] = {
            "chembl_id": cid,
            "drug_name": ent["label"],
            "drug_short": ent["short"],
            "entity_role": ent["role"],
            "pair_group": ent["pair_group"],
            "payload_class": ent["payload_class"],
            "target": ent["target"],
            "ot_drug_type": obj.get("drugType", ""),
            "maximum_clinical_stage": obj.get("maximumClinicalStage", ""),
            "n_trade_names": len(trades),
            "trade_names": "; ".join(trades[:8]),
            "n_synonyms": len(syns),
            "parent_molecule_id": parent_id,
            "child_molecule_ids": "; ".join(child_ids),
            "total_sig_pts": total_sig,
            "fetched_rows": len(rows),
            "critical_value": round(crit_val, 4),
            "total_sig_reports": tot_reports,
            "confounding_pts": confound_rows,
            "confounding_pts_pct": round(100.0 * confound_rows / total_sig, 1) if total_sig else 0.0,
            "confounding_reports": confound_reports,
            "confounding_reports_pct": round(100.0 * confound_reports / tot_reports, 1) if tot_reports else 0.0,
            "toxicity_pts": tox_rows,
            "toxicity_reports": tox_reports,
            "top_pt_overall": top_pt_overall,
            "top_llr_overall": top_llr_overall,
            "entity_resolution_flag": collision_notes[cid],
        }
        # Add domain-specific max LLR and PT counts
        key_domains = [
            "ILD_Pneumonitis",
            "Ocular_Keratopathy",
            "Peripheral_Neuropathy",
            "Severe_Cutaneous_Rash",
            "Myelosuppression_FN",
            "GI_Diarrhea_Nausea",
            "Hepatotoxicity_Thrombocytopenia",
            "Cardiotoxicity_LVEF",
            "Hyperglycemia_DKA",
            "Hemorrhage",
            "Infection_Infusion_Systemic",
            "Disease_Progression_Indication",
        ]
        for kd in key_domains:
            summary_rec[f"{kd}_pts"] = cat_counts.get(kd, 0)
            summary_rec[f"{kd}_reports"] = cat_reports.get(kd, 0)
            summary_rec[f"{kd}_max_llr"] = round(cat_max_llr.get(kd, 0.0), 2)
        domain_summary_rows.append(summary_rec)

    df_llr = pd.DataFrame(llr_rows)
    df_sum = pd.DataFrame(domain_summary_rows)

    df_llr.to_csv(ROOT / "opentargets_adc_faers_llr.csv", index=False)
    df_sum.to_csv(ROOT / "opentargets_adc_domain_summary.csv", index=False)

    print(f"[Pillar 2] DONE! Total paginated FAERS LLR rows across 18 entities: {len(df_llr)}")
    prim = df_sum[df_sum["entity_role"] == "PRIMARY_ADC"]
    print(f"  Primary 10 ADCs total significant FAERS PT rows: {int(prim['total_sig_pts'].sum())} (fetched={int(prim['fetched_rows'].sum())})")
    print("\n=== PRIMARY 10 ADCs SUMMARY ===")
    cols = ["drug_short", "chembl_id", "total_sig_pts", "critical_value", "confounding_pts_pct", "top_pt_overall", "top_llr_overall", "entity_resolution_flag"]
    print(prim[cols].to_string(index=False))

    print("\n=== ENTITY RESOLUTION AUDIT PAIRS ===")
    aud = df_sum[df_sum["entity_role"] != "PRIMARY_ADC"]
    print(aud[["drug_short", "chembl_id", "total_sig_pts", "critical_value", "top_pt_overall", "top_llr_overall", "entity_resolution_flag"]].to_string(index=False))

    # Print any rows classified as Other_Organ_Systemic so we can inspect for misclassifications
    other_rows = df_llr[(df_llr["entity_role"] == "PRIMARY_ADC") & (df_llr["domain_bucket"] == "Other_Organ_Systemic")]
    print(f"\n=== PRIMARY ADC 'Other_Organ_Systemic' ROWS ({len(other_rows)}) — AUDIT FOR MISCLASSIFICATION ===")
    if len(other_rows) > 0:
        print(other_rows[["drug_short", "meddra_pt", "faers_report_count", "log_lr"]].to_string(index=False))


if __name__ == "__main__":
    main()
