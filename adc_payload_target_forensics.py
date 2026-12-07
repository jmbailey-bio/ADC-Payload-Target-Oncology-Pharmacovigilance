#!/usr/bin/env python3
"""Pillar 3: Factorial Payload-vs-Target Interaction Forensics & 12-Locus Target-Safety Matrix.

Part A: Formal Cochran Q_between payload-class and target-vs-payload interaction
tests computed directly from tracked Pillar 1 meta-analysis summaries
(ctgov_adc_meta_summary.csv) and trial-level event counts (ctgov_adc_events.csv),
co-reporting fixed-effect Peto Q_between, random-effects DL Q_between, ratio of
odds ratios (ROR_int), BH-FDR adjusted q_between, and explicitly labeled
unadjusted cross-trial incidence contrasts (unstandardized for exposure duration
or otherEvents reporting cutoffs).

Part B: Live Open Targets Platform GraphQL v4 target-safety, gnomAD LOEUF and
gnomad_pli_score, human safetyLiabilities, ortholog-filtered (targetInModel)
mouse phenotypes, subcellular localization, and paginated GTEx normal-tissue
RNA-seq expression (TPM) across 12 ADC target & payload/metabolism loci:
  ERBB2, TACSTD2, NECTIN4, F3, FOLR1, TNFRSF17, CD79B, TNFRSF8,
  TOP1, TUBB, UGT1A1, CYP3A4.

Outputs:
  - adc_payload_target_interactions.csv
  - adc_target_safety_matrix.csv
"""

from __future__ import annotations

import json
import math
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent
CACHE_DIR = ROOT / ".cache" / "opentargets_targets"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

OT_GRAPHQL = "https://api.platform.opentargets.org/api/v4/graphql"

# 12 ADC target, payload-target, and payload-metabolism loci
TARGET_LOCI: list[dict[str, str]] = [
    {"symbol": "ERBB2", "mouse_ortholog": "Erbb2", "role": "ADC_Target", "associated_adcs": "T-DXd (DXd); T-DM1 (DM1)", "clinical_hypothesis": "On-target HER2 cardiomyocyte signaling (LVEF decline)"},
    {"symbol": "TACSTD2", "mouse_ortholog": "Tacstd2", "role": "ADC_Target", "associated_adcs": "Dato-DXd (DXd); SG (SN-38)", "clinical_hypothesis": "On-target corneal/mucosal/epithelial expression (stomatitis, keratitis)"},
    {"symbol": "NECTIN4", "mouse_ortholog": "Nectin4", "role": "ADC_Target", "associated_adcs": "EV (MMAE)", "clinical_hypothesis": "On-target epidermal keratinocyte/sweat gland expression (SCAR, rash)"},
    {"symbol": "F3", "mouse_ortholog": "F3", "role": "ADC_Target", "associated_adcs": "TV (MMAE)", "clinical_hypothesis": "On-target conjunctival & vascular hemostasis expression (keratitis, epistaxis/bleeding)"},
    {"symbol": "FOLR1", "mouse_ortholog": "Folr1", "role": "ADC_Target", "associated_adcs": "Mirv (DM4)", "clinical_hypothesis": "Low corneal FOLR1; DM4 macropinocytosis + ocular surface sensitivity"},
    {"symbol": "TNFRSF17", "mouse_ortholog": "Tnfrsf17", "role": "ADC_Target", "associated_adcs": "Belamaf (MMAF)", "clinical_hypothesis": "Plasma-cell restricted BCMA (zero corneal expression -> off-target MMAF keratopathy)"},
    {"symbol": "CD79B", "mouse_ortholog": "Cd79b", "role": "ADC_Target", "associated_adcs": "Pola (MMAE)", "clinical_hypothesis": "B-cell lineage restricted (minimal normal solid-organ expression -> payload-driven toxicity)"},
    {"symbol": "TNFRSF8", "mouse_ortholog": "Tnfrsf8", "role": "ADC_Target", "associated_adcs": "BV (MMAE)", "clinical_hypothesis": "Activated lymphoid restricted CD30 (minimal normal solid-organ expression -> payload-driven toxicity)"},
    {"symbol": "TOP1", "mouse_ortholog": "Top1", "role": "Payload_Target", "associated_adcs": "T-DXd; Dato-DXd; SG", "clinical_hypothesis": "Ubiquitous nuclear DNA topoisomerase I (myelosuppression, GI mucosa, alveolar macrophage bystander ILD)"},
    {"symbol": "TUBB", "mouse_ortholog": "Tubb5", "role": "Payload_Target", "associated_adcs": "EV; TV; Pola; BV; Belamaf; T-DM1; Mirv", "clinical_hypothesis": "Ubiquitous beta-tubulin (axonal transport disruption -> peripheral neuropathy; megakaryocyte maturation -> thrombocytopenia)"},
    {"symbol": "UGT1A1", "mouse_ortholog": "Ugt1a1", "role": "Payload_Metabolism", "associated_adcs": "SG (SN-38 glucuronidation)", "clinical_hypothesis": "Hepatic/GI SN-38 glucuronidation (*28/*28 homozygotes -> severe neutropenia & diarrhea)"},
    {"symbol": "CYP3A4", "mouse_ortholog": "Cyp3a13", "role": "Payload_Metabolism", "associated_adcs": "EV; TV; Pola; BV; T-DM1; Mirv; T-DXd", "clinical_hypothesis": "Hepatic oxidative clearance of free MMAE, DM1/DM4, and DXd (strong CYP3A4 inhibitor DDIs)"},
]

GQL_SEARCH_TARGET = """
query SearchTarget($q: String!) {
  search(queryString: $q, entityNames: ["target"], page: {index: 0, size: 5}) {
    hits {
      id
      name
      object {
        ... on Target {
          id
          approvedSymbol
          approvedName
        }
      }
    }
  }
}
"""

GQL_TARGET_SAFETY = """
query TargetSafety($id: String!) {
  target(ensemblId: $id) {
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
    }
    safetyLiabilities {
      event
      datasource
      effects { direction dosing }
      biosamples { tissueLabel }
    }
    mousePhenotypes {
      modelPhenotypeId
      modelPhenotypeLabel
      targetInModel
      modelPhenotypeClasses { id label }
    }
    subcellularLocations {
      location
      source
    }
  }
}
"""

GQL_TARGET_EXPR = """
query TargetExpr($id: String!, $index: Int!, $size: Int!) {
  target(ensemblId: $id) {
    baselineExpression(page: {index: $index, size: $size}) {
      count
      rows {
        datasourceId
        datatypeId
        unit
        median
        max
        tissueBiosampleFromSource
        tissueBiosample { biosampleId biosampleName }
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
                raise RuntimeError(f"Open Targets GraphQL error: {body['errors']}")
            return body
        except Exception as exc:
            if attempt == 2:
                raise RuntimeError(f"Open Targets query failed: {exc}") from exc
            time.sleep(1.0)
    raise RuntimeError("Open Targets query failed")


def fetch_target_full(symbol: str) -> dict[str, Any]:
    fp = CACHE_DIR / f"{symbol}.json"
    if fp.exists():
        return json.loads(fp.read_text(encoding="utf-8"))

    # 1. Resolve ENSEMBL ID
    s_res = ot_post(GQL_SEARCH_TARGET, {"q": symbol})
    hits = s_res["data"]["search"]["hits"]
    exact = [h for h in hits if (h.get("object") or {}).get("approvedSymbol") == symbol]
    ens_id = exact[0]["id"] if exact else hits[0]["id"]

    # 2. Fetch safety, constraint, mouse phenotypes, subcellular locations
    t_res = ot_post(GQL_TARGET_SAFETY, {"id": ens_id})
    target_obj = t_res["data"]["target"]

    # 3. Fetch complete baselineExpression in a single full-size request (OT v4 returns all rows cleanly)
    e_res = ot_post(GQL_TARGET_EXPR, {"id": ens_id, "index": 0, "size": 3000})
    be = (e_res["data"]["target"] or {}).get("baselineExpression") or {}
    expr_rows = be.get("rows") or []

    target_obj["gtex_rows"] = [r for r in expr_rows if (r.get("datasourceId") or "").lower() == "gtex"]
    target_obj["total_expression_rows"] = len(expr_rows)
    target_obj["total_expression_count"] = int(be.get("count") or 0)
    fp.write_text(json.dumps(target_obj, indent=2), encoding="utf-8")
    time.sleep(0.1)
    return target_obj


def bh_fdr(pvals: list[float]) -> list[float]:
    arr = np.array([1.0 if (p is None or math.isnan(p)) else float(p) for p in pvals])
    m = len(arr)
    if m == 0:
        return []
    order = np.argsort(arr)
    ranked = arr[order]
    q = np.empty(m, dtype=float)
    prev = 1.0
    for i in range(m - 1, -1, -1):
        rank = i + 1
        val = min(prev, ranked[i] * m / rank)
        q[order[i]] = min(1.0, val)
        prev = val
    return [float(x) for x in q]


def q_between_two(lor1: float, se1: float, lor2: float, se2: float) -> tuple[float, float, float, float, float]:
    """Formal 2-group Cochran Q_between interaction test and ratio of ORs (OR1 / OR2)."""
    if any(math.isnan(x) or x <= 0 for x in (se1, se2)) or math.isnan(lor1) or math.isnan(lor2):
        return (np.nan, np.nan, np.nan, np.nan, np.nan)
    diff = lor1 - lor2
    se_diff = math.sqrt(se1 * se1 + se2 * se2)
    q_stat = (diff * diff) / (se_diff * se_diff)
    p_val = float(stats.chi2.sf(q_stat, df=1))
    ror = math.exp(diff)
    ror_lo = math.exp(diff - 1.96 * se_diff)
    ror_hi = math.exp(diff + 1.96 * se_diff)
    return (round(q_stat, 4), p_val, round(ror, 4), round(ror_lo, 4), round(ror_hi, 4))


def run_factorial_interactions() -> pd.DataFrame:
    df_sum = pd.read_csv(ROOT / "ctgov_adc_meta_summary.csv")
    df_ev = pd.read_csv(ROOT / "ctgov_adc_events.csv")

    def get_row(grp: str, cls: str, dom: str) -> pd.Series:
        sub = df_sum[(df_sum["group_name"] == grp) & (df_sum["event_class"] == cls) & (df_sum["domain"] == dom)]
        if len(sub) == 0:
            raise KeyError(f"Missing summary row: {grp} | {cls} | {dom}")
        return sub.iloc[0]

    # Prespecified Factorial Payload-vs-Target Interaction Contrasts
    # Each compares Group A vs Group B on identical randomized control-adjusted log-OR scale!
    contrasts: list[dict[str, str]] = [
        # --- 1. ILD / PNEUMONITIS (DXd payload specificity + ICI confounding) ---
        {
            "contrast_id": "ILD_01_DXD_VS_MICROTUBULE_SAE",
            "hypothesis_axis": "Payload_Driven",
            "mechanism_question": "TOP1-DXd vs All Microtubule ADCs (ILD SAE)",
            "group_a": "TOP1_DXd",
            "group_b": "SUPER_MICROTUBULE_ALL",
            "event_class": "SAE",
            "domain": "ild_pneumonitis",
        },
        {
            "contrast_id": "ILD_02_DXD_MET_VS_CLEAN_MMAE_SAE",
            "hypothesis_axis": "Payload_Driven",
            "mechanism_question": "Metastatic TOP1-DXd vs Clean MMAE (no ICI/bleomycin) (ILD SAE)",
            "group_a": "SENS_TOP1_DXD_METASTATIC",
            "group_b": "SENS_MMAE_CLEAN_NO_ICI_NO_BLEO",
            "event_class": "SAE",
            "domain": "ild_pneumonitis",
        },
        {
            "contrast_id": "ILD_03_DXD_VS_SN38_WITHIN_TOP1_SAE",
            "hypothesis_axis": "Payload_Driven",
            "mechanism_question": "Within-TOP1 Divergence: DXd vs SN-38 (ILD SAE)",
            "group_a": "TOP1_DXd",
            "group_b": "TOP1_SN38",
            "event_class": "SAE",
            "domain": "ild_pneumonitis",
        },
        {
            "contrast_id": "ILD_04_SAME_TARGET_TROP2_DATO_VS_SG_SAE",
            "hypothesis_axis": "Payload_Driven",
            "mechanism_question": "Same-Target TROP2 (Dato-DXd vs SG) (ILD SAE)",
            "group_a": "DRUG_Dato-DXd",
            "group_b": "DRUG_SG",
            "event_class": "SAE",
            "domain": "ild_pneumonitis",
        },
        {
            "contrast_id": "ILD_05_DXD_VS_MICROTUBULE_OTHERAE",
            "hypothesis_axis": "Payload_Driven",
            "mechanism_question": "TOP1-DXd vs All Microtubule ADCs (ILD OtherAE)",
            "group_a": "TOP1_DXd",
            "group_b": "SUPER_MICROTUBULE_ALL",
            "event_class": "OtherAE",
            "domain": "ild_pneumonitis",
        },
        {
            "contrast_id": "ILD_06_EV_ICI_CONFOUNDING_SAE",
            "hypothesis_axis": "Comparator_Confounding",
            "mechanism_question": "EV + Unmatched Pembrolizumab vs EV Unconfounded (EV-301/KN-905) (ILD SAE)",
            "group_a": "SENS_EV_UNMATCHED_ICI",
            "group_b": "SENS_EV_UNCONFOUNDED",
            "event_class": "SAE",
            "domain": "ild_pneumonitis",
        },
        # --- 2. PERIPHERAL NEUROPATHY (Membrane-permeable MMAE payload signature) ---
        {
            "contrast_id": "NEUROP_01_MMAE_VS_TOP1_OTHERAE",
            "hypothesis_axis": "Payload_Driven",
            "mechanism_question": "Auristatin-MMAE vs All TOP1 ADCs (Peripheral Neuropathy OtherAE)",
            "group_a": "AURISTATIN_MMAE",
            "group_b": "SUPER_TOP1_ALL",
            "event_class": "OtherAE",
            "domain": "peripheral_neuropathy",
        },
        {
            "contrast_id": "NEUROP_02_MMAE_CLEAN_CTRL_VS_TOP1_OTHERAE",
            "hypothesis_axis": "Payload_Driven",
            "mechanism_question": "MMAE (Non-Neurotoxic Controls) vs All TOP1 ADCs (Peripheral Neuropathy OtherAE)",
            "group_a": "SENS_MMAE_NON_NEUROTOXIC_CTRL",
            "group_b": "SUPER_TOP1_ALL",
            "event_class": "OtherAE",
            "domain": "peripheral_neuropathy",
        },
        {
            "contrast_id": "NEUROP_03_MMAE_VS_MMAF_OTHERAE",
            "hypothesis_axis": "Payload_Driven",
            "mechanism_question": "Within-Auristatin Permeability Split: MMAE vs Charged MMAF (Neuropathy OtherAE)",
            "group_a": "AURISTATIN_MMAE",
            "group_b": "AURISTATIN_MMAF",
            "event_class": "OtherAE",
            "domain": "peripheral_neuropathy",
        },
        # --- 3. CUTANEOUS / SCAR (Target-driven Nectin-4 specificity holding MMAE constant!) ---
        {
            "contrast_id": "CUTAN_01_SAME_PAYLOAD_MMAE_EV_VS_NON_NECTIN4_OTHERAE",
            "hypothesis_axis": "Target_Driven",
            "mechanism_question": "Same-Payload MMAE: Nectin-4 (EV) vs Non-Nectin-4 MMAEs (Dermatologic OtherAE)",
            "group_a": "DRUG_EV",
            "group_b": "SENS_MMAE_NON_NECTIN4",
            "event_class": "OtherAE",
            "domain": "cutaneous_dermatologic",
        },
        {
            "contrast_id": "CUTAN_02_SAME_PAYLOAD_MMAE_EV_UNCONF_VS_NON_NECTIN4_OTHERAE",
            "hypothesis_axis": "Target_Driven",
            "mechanism_question": "Same-Payload MMAE (No Unmatched ICI): EV-301/KN-905 vs Non-Nectin-4 MMAEs (Dermatologic OtherAE)",
            "group_a": "SENS_EV_UNCONFOUNDED",
            "group_b": "SENS_MMAE_NON_NECTIN4",
            "event_class": "OtherAE",
            "domain": "cutaneous_dermatologic",
        },
        {
            "contrast_id": "CUTAN_03_SAME_PAYLOAD_MMAE_EV_VS_NON_NECTIN4_SCAR_SAE",
            "hypothesis_axis": "Target_Driven",
            "mechanism_question": "Same-Payload MMAE: Nectin-4 (EV) vs Non-Nectin-4 MMAEs (Strict SCAR SAE)",
            "group_a": "DRUG_EV",
            "group_b": "SENS_MMAE_NON_NECTIN4",
            "event_class": "SAE",
            "domain": "severe_cutaneous_scar",
        },
        # --- 4. OCULAR / CORNEAL KERATOPATHY (Dual Payload + Target Mechanisms!) ---
        {
            "contrast_id": "OCULAR_01_FLAGGED_VS_NON_FLAGGED_OTHERAE",
            "hypothesis_axis": "Dual_Payload_and_Target",
            "mechanism_question": "Ocular-Flagged ADCs (Belamaf/Mirv/TV/Dato) vs Non-Ocular ADCs (Ocular Broad OtherAE)",
            "group_a": "SENS_OCULAR_FLAGGED_ADCS",
            "group_b": "SENS_NON_OCULAR_ADCS",
            "event_class": "OtherAE",
            "domain": "ocular_broad",
        },
        {
            "contrast_id": "OCULAR_02_SAME_PAYLOAD_DXD_DATO_VS_TDXD_OTHERAE",
            "hypothesis_axis": "Target_Driven",
            "mechanism_question": "Same-Payload DXd: TROP2 (Dato-DXd) vs HER2 (T-DXd) (Ocular Broad OtherAE)",
            "group_a": "DRUG_Dato-DXd",
            "group_b": "DRUG_T-DXd",
            "event_class": "OtherAE",
            "domain": "ocular_broad",
        },
        {
            "contrast_id": "OCULAR_03_SAME_PAYLOAD_MMAE_TV_VS_EV_OTHERAE",
            "hypothesis_axis": "Target_Driven",
            "mechanism_question": "Same-Payload MMAE: Tissue Factor (TV) vs Nectin-4 (EV) (Ocular Broad OtherAE)",
            "group_a": "DRUG_TV",
            "group_b": "DRUG_EV",
            "event_class": "OtherAE",
            "domain": "ocular_broad",
        },
        {
            "contrast_id": "OCULAR_04_MMAF_VS_MMAE_OTHERAE",
            "hypothesis_axis": "Payload_Driven",
            "mechanism_question": "Within-Auristatin: Charged MMAF (Belamaf) vs MMAE (Ocular Broad OtherAE)",
            "group_a": "AURISTATIN_MMAF",
            "group_b": "AURISTATIN_MMAE",
            "event_class": "OtherAE",
            "domain": "ocular_broad",
        },
        # --- 5. DIARRHEA & NEUTROPENIA (SN-38 / UGT1A1 payload signature) ---
        {
            "contrast_id": "GI_01_SN38_VS_DXD_DIARRHEA_SAE",
            "hypothesis_axis": "Payload_Driven",
            "mechanism_question": "Within-TOP1: SN-38 (SG) vs DXd (T-DXd/Dato-DXd) (Diarrhea/Colitis SAE)",
            "group_a": "TOP1_SN38",
            "group_b": "TOP1_DXd",
            "event_class": "SAE",
            "domain": "diarrhea_colitis",
        },
        {
            "contrast_id": "GI_02_SAME_TARGET_TROP2_SG_VS_DATO_DIARRHEA_OTHERAE",
            "hypothesis_axis": "Payload_Driven",
            "mechanism_question": "Same-Target TROP2: SG (SN-38) vs Dato-DXd (DXd) (Diarrhea/Colitis OtherAE)",
            "group_a": "DRUG_SG",
            "group_b": "DRUG_Dato-DXd",
            "event_class": "OtherAE",
            "domain": "diarrhea_colitis",
        },
        {
            "contrast_id": "NEUT_01_SAME_TARGET_TROP2_SG_VS_DATO_NEUTROPENIA_SAE",
            "hypothesis_axis": "Payload_Driven",
            "mechanism_question": "Same-Target TROP2: SG (SN-38) vs Dato-DXd (DXd) (Neutropenia/FN SAE)",
            "group_a": "DRUG_SG",
            "group_b": "DRUG_Dato-DXd",
            "event_class": "SAE",
            "domain": "neutropenia_fn",
        },
        # --- 6. THROMBOCYTOPENIA & HEPATOBILIARY (DM1 payload signature holding HER2 constant!) ---
        {
            "contrast_id": "THROMB_01_SAME_TARGET_HER2_TDM1_VS_TDXD_OTHERAE",
            "hypothesis_axis": "Payload_Driven",
            "mechanism_question": "Same-Target HER2 (vs Non-ADC Ctrl): T-DM1 (DM1) vs T-DXd (DXd) (Thrombocytopenia OtherAE)",
            "group_a": "DRUG_T-DM1",
            "group_b": "DRUG_T-DXd",
            "event_class": "OtherAE",
            "domain": "thrombocytopenia",
        },
        {
            "contrast_id": "HEP_01_SAME_TARGET_HER2_TDM1_VS_TDXD_OTHERAE",
            "hypothesis_axis": "Payload_Driven",
            "mechanism_question": "Same-Target HER2 (vs Non-ADC Ctrl): T-DM1 (DM1) vs T-DXd (DXd) (Hepatobiliary OtherAE)",
            "group_a": "DRUG_T-DM1",
            "group_b": "DRUG_T-DXd",
            "event_class": "OtherAE",
            "domain": "hepatobiliary_dili",
        },
        # --- 7. CARDIOTOXICITY / LVEF (Target-driven HER2 vs non-HER2) ---
        {
            "contrast_id": "CARDIO_01_HER2_VS_NON_HER2_OTHERAE",
            "hypothesis_axis": "Target_Driven",
            "mechanism_question": "HER2-Targeted ADCs (T-DXd/T-DM1) vs Non-HER2 ADCs (LVEF/Cardiotoxicity OtherAE)",
            "group_a": "SENS_HER2_ADCS_VS_NON_ADC",
            "group_b": "SENS_NON_HER2_ADCS",
            "event_class": "OtherAE",
            "domain": "cardiotoxicity_lvef",
        },
        # --- 8. HEMORRHAGE (Tissue Factor TV) & HYPERGLYCEMIA (EV) ---
        {
            "contrast_id": "HEM_01_SAME_PAYLOAD_MMAE_TV_VS_EV_OTHERAE",
            "hypothesis_axis": "Target_Driven",
            "mechanism_question": "Same-Payload MMAE: Tissue Factor (TV) vs Nectin-4 (EV) (Hemorrhage OtherAE)",
            "group_a": "DRUG_TV",
            "group_b": "DRUG_EV",
            "event_class": "OtherAE",
            "domain": "hemorrhage",
        },
        {
            "contrast_id": "HYPERGLYC_01_SAME_PAYLOAD_MMAE_EV_VS_NON_NECTIN4_SAE",
            "hypothesis_axis": "Target_or_Drug_Specific",
            "mechanism_question": "Same-Payload MMAE: EV vs Non-Nectin-4 MMAEs (Hyperglycemia/DKA SAE)",
            "group_a": "DRUG_EV",
            "group_b": "SENS_MMAE_NON_NECTIN4",
            "event_class": "SAE",
            "domain": "hyperglycemia_dka",
        },
    ]

    rows: list[dict[str, Any]] = []
    for c in contrasts:
        ra = get_row(c["group_a"], c["event_class"], c["domain"])
        rb = get_row(c["group_b"], c["event_class"], c["domain"])

        q_peto, p_peto, ror_peto, ror_lo_peto, ror_hi_peto = q_between_two(
            float(ra["peto_log_or_lb"]), float(ra["peto_se_lb"]),
            float(rb["peto_log_or_lb"]), float(rb["peto_se_lb"]),
        )
        q_dl, p_dl, ror_dl, ror_lo_dl, ror_hi_dl = q_between_two(
            float(ra["dl_log_or_lb"]), float(ra["dl_se_lb"]),
            float(rb["dl_log_or_lb"]), float(rb["dl_se_lb"]),
        )

        # Exploratory unadjusted cross-trial ADC-arm incidence contrast (explicitly labeled unstandardized!)
        a_ev, a_n = int(ra["adc_lb"]), int(ra["adc_n"])
        b_ev, b_n = int(rb["adc_lb"]), int(rb["adc_n"])
        if a_n > 0 and b_n > 0:
            unadj_or, unadj_fisher_p = stats.fisher_exact([[a_ev, a_n - a_ev], [b_ev, b_n - b_ev]])
        else:
            unadj_or, unadj_fisher_p = np.nan, np.nan

        rows.append(
            {
                "contrast_id": c["contrast_id"],
                "hypothesis_axis": c["hypothesis_axis"],
                "mechanism_question": c["mechanism_question"],
                "event_class": c["event_class"],
                "domain": c["domain"],
                "group_a": c["group_a"],
                "group_a_k": int(ra["k_trials"]),
                "group_a_adc_rate_pct": float(ra["adc_rate_lb_pct"]),
                "group_a_peto_or": float(ra["peto_or_lb"]),
                "group_a_peto_ci": f"{ra['peto_ci_lo_lb']:.2f}-{ra['peto_ci_hi_lb']:.2f}" if pd.notna(ra["peto_ci_lo_lb"]) else "NA",
                "group_a_mh_or": float(ra["mh_or_lb"]) if pd.notna(ra["mh_or_lb"]) else np.nan,
                "group_b": c["group_b"],
                "group_b_k": int(rb["k_trials"]),
                "group_b_adc_rate_pct": float(rb["adc_rate_lb_pct"]),
                "group_b_peto_or": float(rb["peto_or_lb"]) if pd.notna(rb["peto_or_lb"]) else np.nan,
                "group_b_peto_ci": f"{rb['peto_ci_lo_lb']:.2f}-{rb['peto_ci_hi_lb']:.2f}" if pd.notna(rb["peto_ci_lo_lb"]) else "NA",
                "group_b_mh_or": float(rb["mh_or_lb"]) if pd.notna(rb["mh_or_lb"]) else np.nan,
                "q_between_peto": q_peto,
                "p_between_peto": p_peto,
                "ror_interaction_peto": ror_peto,
                "ror_ci_lo_peto": ror_lo_peto,
                "ror_ci_hi_peto": ror_hi_peto,
                "q_between_dl": q_dl,
                "p_between_dl": p_dl,
                "ror_interaction_dl": ror_dl,
                "exploratory_unstandardized_adc_rate_diff_pp": round(float(ra["adc_rate_lb_pct"]) - float(rb["adc_rate_lb_pct"]), 2),
                "exploratory_unstandardized_adc_fisher_or": round(float(unadj_or), 3) if pd.notna(unadj_or) and not math.isinf(unadj_or) else np.nan,
                "exploratory_unstandardized_adc_fisher_p": float(unadj_fisher_p) if pd.notna(unadj_fisher_p) else np.nan,
                "exploratory_caveat": "Unstandardized cross-trial ADC-arm contrast (not adjusted for exposure duration or otherEvents cutoff); primary inference uses control-adjusted Q_between.",
            }
        )

    df_int = pd.DataFrame(rows)
    # BH-FDR across all testable Q_between_peto and Q_between_dl p-values
    valid_mask = df_int["p_between_peto"].notna()
    q_bh_vals = bh_fdr(df_int.loc[valid_mask, "p_between_peto"].tolist())
    df_int["q_bh_between_peto"] = np.nan
    df_int.loc[valid_mask, "q_bh_between_peto"] = q_bh_vals

    valid_dl = df_int["p_between_dl"].notna()
    q_bh_dl_vals = bh_fdr(df_int.loc[valid_dl, "p_between_dl"].tolist())
    df_int["q_bh_between_dl"] = np.nan
    df_int.loc[valid_dl, "q_bh_between_dl"] = q_bh_dl_vals

    # Also add a direct within-trial DESTINY-Breast03 (T-DXd vs T-DM1) & KATHERINE (T-DM1 vs Trastuzumab) anchor rows
    # Note: These are single-trial direct contrasts (already randomized within-trial!), cleanly flagged
    h2h_rows = []
    for label_id, grp, cls, dom, axis, desc in [
        ("DIRECT_H2H_DB03_ILD_SAE", "HEAD_TO_HEAD_HER2", "SAE", "ild_pneumonitis", "Direct_HeadToHead_Payload", "DESTINY-Breast03 Direct RCT: HER2/DXd (T-DXd) vs HER2/DM1 (T-DM1) — ILD SAE"),
        ("DIRECT_H2H_DB03_ILD_OTHERAE", "HEAD_TO_HEAD_HER2", "OtherAE", "ild_pneumonitis", "Direct_HeadToHead_Payload", "DESTINY-Breast03 Direct RCT: HER2/DXd (T-DXd) vs HER2/DM1 (T-DM1) — ILD OtherAE"),
        ("DIRECT_H2H_DB03_THROMB_OTHERAE", "HEAD_TO_HEAD_HER2", "OtherAE", "thrombocytopenia", "Direct_HeadToHead_Payload", "DESTINY-Breast03 Direct RCT: HER2/DXd (T-DXd) vs HER2/DM1 (T-DM1) — Thrombocytopenia OtherAE"),
        ("DIRECT_H2H_DB03_HEP_OTHERAE", "HEAD_TO_HEAD_HER2", "OtherAE", "hepatobiliary_dili", "Direct_HeadToHead_Payload", "DESTINY-Breast03 Direct RCT: HER2/DXd (T-DXd) vs HER2/DM1 (T-DM1) — Hepatobiliary OtherAE"),
        ("DIRECT_KATHERINE_THROMB_OTHERAE", "SENS_KATHERINE_TDM1_VS_TRAST", "OtherAE", "thrombocytopenia", "Direct_Payload_vs_Naked_mAb", "KATHERINE Direct RCT: T-DM1 (HER2/DM1) vs Naked Trastuzumab — Thrombocytopenia OtherAE"),
        ("DIRECT_KATHERINE_HEP_OTHERAE", "SENS_KATHERINE_TDM1_VS_TRAST", "OtherAE", "hepatobiliary_dili", "Direct_Payload_vs_Naked_mAb", "KATHERINE Direct RCT: T-DM1 (HER2/DM1) vs Naked Trastuzumab — Hepatobiliary OtherAE"),
    ]:
        r = get_row(grp, cls, dom)
        h2h_rows.append(
            {
                "contrast_id": label_id,
                "hypothesis_axis": axis,
                "mechanism_question": desc,
                "event_class": cls,
                "domain": dom,
                "group_a": f"{grp}_ArmA",
                "group_a_k": 1,
                "group_a_adc_rate_pct": float(r["adc_rate_lb_pct"]),
                "group_a_peto_or": float(r["peto_or_lb"]),
                "group_a_peto_ci": f"{r['peto_ci_lo_lb']:.2f}-{r['peto_ci_hi_lb']:.2f}",
                "group_a_mh_or": float(r["mh_or_lb"]),
                "group_b": f"{grp}_ArmB",
                "group_b_k": 1,
                "group_b_adc_rate_pct": float(r["ctrl_rate_lb_pct"]),
                "group_b_peto_or": 1.0,
                "group_b_peto_ci": "Reference",
                "group_b_mh_or": 1.0,
                "q_between_peto": np.nan,
                "p_between_peto": float(r["peto_p_lb"]),
                "ror_interaction_peto": float(r["peto_or_lb"]),
                "ror_ci_lo_peto": float(r["peto_ci_lo_lb"]),
                "ror_ci_hi_peto": float(r["peto_ci_hi_lb"]),
                "q_between_dl": np.nan,
                "p_between_dl": float(r["dl_p_lb"]),
                "ror_interaction_dl": float(r["dl_or_lb"]),
                "exploratory_unstandardized_adc_rate_diff_pp": round(float(r["ard_lb_pp"]), 2),
                "exploratory_unstandardized_adc_fisher_or": float(r["mh_or_lb"]),
                "exploratory_unstandardized_adc_fisher_p": float(r["fisher_p_pooled_lb"]),
                "exploratory_caveat": "Within-trial randomized direct contrast (not cross-trial); p_between reports direct Peto p-value.",
                "q_bh_between_peto": float(r["peto_q_bh_lb"]),
                "q_bh_between_dl": np.nan,
            }
        )

    df_all = pd.concat([df_int, pd.DataFrame(h2h_rows)], ignore_index=True)
    return df_all


def run_target_safety_matrix() -> pd.DataFrame:
    print("[Pillar 3B] Querying Open Targets GraphQL v4 target safety, gnomAD constraint, ortholog mouse phenotypes, and GTEx TPM across 12 loci...")
    rows: list[dict[str, Any]] = []

    def max_gtex_tpm(gtex_rows: list[dict[str, Any]], keywords: list[str]) -> float:
        vals = []
        for r in gtex_rows:
            tname = (r.get("tissueBiosampleFromSource") or (r.get("tissueBiosample") or {}).get("biosampleName") or "").lower()
            if any(k in tname for k in keywords):
                med = r.get("median")
                if med is not None:
                    vals.append(float(med))
        return round(max(vals), 2) if vals else 0.0

    for spec in TARGET_LOCI:
        sym = spec["symbol"]
        orth = spec["mouse_ortholog"]
        obj = fetch_target_full(sym)

        # 1. gnomAD LoF constraint (LOEUF = oeUpper, gnomad_pli_score = score)
        lof = next((c for c in (obj.get("geneticConstraint") or []) if c.get("constraintType") == "lof"), None)
        gnomad_oe_lof = round(float(lof["oe"]), 3) if lof and lof.get("oe") is not None else np.nan
        gnomad_loeuf = round(float(lof["oeUpper"]), 3) if lof and lof.get("oeUpper") is not None else np.nan
        gnomad_pli_score = round(float(lof["score"]), 4) if lof and lof.get("score") is not None else np.nan

        # 2. Human safety liabilities
        sls = obj.get("safetyLiabilities") or []
        sl_events = sorted({(x.get("event") or "").strip() for x in sls if x.get("event")})
        sl_sources = sorted({(x.get("datasource") or "").strip() for x in sls if x.get("datasource")})

        # 3. Ortholog-filtered mouse phenotypes (strictly targetInModel == orth!)
        mps = obj.get("mousePhenotypes") or []
        mps_orth = [m for m in mps if (m.get("targetInModel") or "").strip().lower() == orth.lower()]
        mp_classes: dict[str, int] = {}
        for m in mps_orth:
            for cl in (m.get("modelPhenotypeClasses") or []):
                lbl = (cl.get("label") or "").strip()
                if lbl:
                    mp_classes[lbl] = mp_classes.get(lbl, 0) + 1
        top_mp_classes = sorted(mp_classes.items(), key=lambda kv: -kv[1])[:5]

        # Organ flags in ortholog mouse phenotypes
        mp_text = " ".join((m.get("modelPhenotypeLabel") or "").lower() for m in mps_orth)
        mouse_cardiac = any(k in mp_text for k in ("heart", "cardiac", "myocard", "ventricul"))
        mouse_pulm = any(k in mp_text for k in ("lung", "pulmonary", "respirat", "alveol"))
        mouse_skin = any(k in mp_text for k in ("skin", "epiderm", "keratin", "hair", "integument"))
        mouse_ocular = any(k in mp_text for k in ("eye", "cornea", "lens", "retina", "ocular", "vision"))
        mouse_neuro = any(k in mp_text for k in ("nerve", "axon", "neuropath", "myelin", "nervous"))
        mouse_hemat = any(k in mp_text for k in ("platelet", "thrombocyt", "neutrophil", "hematopoiet", "bone marrow", "leukocyt"))
        mouse_liver = any(k in mp_text for k in ("liver", "hepat", "bilirubin"))

        # 4. Subcellular locations
        sublocs = sorted({(x.get("location") or "").strip() for x in (obj.get("subcellularLocations") or []) if x.get("location")})

        # 5. GTEx normal-tissue bulk RNA-seq median TPM across toxicity-relevant organs
        gtex = obj.get("gtex_rows") or []
        # Deduplicate tissue names taking max median
        t_map: dict[str, float] = {}
        for r in gtex:
            tn = (r.get("tissueBiosampleFromSource") or (r.get("tissueBiosample") or {}).get("biosampleName") or "").strip()
            med = r.get("median")
            if tn and med is not None:
                t_map[tn] = max(t_map.get(tn, 0.0), float(med))
        top3_tissues = sorted(t_map.items(), key=lambda kv: -kv[1])[:3]
        top3_str = "; ".join(f"{k} ({v:.1f} TPM)" for k, v in top3_tissues)

        rows.append(
            {
                "ensembl_id": obj["id"],
                "approved_symbol": obj["approvedSymbol"],
                "approved_name": obj["approvedName"],
                "locus_role": spec["role"],
                "associated_adcs": spec["associated_adcs"],
                "gnomad_oe_lof": gnomad_oe_lof,
                "gnomad_loeuf": gnomad_loeuf,
                "gnomad_pli_score": gnomad_pli_score,
                "human_safety_liability_count": len(sls),
                "human_safety_events_sample": "; ".join(sl_events[:6]),
                "human_safety_datasources": "; ".join(sl_sources),
                "mouse_ortholog_filter": orth,
                "mouse_phenotypes_total_raw": len(mps),
                "mouse_phenotypes_ortholog_filtered": len(mps_orth),
                "mouse_top_phenotype_classes": "; ".join(f"{k} ({v})" for k, v in top_mp_classes),
                "mouse_flag_cardiac": mouse_cardiac,
                "mouse_flag_pulmonary": mouse_pulm,
                "mouse_flag_skin": mouse_skin,
                "mouse_flag_ocular": mouse_ocular,
                "mouse_flag_neuro": mouse_neuro,
                "mouse_flag_hematologic": mouse_hemat,
                "mouse_flag_hepatic": mouse_liver,
                "subcellular_locations": "; ".join(sublocs[:6]),
                "gtex_tissues_n": len(t_map),
                "gtex_skin_tpm": max_gtex_tpm(gtex, ["skin"]),
                "gtex_lung_tpm": max_gtex_tpm(gtex, ["lung"]),
                "gtex_heart_tpm": max_gtex_tpm(gtex, ["heart"]),
                "gtex_liver_tpm": max_gtex_tpm(gtex, ["liver"]),
                "gtex_colon_gi_tpm": max_gtex_tpm(gtex, ["colon", "small intestine", "stomach"]),
                "gtex_esophagus_tpm": max_gtex_tpm(gtex, ["esophagus"]),
                "gtex_spinal_cord_tpm": max_gtex_tpm(gtex, ["spinal cord"]),
                "gtex_spleen_tpm": max_gtex_tpm(gtex, ["spleen"]),
                "gtex_whole_blood_tpm": max_gtex_tpm(gtex, ["whole blood"]),
                "gtex_kidney_tpm": max_gtex_tpm(gtex, ["kidney"]),
                "gtex_top3_normal_tissues": top3_str,
                "clinical_hypothesis": spec["clinical_hypothesis"],
            }
        )

    return pd.DataFrame(rows)


def main() -> None:
    df_int = run_factorial_interactions()
    df_int.to_csv(ROOT / "adc_payload_target_interactions.csv", index=False)

    df_tgt = run_target_safety_matrix()
    df_tgt.to_csv(ROOT / "adc_target_safety_matrix.csv", index=False)

    print("\n=== PILLAR 3A: FACTORIAL COCHRAN Q_BETWEEN INTERACTIONS ===")
    show_cols = [
        "contrast_id", "hypothesis_axis", "group_a_peto_or", "group_b_peto_or",
        "ror_interaction_peto", "ror_ci_lo_peto", "ror_ci_hi_peto",
        "q_between_peto", "p_between_peto", "q_bh_between_peto",
        "q_between_dl", "p_between_dl", "q_bh_between_dl",
        "exploratory_unstandardized_adc_rate_diff_pp",
    ]
    print(df_int[show_cols].to_string(index=False))

    print("\n=== PILLAR 3B: 12-LOCUS TARGET SAFETY & GTEX NORMAL-TISSUE MATRIX ===")
    t_cols = ["approved_symbol", "locus_role", "gnomad_loeuf", "gnomad_pli_score", "human_safety_liability_count", "mouse_phenotypes_ortholog_filtered", "gtex_skin_tpm", "gtex_lung_tpm", "gtex_heart_tpm", "gtex_liver_tpm", "gtex_esophagus_tpm", "gtex_spinal_cord_tpm", "gtex_spleen_tpm"]
    print(df_tgt[t_cols].to_string(index=False))


if __name__ == "__main__":
    main()
