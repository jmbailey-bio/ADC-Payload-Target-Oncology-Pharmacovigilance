#!/usr/bin/env python3
"""Pillar 1: Live ClinicalTrials.gov API v2 Phase 3 ADC Safety Meta-Analysis.

Queries ClinicalTrials.gov API v2 across posted Phase 3 randomized controlled
trials spanning all 10 FDA-approved antibody-drug conjugates (3 payload families
x 8 antigen targets), partitioned into non-overlapping primary strata with zero
shared comparator arms:
  - Stratum A (Direct Same-Target Head-to-Head): DESTINY-Breast03 (T-DXd vs T-DM1)
  - Stratum B (Payload-Stratified vs Non-ADC Control):
      * TOP1_DXd (T-DXd + Dato-DXd; plus drug-specific substrata)
      * TOP1_SN38 (Sacituzumab govitecan)
      * AURISTATIN_MMAE (EV, TV, Polatuzumab, Brentuximab; plus EV monotherapy/add-on sensitivity)
      * AURISTATIN_MMAF (Belantamab mafodotin)
      * MAYTANSINOID_DM (T-DM1 + Mirvetuximab; plus DM1 and DM4 substrata)

Strictly separates seriousEvents (SAEs) and otherEvents (non-serious AEs),
records exact sponsor frequencyThreshold (%) for every trial, computes exact
[LB, UB] unique-patient overlap bounds (capped at arm N), and co-reports
Yusuf-Peto OR (primary), Mantel-Haenszel OR (Robins-Breslow-Greenland SE),
and DerSimonian-Laird random-effects OR with Cochran Q, I^2, and within-stratum
Benjamini-Hochberg FDR q-values.

Outputs:
  - ctgov_adc_trial_metadata.csv
  - ctgov_adc_events.csv
  - ctgov_adc_meta_summary.csv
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
CACHE_DIR = ROOT / ".cache" / "ctgov"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

CTGOV_BASE = "https://clinicaltrials.gov/api/v2/studies/"

# ---------------------------------------------------------------------------
# Curated Non-Overlapping Phase 3 RCT Roster Spanning All 10 FDA-Approved ADCs
# Verified live against ClinicalTrials.gov API v2 (ZERO shared comparator arms).
# Note: POLARIX (NCT03274492), DESTINY-Gastric04 (NCT04704934), and
# DESTINY-Breast05 (NCT04622319) have hasResults=False on CT.gov as of 2026-12-07
# and are audited transparently in ctgov_adc_trial_metadata.csv as excluded/no_results.
# ---------------------------------------------------------------------------
TRIAL_SPEC: list[dict[str, Any]] = [
    # --- STRATUM A: Direct Same-Target Head-to-Head ADC RCT (HER2: DXd vs DM1) ---
    {
        "nct_id": "NCT03529110",
        "trial_name": "DESTINY-Breast03",
        "adc_drug": "Trastuzumab deruxtecan",
        "adc_short": "T-DXd",
        "comparator_adc": "T-DM1",
        "target": "HER2 (ERBB2)",
        "payload_family": "TOP1_DXd_vs_DM1",
        "payload_class": "Head-to-Head (DXd vs DM1)",
        "stratum": "HEAD_TO_HEAD_HER2",
        "tumor_type": "HER2+ mBC",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Active ADC (T-DM1)",
        "combo_confounder": "None (monotherapy vs monotherapy)",
    },
    # --- STRATUM B1: TOP1 Inhibitor - Deruxtecan (DXd) ---
    {
        "nct_id": "NCT03523585",
        "trial_name": "DESTINY-Breast02",
        "adc_drug": "Trastuzumab deruxtecan",
        "adc_short": "T-DXd",
        "comparator_adc": "",
        "target": "HER2 (ERBB2)",
        "payload_family": "TOP1_DXd",
        "payload_class": "TOP1-DXd",
        "stratum": "TOP1_DXd",
        "tumor_type": "HER2+ mBC",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001", "EG002"],  # Disjoint TPC strata: Trast+Cape + Lapat+Cape
        "comparator_type": "Physician-choice HER2+Capecitabine",
        "combo_confounder": "Capecitabine HFS/diarrhea in control",
    },
    {
        "nct_id": "NCT03734029",
        "trial_name": "DESTINY-Breast04",
        "adc_drug": "Trastuzumab deruxtecan",
        "adc_short": "T-DXd",
        "comparator_adc": "",
        "target": "HER2 (ERBB2)",
        "payload_family": "TOP1_DXd",
        "payload_class": "TOP1-DXd",
        "stratum": "TOP1_DXd",
        "tumor_type": "HER2-low mBC",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Physician-choice Chemotherapy",
        "combo_confounder": "Taxane/eribulin neuropathy in control",
    },
    {
        "nct_id": "NCT04494425",
        "trial_name": "DESTINY-Breast06",
        "adc_drug": "Trastuzumab deruxtecan",
        "adc_short": "T-DXd",
        "comparator_adc": "",
        "target": "HER2 (ERBB2)",
        "payload_family": "TOP1_DXd",
        "payload_class": "TOP1-DXd",
        "stratum": "TOP1_DXd",
        "tumor_type": "HR+/HER2-low mBC",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Physician-choice Chemotherapy",
        "combo_confounder": "Taxane/capecitabine in control",
    },
    {
        "nct_id": "NCT05113251",
        "trial_name": "DESTINY-Breast11",
        "adc_drug": "Trastuzumab deruxtecan",
        "adc_short": "T-DXd",
        "comparator_adc": "",
        "target": "HER2 (ERBB2)",
        "payload_family": "TOP1_DXd",
        "payload_class": "TOP1-DXd",
        "stratum": "TOP1_DXd",
        "tumor_type": "HER2+ eBC (Neoadjuvant)",
        "adc_arm_ids": ["EG000"],  # T-DXd monotherapy arm (excludes sequential T-DXd-THP EG001)
        "ctrl_arm_ids": ["EG002"],  # ddAC-THP control
        "comparator_type": "ddAC-THP Anthracycline/Taxane/HER2",
        "combo_confounder": "Anthracycline cardiotoxicity & neutropenia in control",
    },
    {
        "nct_id": "NCT04656652",
        "trial_name": "TROPION-Lung01",
        "adc_drug": "Datopotamab deruxtecan",
        "adc_short": "Dato-DXd",
        "comparator_adc": "",
        "target": "TROP2 (TACSTD2)",
        "payload_family": "TOP1_DXd",
        "payload_class": "TOP1-DXd",
        "stratum": "TOP1_DXd",
        "tumor_type": "NSCLC",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Docetaxel",
        "combo_confounder": "Docetaxel neutropenia/neuropathy in control",
    },
    {
        "nct_id": "NCT05104866",
        "trial_name": "TROPION-Breast01",
        "adc_drug": "Datopotamab deruxtecan",
        "adc_short": "Dato-DXd",
        "comparator_adc": "",
        "target": "TROP2 (TACSTD2)",
        "payload_family": "TOP1_DXd",
        "payload_class": "TOP1-DXd",
        "stratum": "TOP1_DXd",
        "tumor_type": "HR+/HER2- mBC",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Investigator-choice Chemotherapy",
        "combo_confounder": "Chemo myelosuppression in control",
    },
    # --- STRATUM B2: TOP1 Inhibitor - SN-38 (Sacituzumab govitecan) ---
    {
        "nct_id": "NCT02574455",
        "trial_name": "ASCENT",
        "adc_drug": "Sacituzumab govitecan",
        "adc_short": "SG",
        "comparator_adc": "",
        "target": "TROP2 (TACSTD2)",
        "payload_family": "TOP1_SN38",
        "payload_class": "TOP1-SN-38",
        "stratum": "TOP1_SN38",
        "tumor_type": "mTNBC",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Physician-choice Chemotherapy",
        "combo_confounder": "Chemo comparator",
    },
    {
        "nct_id": "NCT03901339",
        "trial_name": "TROPiCS-02",
        "adc_drug": "Sacituzumab govitecan",
        "adc_short": "SG",
        "comparator_adc": "",
        "target": "TROP2 (TACSTD2)",
        "payload_family": "TOP1_SN38",
        "payload_class": "TOP1-SN-38",
        "stratum": "TOP1_SN38",
        "tumor_type": "HR+/HER2- mBC",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Physician-choice Chemotherapy",
        "combo_confounder": "Chemo comparator",
    },
    {
        "nct_id": "NCT04527991",
        "trial_name": "TROPiCS-04",
        "adc_drug": "Sacituzumab govitecan",
        "adc_short": "SG",
        "comparator_adc": "",
        "target": "TROP2 (TACSTD2)",
        "payload_family": "TOP1_SN38",
        "payload_class": "TOP1-SN-38",
        "stratum": "TOP1_SN38",
        "tumor_type": "mUC",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Physician-choice Chemotherapy",
        "combo_confounder": "Taxane/vinflunine neuropathy in control",
    },
    {
        "nct_id": "NCT05089734",
        "trial_name": "EVOKE-01",
        "adc_drug": "Sacituzumab govitecan",
        "adc_short": "SG",
        "comparator_adc": "",
        "target": "TROP2 (TACSTD2)",
        "payload_family": "TOP1_SN38",
        "payload_class": "TOP1-SN-38",
        "stratum": "TOP1_SN38",
        "tumor_type": "NSCLC",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Docetaxel",
        "combo_confounder": "Docetaxel myelosuppression in control",
    },
    # --- STRATUM B3: Auristatin - MMAE (EV, TV, Polatuzumab, Brentuximab) ---
    {
        "nct_id": "NCT03474107",
        "trial_name": "EV-301",
        "adc_drug": "Enfortumab vedotin",
        "adc_short": "EV",
        "comparator_adc": "",
        "target": "Nectin-4 (NECTIN4)",
        "payload_family": "AURISTATIN_MMAE",
        "payload_class": "Auristatin-MMAE",
        "stratum": "AURISTATIN_MMAE",
        "tumor_type": "mUC",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Chemotherapy (Taxane/Vinflunine)",
        "combo_confounder": "None (monotherapy vs chemo)",
    },
    {
        "nct_id": "NCT03924895",
        "trial_name": "KEYNOTE-905",
        "adc_drug": "Enfortumab vedotin",
        "adc_short": "EV",
        "comparator_adc": "",
        "target": "Nectin-4 (NECTIN4)",
        "payload_family": "AURISTATIN_MMAE",
        "payload_class": "Auristatin-MMAE",
        "stratum": "AURISTATIN_MMAE",
        "tumor_type": "MIBC (Perioperative)",
        "adc_arm_ids": ["EG002"],  # Arm C: EV + Pembro + Surgery
        "ctrl_arm_ids": ["EG000"],  # Arm A: Pembro + Surgery (matched ICI backbone!)
        "comparator_type": "Pembrolizumab + Surgery (Exploratory Matched-ICI Arm A)",
        "combo_confounder": "Exploratory non-registered Arm C (N=167) vs Arm A (N=163) matched-ICI pairing omitting Arm B surgery alone (N=242; possible staggered enrollment); Arm C vs B sensitivity audited",
    },
    {
        "nct_id": "NCT04223856",
        "trial_name": "EV-302",
        "adc_drug": "Enfortumab vedotin",
        "adc_short": "EV",
        "comparator_adc": "",
        "target": "Nectin-4 (NECTIN4)",
        "payload_family": "AURISTATIN_MMAE",
        "payload_class": "Auristatin-MMAE",
        "stratum": "AURISTATIN_MMAE",
        "tumor_type": "1L mUC",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Platinum Chemotherapy",
        "combo_confounder": "Unmatched Pembrolizumab co-administration in EV arm",
    },
    {
        "nct_id": "NCT04700124",
        "trial_name": "KEYNOTE-B15",
        "adc_drug": "Enfortumab vedotin",
        "adc_short": "EV",
        "comparator_adc": "",
        "target": "Nectin-4 (NECTIN4)",
        "payload_family": "AURISTATIN_MMAE",
        "payload_class": "Auristatin-MMAE",
        "stratum": "AURISTATIN_MMAE",
        "tumor_type": "MIBC (Perioperative)",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Gemcitabine + Cisplatin + Surgery",
        "combo_confounder": "Unmatched Pembrolizumab co-administration in EV arm",
    },
    {
        "nct_id": "NCT04697628",
        "trial_name": "innovaTV 301",
        "adc_drug": "Tisotumab vedotin",
        "adc_short": "TV",
        "comparator_adc": "",
        "target": "Tissue Factor (F3)",
        "payload_family": "AURISTATIN_MMAE",
        "payload_class": "Auristatin-MMAE",
        "stratum": "AURISTATIN_MMAE",
        "tumor_type": "r/m Cervical Cancer",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Investigator-choice Chemotherapy",
        "combo_confounder": "None (monotherapy vs chemo)",
    },
    {
        "nct_id": "NCT04182204",
        "trial_name": "POLARGO",
        "adc_drug": "Polatuzumab vedotin",
        "adc_short": "Pola",
        "comparator_adc": "",
        "target": "CD79b (CD79B)",
        "payload_family": "AURISTATIN_MMAE",
        "payload_class": "Auristatin-MMAE",
        "stratum": "AURISTATIN_MMAE",
        "tumor_type": "R/R DLBCL",
        "adc_arm_ids": ["EG002"],  # Stage 2 randomized Pola-R-GemOx
        "ctrl_arm_ids": ["EG001"],  # Stage 2 randomized R-GemOx
        "comparator_type": "R-GemOx (Matched Backbone)",
        "combo_confounder": "Oxaliplatin in both arms (matched add-on isolates Pola)",
    },
    {
        "nct_id": "NCT04236141",
        "trial_name": "Pola-BR Ph3",
        "adc_drug": "Polatuzumab vedotin",
        "adc_short": "Pola",
        "comparator_adc": "",
        "target": "CD79b (CD79B)",
        "payload_family": "AURISTATIN_MMAE",
        "payload_class": "Auristatin-MMAE",
        "stratum": "AURISTATIN_MMAE",
        "tumor_type": "R/R DLBCL (Regional China Bridging)",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Placebo + BR (Matched Backbone)",
        "combo_confounder": "Regional China bridging Ph3 (N=41: 27 vs 14); matched BR in both arms isolates Pola",
    },
    {
        "nct_id": "NCT01712490",
        "trial_name": "ECHELON-1",
        "adc_drug": "Brentuximab vedotin",
        "adc_short": "BV",
        "comparator_adc": "",
        "target": "CD30 (TNFRSF8)",
        "payload_family": "AURISTATIN_MMAE",
        "payload_class": "Auristatin-MMAE",
        "stratum": "AURISTATIN_MMAE",
        "tumor_type": "cHL (1L)",
        "adc_arm_ids": ["EG000"],  # A+AVD
        "ctrl_arm_ids": ["EG001"],  # ABVD
        "comparator_type": "ABVD (Bleomycin in control)",
        "combo_confounder": "Bleomycin pulmonary toxicity in ABVD control",
    },
    {
        "nct_id": "NCT01777152",
        "trial_name": "ECHELON-2",
        "adc_drug": "Brentuximab vedotin",
        "adc_short": "BV",
        "comparator_adc": "",
        "target": "CD30 (TNFRSF8)",
        "payload_family": "AURISTATIN_MMAE",
        "payload_class": "Auristatin-MMAE",
        "stratum": "AURISTATIN_MMAE",
        "tumor_type": "CD30+ PTCL",
        "adc_arm_ids": ["EG000"],  # A+CHP
        "ctrl_arm_ids": ["EG001"],  # CHOP
        "comparator_type": "CHOP (Vincristine in control)",
        "combo_confounder": "Vincristine neuropathy in CHOP control",
    },
    {
        "nct_id": "NCT01578499",
        "trial_name": "ALCANZA",
        "adc_drug": "Brentuximab vedotin",
        "adc_short": "BV",
        "comparator_adc": "",
        "target": "CD30 (TNFRSF8)",
        "payload_family": "AURISTATIN_MMAE",
        "payload_class": "Auristatin-MMAE",
        "stratum": "AURISTATIN_MMAE",
        "tumor_type": "CD30+ CTCL",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Methotrexate or Bexarotene",
        "combo_confounder": "None (monotherapy vs non-neurotoxic SOC)",
    },
    {
        "nct_id": "NCT01100502",
        "trial_name": "AETHERA",
        "adc_drug": "Brentuximab vedotin",
        "adc_short": "BV",
        "comparator_adc": "",
        "target": "CD30 (TNFRSF8)",
        "payload_family": "AURISTATIN_MMAE",
        "payload_class": "Auristatin-MMAE",
        "stratum": "AURISTATIN_MMAE",
        "tumor_type": "Post-ASCT cHL",
        "adc_arm_ids": ["EG001"],  # BV
        "ctrl_arm_ids": ["EG000"],  # Placebo
        "comparator_type": "Placebo",
        "combo_confounder": "None (pure placebo-controlled MMAE)",
    },
    {
        "nct_id": "NCT04404283",
        "trial_name": "ECHELON-3",
        "adc_drug": "Brentuximab vedotin",
        "adc_short": "BV",
        "comparator_adc": "",
        "target": "CD30 (TNFRSF8)",
        "payload_family": "AURISTATIN_MMAE",
        "payload_class": "Auristatin-MMAE",
        "stratum": "AURISTATIN_MMAE",
        "tumor_type": "R/R DLBCL",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Placebo + Lenalidomide + Rituximab",
        "combo_confounder": "Matched R2 in both arms (isolates BV)",
    },
    # --- STRATUM B4: Auristatin - MMAF (Belantamab mafodotin) ---
    {
        "nct_id": "NCT04162210",
        "trial_name": "DREAMM-3",
        "adc_drug": "Belantamab mafodotin",
        "adc_short": "Belamaf",
        "comparator_adc": "",
        "target": "BCMA (TNFRSF17)",
        "payload_family": "AURISTATIN_MMAF",
        "payload_class": "Auristatin-MMAF",
        "stratum": "AURISTATIN_MMAF",
        "tumor_type": "R/R Multiple Myeloma",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Pomalidomide + Dexamethasone",
        "combo_confounder": "Pomalidomide neutropenia in control",
    },
    {
        "nct_id": "NCT04246047",
        "trial_name": "DREAMM-7",
        "adc_drug": "Belantamab mafodotin",
        "adc_short": "Belamaf",
        "comparator_adc": "",
        "target": "BCMA (TNFRSF17)",
        "payload_family": "AURISTATIN_MMAF",
        "payload_class": "Auristatin-MMAF",
        "stratum": "AURISTATIN_MMAF",
        "tumor_type": "R/R Multiple Myeloma",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Daratumumab + Bortezomib + Dex",
        "combo_confounder": "Matched Bortezomib+Dex in both arms",
    },
    {
        "nct_id": "NCT04484623",
        "trial_name": "DREAMM-8",
        "adc_drug": "Belantamab mafodotin",
        "adc_short": "Belamaf",
        "comparator_adc": "",
        "target": "BCMA (TNFRSF17)",
        "payload_family": "AURISTATIN_MMAF",
        "payload_class": "Auristatin-MMAF",
        "stratum": "AURISTATIN_MMAF",
        "tumor_type": "R/R Multiple Myeloma",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Bortezomib + Pomalidomide + Dex",
        "combo_confounder": "Bortezomib neuropathy in control",
    },
    # --- STRATUM B5: Maytansinoids - DM1 (T-DM1) & DM4 (Mirvetuximab) ---
    {
        "nct_id": "NCT00829166",
        "trial_name": "EMILIA",
        "adc_drug": "Trastuzumab emtansine",
        "adc_short": "T-DM1",
        "comparator_adc": "",
        "target": "HER2 (ERBB2)",
        "payload_family": "MAYTANSINOID_DM1",
        "payload_class": "Maytansinoid-DM1/DM4",
        "stratum": "MAYTANSINOID_DM",
        "tumor_type": "HER2+ mBC",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],  # Excludes post-crossover EG002
        "comparator_type": "Lapatinib + Capecitabine",
        "combo_confounder": "Lapatinib/capecitabine diarrhea & rash in control",
    },
    {
        "nct_id": "NCT01419197",
        "trial_name": "TH3RESA",
        "adc_drug": "Trastuzumab emtansine",
        "adc_short": "T-DM1",
        "comparator_adc": "",
        "target": "HER2 (ERBB2)",
        "payload_family": "MAYTANSINOID_DM1",
        "payload_class": "Maytansinoid-DM1/DM4",
        "stratum": "MAYTANSINOID_DM",
        "tumor_type": "HER2+ mBC",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],  # Excludes post-switch EG002
        "comparator_type": "Treatment of Physician's Choice",
        "combo_confounder": "Chemo comparator",
    },
    {
        "nct_id": "NCT01772472",
        "trial_name": "KATHERINE",
        "adc_drug": "Trastuzumab emtansine",
        "adc_short": "T-DM1",
        "comparator_adc": "",
        "target": "HER2 (ERBB2)",
        "payload_family": "MAYTANSINOID_DM1",
        "payload_class": "Maytansinoid-DM1/DM4",
        "stratum": "MAYTANSINOID_DM",
        "tumor_type": "HER2+ eBC (Adjuvant)",
        "adc_arm_ids": ["EG001"],  # T-DM1
        "ctrl_arm_ids": ["EG000"],  # Naked Trastuzumab!
        "comparator_type": "Naked Trastuzumab (Matched HER2 mAb)",
        "combo_confounder": "None (pure DM1 payload isolation vs naked HER2 mAb)",
    },
    {
        "nct_id": "NCT01120184",
        "trial_name": "MARIANNE",
        "adc_drug": "Trastuzumab emtansine",
        "adc_short": "T-DM1",
        "comparator_adc": "",
        "target": "HER2 (ERBB2)",
        "payload_family": "MAYTANSINOID_DM1",
        "payload_class": "Maytansinoid-DM1/DM4",
        "stratum": "MAYTANSINOID_DM",
        "tumor_type": "HER2+ mBC (1L)",
        "adc_arm_ids": ["EG001"],  # T-DM1 + Placebo (excludes Pertuzumab EG002)
        "ctrl_arm_ids": ["EG000"],  # Trastuzumab + Taxane
        "comparator_type": "Trastuzumab + Taxane",
        "combo_confounder": "Taxane neuropathy & neutropenia in control",
    },
    {
        "nct_id": "NCT04209855",
        "trial_name": "MIRASOL",
        "adc_drug": "Mirvetuximab soravtansine",
        "adc_short": "Mirv",
        "comparator_adc": "",
        "target": "FR-alpha (FOLR1)",
        "payload_family": "MAYTANSINOID_DM4",
        "payload_class": "Maytansinoid-DM1/DM4",
        "stratum": "MAYTANSINOID_DM",
        "tumor_type": "FR-alpha+ PROC",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Investigator-choice Chemotherapy",
        "combo_confounder": "Paclitaxel neuropathy/neutropenia in control",
    },
    {
        "nct_id": "NCT02631876",
        "trial_name": "FORWARD I",
        "adc_drug": "Mirvetuximab soravtansine",
        "adc_short": "Mirv",
        "comparator_adc": "",
        "target": "FR-alpha (FOLR1)",
        "payload_family": "MAYTANSINOID_DM4",
        "payload_class": "Maytansinoid-DM1/DM4",
        "stratum": "MAYTANSINOID_DM",
        "tumor_type": "FR-alpha+ PROC",
        "adc_arm_ids": ["EG000"],
        "ctrl_arm_ids": ["EG001"],
        "comparator_type": "Investigator-choice Chemotherapy",
        "combo_confounder": "0% otherEvents threshold; chemo comparator",
    },
]

# Unposted Phase 3 trials audited live for full transparency
UNPOSTED_AUDIT_NCTS = [
    ("NCT03274492", "POLARIX", "Polatuzumab vedotin"),
    ("NCT04704934", "DESTINY-Gastric04", "Trastuzumab deruxtecan"),
    ("NCT04622319", "DESTINY-Breast05", "Trastuzumab deruxtecan"),
]

# ---------------------------------------------------------------------------
# Exact Audited MedDRA Preferred-Term Allowlists (Lowercased)
# Audited against all 1,559 unique raw (1,312 lowercased) SAE terms and
# 697 unique raw (592 lowercased) OtherAE terms across the 32 Phase 3 RCTs.
# Nonspecific terms ('lung disorder', 'lung opacity', 'pulmonary toxicity')
# are intentionally excluded from ILD/pneumonitis baskets to avoid false positives.
# ---------------------------------------------------------------------------
BASKETS: dict[str, set[str]] = {
    # 1. ILD / Pneumonitis (primary + strict excluding radiation/infiltration)
    "ild_pneumonitis": {
        "interstitial lung disease",
        "pneumonitis",
        "interstitial lung abnormality",
        "pulmonary fibrosis",
        "organising pneumonia",
        "organizing pneumonia",
        "alveolitis allergic",
        "immune-mediated lung disease",
        "idiopathic pneumonia syndrome",
        "lung infiltration",
        "radiation pneumonitis",
    },
    "ild_pneumonitis_strict": {
        "interstitial lung disease",
        "pneumonitis",
        "interstitial lung abnormality",
        "pulmonary fibrosis",
        "organising pneumonia",
        "organizing pneumonia",
        "alveolitis allergic",
        "immune-mediated lung disease",
        "idiopathic pneumonia syndrome",
    },
    # 2. Severe Cutaneous Reactions (SCAR strict + broad dermatologic excluding capecitabine PPE)
    "severe_cutaneous_scar": {
        "stevens-johnson syndrome",
        "toxic epidermal necrolysis",
        "drug reaction with eosinophilia and systemic symptoms",
        "erythema multiforme",
        "dermatitis bullous",
        "dermatitis exfoliative",
        "dermatitis exfoliative generalised",
        "toxic skin eruption",
        "skin erosion",
        "skin exfoliation",
        "blister",
    },
    "cutaneous_dermatologic": {
        "stevens-johnson syndrome",
        "toxic epidermal necrolysis",
        "drug reaction with eosinophilia and systemic symptoms",
        "erythema multiforme",
        "dermatitis bullous",
        "dermatitis exfoliative",
        "dermatitis exfoliative generalised",
        "toxic skin eruption",
        "skin erosion",
        "skin exfoliation",
        "blister",
        "rash",
        "rash maculo-papular",
        "rash erythematous",
        "rash generalised",
        "rash macular",
        "rash morbilliform",
        "rash papular",
        "rash pustular",
        "rash vesicular",
        "dermatitis",
        "dermatitis acneiform",
        "dermatitis allergic",
        "immune-mediated dermatitis",
        "pruritus",
        "pruritus generalised",
        "dry skin",
        "skin toxicity",
        "skin reaction",
        "skin fissures",
        "skin irritation",
        "pain of skin",
        "skin ulcer",
    },
    # 3. Ocular / Corneal Keratopathy & Keratitis (strict corneal + broad ocular surface/vision)
    "ocular_corneal_strict": {
        "keratopathy",
        "keratitis",
        "punctate keratitis",
        "ulcerative keratitis",
        "corneal epithelial microcysts",
        "corneal deposits",
        "corneal opacity",
        "corneal oedema",
        "corneal cyst",
        "corneal abrasion",
        "acquired corneal dystrophy",
        "ocular toxicity",
    },
    "ocular_broad": {
        "keratopathy",
        "keratitis",
        "punctate keratitis",
        "ulcerative keratitis",
        "corneal epithelial microcysts",
        "corneal deposits",
        "corneal opacity",
        "corneal oedema",
        "corneal cyst",
        "corneal abrasion",
        "acquired corneal dystrophy",
        "ocular toxicity",
        "vision blurred",
        "visual acuity reduced",
        "visual impairment",
        "dry eye",
        "photophobia",
        "conjunctivitis",
        "noninfective conjunctivitis",
        "conjunctival hyperaemia",
        "conjunctival irritation",
        "conjunctival haemorrhage",
        "blepharitis",
        "eye pain",
        "eye irritation",
        "eye swelling",
        "eye pruritus",
        "eye inflammation",
        "eye disorder",
        "ocular discomfort",
        "ocular hyperaemia",
        "lacrimation increased",
        "lacrimation decreased",
        "foreign body sensation in eyes",
        "abnormal sensation in eye",
        "cataract",
        "cataract nuclear",
        "eyelid oedema",
        "eyelid pain",
        "diplopia",
        "halo vision",
        "visual field defect",
        "uveitis",
        "meibomian gland dysfunction",
        "meibomianitis",
        "xerophthalmia",
        "asthenopia",
        "vitreous floaters",
    },
    # 4. Peripheral Neuropathy (primary + strict neuropathy PTs)
    "peripheral_neuropathy": {
        "neuropathy peripheral",
        "peripheral sensory neuropathy",
        "peripheral motor neuropathy",
        "peripheral sensorimotor neuropathy",
        "polyneuropathy",
        "paraesthesia",
        "hypoaesthesia",
        "dysaesthesia",
        "neuralgia",
        "autonomic neuropathy",
        "multifocal motor neuropathy",
        "chronic inflammatory demyelinating polyradiculoneuropathy",
        "guillain-barre syndrome",
        "immune-mediated neuropathy",
    },
    "peripheral_neuropathy_strict": {
        "neuropathy peripheral",
        "peripheral sensory neuropathy",
        "peripheral motor neuropathy",
        "peripheral sensorimotor neuropathy",
        "polyneuropathy",
    },
    # 5. Neutropenia / Febrile Neutropenia & Severe Diarrhea (split + composite)
    "neutropenia_fn": {
        "neutropenia",
        "febrile neutropenia",
        "neutrophil count decreased",
        "neutropenic sepsis",
        "neutropenic colitis",
        "neutropenic infection",
        "agranulocytosis",
    },
    "diarrhea_colitis": {
        "diarrhoea",
        "colitis",
        "enterocolitis",
        "immune-mediated enterocolitis",
        "autoimmune colitis",
        "colitis ischaemic",
        "colitis ulcerative",
        "enterocolitis haemorrhagic",
    },
    "neutropenia_diarrhea": {
        "neutropenia",
        "febrile neutropenia",
        "neutrophil count decreased",
        "neutropenic sepsis",
        "neutropenic colitis",
        "neutropenic infection",
        "agranulocytosis",
        "diarrhoea",
        "colitis",
        "enterocolitis",
        "immune-mediated enterocolitis",
        "autoimmune colitis",
        "colitis ischaemic",
        "colitis ulcerative",
        "enterocolitis haemorrhagic",
    },
    # 6. Hepatobiliary / DILI & Thrombocytopenia (split + composite)
    "hepatobiliary_dili": {
        "alanine aminotransferase increased",
        "alanine aminotranseferase increased",  # MARIANNE CT.gov sponsor spelling variant
        "aspartate aminotransferase increased",
        "transaminases increased",
        "hepatic enzyme increased",
        "hypertransaminasaemia",
        "blood bilirubin increased",
        "bilirubin conjugated increased",
        "hyperbilirubinaemia",
        "jaundice",
        "jaundice cholestatic",
        "drug-induced liver injury",
        "hepatotoxicity",
        "hepatocellular injury",
        "hepatic cytolysis",
        "hepatic failure",
        "acute hepatic failure",
        "hepatic encephalopathy",
        "hepatic function abnormal",
        "liver injury",
        "liver disorder",
        "liver function test increased",
        "hepatitis",
        "hepatitis acute",
        "hepatitis toxic",
        "autoimmune hepatitis",
        "immune-mediated hepatitis",
        "cholestasis",
        "nodular regenerative hyperplasia",
        "portal hypertension",
        "venoocclusive liver disease",
        "hepatic fibrosis",
        "hepatic cirrhosis",
    },
    "thrombocytopenia": {
        "thrombocytopenia",
        "platelet count decreased",
        "immune thrombocytopenia",
    },
    "hepatobiliary_thrombocytopenia": {
        "alanine aminotransferase increased",
        "alanine aminotranseferase increased",  # MARIANNE CT.gov sponsor spelling variant
        "aspartate aminotransferase increased",
        "transaminases increased",
        "hepatic enzyme increased",
        "hypertransaminasaemia",
        "blood bilirubin increased",
        "bilirubin conjugated increased",
        "hyperbilirubinaemia",
        "jaundice",
        "jaundice cholestatic",
        "drug-induced liver injury",
        "hepatotoxicity",
        "hepatocellular injury",
        "hepatic cytolysis",
        "hepatic failure",
        "acute hepatic failure",
        "hepatic encephalopathy",
        "hepatic function abnormal",
        "liver injury",
        "liver disorder",
        "liver function test increased",
        "hepatitis",
        "hepatitis acute",
        "hepatitis toxic",
        "autoimmune hepatitis",
        "immune-mediated hepatitis",
        "cholestasis",
        "nodular regenerative hyperplasia",
        "portal hypertension",
        "venoocclusive liver disease",
        "hepatic fibrosis",
        "hepatic cirrhosis",
        "thrombocytopenia",
        "platelet count decreased",
        "immune thrombocytopenia",
    },
    # 7. Cardiotoxicity / LVEF / Heart Failure
    "cardiotoxicity_lvef": {
        "ejection fraction decreased",
        "cardiac failure",
        "cardiac failure congestive",
        "cardiac failure acute",
        "cardiac failure chronic",
        "acute left ventricular failure",
        "cardiomyopathy",
        "toxic cardiomyopathy",
        "stress cardiomyopathy",
        "myocarditis",
        "immune-mediated myocarditis",
    },
    # 8. Hyperglycemia / DKA & Spontaneous/Mucosal Hemorrhage (split + composite)
    "hyperglycemia_dka": {
        "hyperglycaemia",
        "blood glucose increased",
        "diabetic ketoacidosis",
        "diabetic hyperglycaemic coma",
        "hyperglycaemic hyperosmolar nonketotic syndrome",
        "diabetes mellitus",
        "type 1 diabetes mellitus",
        "type 2 diabetes mellitus",
        "fulminant type 1 diabetes mellitus",
    },
    "hemorrhage": {
        "epistaxis",
        "haematuria",
        "vaginal haemorrhage",
        "uterine haemorrhage",
        "gastrointestinal haemorrhage",
        "upper gastrointestinal haemorrhage",
        "lower gastrointestinal haemorrhage",
        "rectal haemorrhage",
        "haemorrhoidal haemorrhage",
        "gastric haemorrhage",
        "gastric ulcer haemorrhage",
        "duodenal ulcer haemorrhage",
        "intestinal haemorrhage",
        "large intestinal ulcer haemorrhage",
        "small intestinal haemorrhage",
        "peptic ulcer haemorrhage",
        "oesophageal varices haemorrhage",
        "haemorrhage",
        "spontaneous haemorrhage",
        "arterial haemorrhage",
        "pulmonary haemorrhage",
        "haemorrhage intracranial",
        "haemorrhage intrac",
        "cerebral haemorrhage",
        "subarachnoid haemorrhage",
        "subdural haemorrhage",
        "haemorrhagic stroke",
        "shock haemorrhagic",
        "cystitis haemorrhagic",
        "gingival bleeding",
        "mouth haemorrhage",
        "heavy menstrual bleeding",
        "intermenstrual bleeding",
        "urethral haemorrhage",
        "penile haemorrhage",
        "skin haemorrhage",
        "muscle haemorrhage",
        "laryngeal haemorrhage",
        "tumour haemorrhage",
        "intracranial tumour haemorrhage",
        "haemorrhagic ascites",
        "conjunctival haemorrhage",
    },
    "hyperglycemia_hemorrhage": {
        "hyperglycaemia",
        "blood glucose increased",
        "diabetic ketoacidosis",
        "diabetic hyperglycaemic coma",
        "hyperglycaemic hyperosmolar nonketotic syndrome",
        "diabetes mellitus",
        "type 1 diabetes mellitus",
        "type 2 diabetes mellitus",
        "fulminant type 1 diabetes mellitus",
        "epistaxis",
        "haematuria",
        "vaginal haemorrhage",
        "uterine haemorrhage",
        "gastrointestinal haemorrhage",
        "upper gastrointestinal haemorrhage",
        "lower gastrointestinal haemorrhage",
        "rectal haemorrhage",
        "haemorrhoidal haemorrhage",
        "gastric haemorrhage",
        "gastric ulcer haemorrhage",
        "duodenal ulcer haemorrhage",
        "intestinal haemorrhage",
        "large intestinal ulcer haemorrhage",
        "small intestinal haemorrhage",
        "peptic ulcer haemorrhage",
        "oesophageal varices haemorrhage",
        "haemorrhage",
        "spontaneous haemorrhage",
        "arterial haemorrhage",
        "pulmonary haemorrhage",
        "haemorrhage intracranial",
        "haemorrhage intrac",
        "cerebral haemorrhage",
        "subarachnoid haemorrhage",
        "subdural haemorrhage",
        "haemorrhagic stroke",
        "shock haemorrhagic",
        "cystitis haemorrhagic",
        "gingival bleeding",
        "mouth haemorrhage",
        "heavy menstrual bleeding",
        "intermenstrual bleeding",
        "urethral haemorrhage",
        "penile haemorrhage",
        "skin haemorrhage",
        "muscle haemorrhage",
        "laryngeal haemorrhage",
        "tumour haemorrhage",
        "intracranial tumour haemorrhage",
        "haemorrhagic ascites",
        "conjunctival haemorrhage",
    },
}

PRIMARY_DOMAINS = [
    "ild_pneumonitis",
    "severe_cutaneous_scar",
    "cutaneous_dermatologic",
    "ocular_corneal_strict",
    "ocular_broad",
    "peripheral_neuropathy",
    "neutropenia_fn",
    "diarrhea_colitis",
    "hepatobiliary_dili",
    "thrombocytopenia",
    "cardiotoxicity_lvef",
    "hyperglycemia_dka",
    "hemorrhage",
]


def fetch_ctgov_study(nct_id: str) -> dict[str, Any]:
    fp = CACHE_DIR / f"{nct_id}.json"
    if fp.exists():
        return json.loads(fp.read_text(encoding="utf-8"))
    url = f"{CTGOV_BASE}{nct_id}"
    req = urllib.request.Request(url, headers={"User-Agent": "ADC-Pharmacovigilance-Research/1.0"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                raw = resp.read().decode("utf-8")
            data = json.loads(raw)
            fp.write_text(raw, encoding="utf-8")
            time.sleep(0.15)
            return data
        except urllib.error.HTTPError as exc:
            if attempt == 2:
                raise RuntimeError(f"ClinicalTrials.gov HTTP {exc.code} for {nct_id}") from exc
            time.sleep(1.0)
    raise RuntimeError(f"Failed fetching {nct_id}")


def extract_basket_bounds(
    events_list: list[dict[str, Any]],
    arm_ids: list[str],
    arm_n_map: dict[str, int],
    pt_set: set[str],
) -> tuple[int, int, int, list[str]]:
    """Compute exact [LB, UB] unique-patient bounds across one or more disjoint sub-arms.

    Within each disjoint sub-arm g:
      LB_g = max(affected_g over matched PTs)
      UB_g = min(N_g, sum(affected_g over matched PTs))
    Across disjoint sub-arms (e.g. DESTINY-Breast02 TPC sub-arms):
      LB = sum_g LB_g, UB = sum_g UB_g (guaranteed <= sum_g N_g).
    """
    per_arm_counts: dict[str, list[int]] = {gid: [] for gid in arm_ids}
    matched_pts: set[str] = set()
    for ev in events_list:
        term_norm = (ev.get("term") or "").strip().lower()
        if term_norm not in pt_set:
            continue
        any_pos = False
        for st in ev.get("stats", []):
            gid = st.get("groupId")
            if gid in per_arm_counts:
                cnt = int(st.get("numAffected") or 0)
                if cnt > 0:
                    per_arm_counts[gid].append(cnt)
                    any_pos = True
        if any_pos:
            matched_pts.add(ev.get("term", "").strip())

    lb_total = 0
    ub_total = 0
    n_total = sum(arm_n_map[g] for g in arm_ids)
    for gid in arm_ids:
        n_g = arm_n_map[gid]
        vals = per_arm_counts[gid]
        lb_g = max(vals) if vals else 0
        ub_g = min(n_g, sum(vals)) if vals else 0
        if lb_g > n_g or ub_g > n_g:
            raise ValueError(f"Count exceeded arm N ({n_g}): LB={lb_g}, UB={ub_g}")
        lb_total += lb_g
        ub_total += ub_g

    return lb_total, ub_total, n_total, sorted(matched_pts)


def compute_meta_stats(rows: pd.DataFrame, bound: str = "lb") -> dict[str, Any]:
    """Compute Yusuf-Peto OR, Mantel-Haenszel OR (RBG SE), and DerSimonian-Laird OR."""
    a_col = f"adc_{bound}"
    c_col = f"ctrl_{bound}"

    k_total = len(rows)
    n1_tot = int(rows["adc_n"].sum())
    n0_tot = int(rows["ctrl_n"].sum())
    a_tot = int(rows[a_col].sum())
    c_tot = int(rows[c_col].sum())

    adc_rate = 100.0 * a_tot / n1_tot if n1_tot > 0 else float("nan")
    ctrl_rate = 100.0 * c_tot / n0_tot if n0_tot > 0 else float("nan")
    ard_pp = adc_rate - ctrl_rate

    # Filter informative trials (exclude double-zero and double-100% trials)
    inf = rows[
        ((rows[a_col] + rows[c_col]) > 0)
        & ((rows[a_col] + rows[c_col]) < (rows["adc_n"] + rows["ctrl_n"]))
    ]
    k_inf = len(inf)

    out: dict[str, Any] = {
        "k_trials": k_total,
        "k_informative": k_inf,
        "adc_events": a_tot,
        "adc_n": n1_tot,
        "adc_rate_pct": round(adc_rate, 3),
        "ctrl_events": c_tot,
        "ctrl_n": n0_tot,
        "ctrl_rate_pct": round(ctrl_rate, 3),
        "ard_pp": round(ard_pp, 3),
    }

    if k_inf == 0:
        for pref in ("peto", "mh", "dl"):
            out[f"{pref}_or"] = np.nan
            out[f"{pref}_ci_lo"] = np.nan
            out[f"{pref}_ci_hi"] = np.nan
            out[f"{pref}_p"] = np.nan
        out["peto_log_or"] = np.nan
        out["peto_se"] = np.nan
        out["dl_log_or"] = np.nan
        out["dl_se"] = np.nan
        out["cochran_q"] = np.nan
        out["i2_pct"] = np.nan
        out["tau2"] = np.nan
        out["fisher_p_pooled"] = 1.0
        return out

    # --- 1. Yusuf-Peto Fixed-Effect OR ---
    oe_sum = 0.0
    v_sum = 0.0
    for _, r in inf.iterrows():
        a = float(r[a_col])
        c = float(r[c_col])
        n1 = float(r["adc_n"])
        n0 = float(r["ctrl_n"])
        t = a + c
        N = n1 + n0
        E = n1 * t / N
        V = (n1 * n0 * t * (N - t)) / (N * N * (N - 1.0)) if N > 1 else 0.0
        oe_sum += (a - E)
        v_sum += V

    if v_sum > 0:
        peto_lor = oe_sum / v_sum
        peto_se = 1.0 / math.sqrt(v_sum)
        peto_z = peto_lor / peto_se
        peto_p = float(2.0 * stats.norm.sf(abs(peto_z)))
        out["peto_or"] = round(math.exp(peto_lor), 4)
        out["peto_ci_lo"] = round(math.exp(peto_lor - 1.96 * peto_se), 4)
        out["peto_ci_hi"] = round(math.exp(peto_lor + 1.96 * peto_se), 4)
        out["peto_p"] = peto_p
        out["peto_log_or"] = round(peto_lor, 6)
        out["peto_se"] = round(peto_se, 6)
    else:
        out["peto_or"] = np.nan
        out["peto_ci_lo"] = np.nan
        out["peto_ci_hi"] = np.nan
        out["peto_p"] = np.nan
        out["peto_log_or"] = np.nan
        out["peto_se"] = np.nan

    # --- 2. Mantel-Haenszel Fixed-Effect OR (Robins-Breslow-Greenland SE) ---
    R_sum = 0.0
    S_sum = 0.0
    PR_sum = 0.0
    PS_sum = 0.0
    QR_sum = 0.0
    QS_sum = 0.0
    # Check if raw R_sum or S_sum is zero; if so, apply 0.5 continuity correction
    raw_R = sum(
        float(r[a_col]) * float(r["ctrl_n"] - r[c_col]) / float(r["adc_n"] + r["ctrl_n"])
        for _, r in inf.iterrows()
    )
    raw_S = sum(
        float(r["adc_n"] - r[a_col]) * float(r[c_col]) / float(r["adc_n"] + r["ctrl_n"])
        for _, r in inf.iterrows()
    )
    use_cc_mh = (raw_R == 0.0) or (raw_S == 0.0)
    for _, r in inf.iterrows():
        a = float(r[a_col])
        b = float(r["adc_n"] - r[a_col])
        c = float(r[c_col])
        d = float(r["ctrl_n"] - r[c_col])
        if use_cc_mh:
            a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        N = a + b + c + d
        Ri = a * d / N
        Si = b * c / N
        Pi = (a + d) / N
        Qi = (b + c) / N
        R_sum += Ri
        S_sum += Si
        PR_sum += Pi * Ri
        PS_sum += Pi * Si
        QR_sum += Qi * Ri
        QS_sum += Qi * Si

    if R_sum > 0 and S_sum > 0:
        mh_or = R_sum / S_sum
        mh_lor = math.log(mh_or)
        var_mh = (
            PR_sum / (2.0 * R_sum * R_sum)
            + (PS_sum + QR_sum) / (2.0 * R_sum * S_sum)
            + QS_sum / (2.0 * S_sum * S_sum)
        )
        mh_se = math.sqrt(max(var_mh, 1e-12))
        mh_z = mh_lor / mh_se
        mh_p = float(2.0 * stats.norm.sf(abs(mh_z)))
        out["mh_or"] = round(mh_or, 4)
        out["mh_ci_lo"] = round(math.exp(mh_lor - 1.96 * mh_se), 4)
        out["mh_ci_hi"] = round(math.exp(mh_lor + 1.96 * mh_se), 4)
        out["mh_p"] = mh_p
    else:
        out["mh_or"] = np.nan
        out["mh_ci_lo"] = np.nan
        out["mh_ci_hi"] = np.nan
        out["mh_p"] = np.nan

    # --- 3. DerSimonian-Laird Random-Effects OR ---
    lors = []
    vars_i = []
    for _, r in inf.iterrows():
        a = float(r[a_col])
        b = float(r["adc_n"] - r[a_col])
        c = float(r[c_col])
        d = float(r["ctrl_n"] - r[c_col])
        if a == 0 or b == 0 or c == 0 or d == 0:
            a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        lor_i = math.log((a * d) / (b * c))
        v_i = (1.0 / a) + (1.0 / b) + (1.0 / c) + (1.0 / d)
        lors.append(lor_i)
        vars_i.append(v_i)

    lors_arr = np.array(lors, dtype=float)
    w_fe = 1.0 / np.array(vars_i, dtype=float)
    theta_fe = float(np.sum(w_fe * lors_arr) / np.sum(w_fe))
    Q = float(np.sum(w_fe * (lors_arr - theta_fe) ** 2))
    df = k_inf - 1
    if df > 0:
        C_denom = float(np.sum(w_fe) - np.sum(w_fe ** 2) / np.sum(w_fe))
        tau2 = max(0.0, (Q - df) / C_denom) if C_denom > 0 else 0.0
        i2 = max(0.0, 100.0 * (Q - df) / Q) if Q > 0 else 0.0
    else:
        tau2 = 0.0
        i2 = 0.0

    w_re = 1.0 / (np.array(vars_i, dtype=float) + tau2)
    theta_re = float(np.sum(w_re * lors_arr) / np.sum(w_re))
    se_re = math.sqrt(1.0 / float(np.sum(w_re)))
    z_re = theta_re / se_re
    p_re = float(2.0 * stats.norm.sf(abs(z_re)))

    out["dl_or"] = round(math.exp(theta_re), 4)
    out["dl_ci_lo"] = round(math.exp(theta_re - 1.96 * se_re), 4)
    out["dl_ci_hi"] = round(math.exp(theta_re + 1.96 * se_re), 4)
    out["dl_p"] = p_re
    out["dl_log_or"] = round(theta_re, 6)
    out["dl_se"] = round(se_re, 6)
    out["cochran_q"] = round(Q, 4)
    out["i2_pct"] = round(i2, 2)
    out["tau2"] = round(tau2, 5)

    # Exact 2x2 Fisher test on pooled counts (reference exact p for single-trial or sparse strata)
    _, fisher_p = stats.fisher_exact([[a_tot, n1_tot - a_tot], [c_tot, n0_tot - c_tot]])
    out["fisher_p_pooled"] = float(fisher_p)
    return out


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


def main() -> None:
    meta_rows: list[dict[str, Any]] = []
    event_rows: list[dict[str, Any]] = []

    print("[Pillar 1] Fetching & parsing 32 Phase 3 ADC RCTs from ClinicalTrials.gov API v2...")
    for spec in TRIAL_SPEC:
        nct = spec["nct_id"]
        data = fetch_ctgov_study(nct)
        ps = data.get("protocolSection", {})
        idm = ps.get("identificationModule", {})
        stmod = ps.get("statusModule", {})
        dm = ps.get("designModule", {})
        aem = (data.get("resultsSection") or {}).get("adverseEventsModule") or {}

        freq_thr = aem.get("frequencyThreshold")
        ev_groups = {g["id"]: g for g in aem.get("eventGroups", [])}

        # Verify exact at-risk denominators for serious and other events separately
        sae_n_map = {gid: int(ev_groups[gid].get("seriousNumAtRisk") or 0) for gid in ev_groups}
        oth_n_map = {gid: int(ev_groups[gid].get("otherNumAtRisk") or 0) for gid in ev_groups}

        adc_ids = spec["adc_arm_ids"]
        ctrl_ids = spec["ctrl_arm_ids"]
        adc_sae_n = sum(sae_n_map[g] for g in adc_ids)
        ctrl_sae_n = sum(sae_n_map[g] for g in ctrl_ids)
        adc_oth_n = sum(oth_n_map[g] for g in adc_ids)
        ctrl_oth_n = sum(oth_n_map[g] for g in ctrl_ids)

        adc_titles = " + ".join(ev_groups[g].get("title", g) for g in adc_ids)
        ctrl_titles = " + ".join(ev_groups[g].get("title", g) for g in ctrl_ids)

        meta_rows.append(
            {
                "nct_id": nct,
                "trial_name": spec["trial_name"],
                "status": "INCLUDED_PRIMARY",
                "stratum": spec["stratum"],
                "payload_family": spec["payload_family"],
                "payload_class": spec["payload_class"],
                "adc_drug": spec["adc_drug"],
                "adc_short": spec["adc_short"],
                "target": spec["target"],
                "tumor_type": spec["tumor_type"],
                "allocation": (dm.get("designInfo") or {}).get("allocation", ""),
                "overall_status": stmod.get("overallStatus", ""),
                "results_first_posted": (stmod.get("resultsFirstPostDateStruct") or {}).get("date", ""),
                "other_events_threshold_pct": float(freq_thr) if freq_thr is not None else np.nan,
                "adc_arm_title": adc_titles,
                "ctrl_arm_title": ctrl_titles,
                "adc_sae_n": adc_sae_n,
                "ctrl_sae_n": ctrl_sae_n,
                "adc_other_n": adc_oth_n,
                "ctrl_other_n": ctrl_oth_n,
                "total_analyzed_n": adc_sae_n + ctrl_sae_n,
                "allocation_ratio": round(adc_sae_n / ctrl_sae_n, 2) if ctrl_sae_n else np.nan,
                "comparator_type": spec["comparator_type"],
                "combo_confounder": spec["combo_confounder"],
                "official_title": idm.get("briefTitle", ""),
            }
        )

        # Parse seriousEvents and otherEvents strictly separately!
        for ev_class, ev_key, n_map in [
            ("SAE", "seriousEvents", sae_n_map),
            ("OtherAE", "otherEvents", oth_n_map),
        ]:
            ev_list = aem.get(ev_key, [])
            for domain, pt_set in BASKETS.items():
                adc_lb, adc_ub, adc_n, adc_pts = extract_basket_bounds(ev_list, adc_ids, n_map, pt_set)
                ctrl_lb, ctrl_ub, ctrl_n, ctrl_pts = extract_basket_bounds(ev_list, ctrl_ids, n_map, pt_set)
                all_pts = sorted(set(adc_pts) | set(ctrl_pts))
                event_rows.append(
                    {
                        "nct_id": nct,
                        "trial_name": spec["trial_name"],
                        "stratum": spec["stratum"],
                        "payload_family": spec["payload_family"],
                        "payload_class": spec["payload_class"],
                        "adc_drug": spec["adc_drug"],
                        "adc_short": spec["adc_short"],
                        "target": spec["target"],
                        "tumor_type": spec["tumor_type"],
                        "event_class": ev_class,
                        "other_events_threshold_pct": float(freq_thr) if freq_thr is not None else np.nan,
                        "domain": domain,
                        "adc_lb": adc_lb,
                        "adc_ub": adc_ub,
                        "adc_n": adc_n,
                        "adc_rate_lb_pct": round(100.0 * adc_lb / adc_n, 3) if adc_n else np.nan,
                        "ctrl_lb": ctrl_lb,
                        "ctrl_ub": ctrl_ub,
                        "ctrl_n": ctrl_n,
                        "ctrl_rate_lb_pct": round(100.0 * ctrl_lb / ctrl_n, 3) if ctrl_n else np.nan,
                        "n_matched_pts": len(all_pts),
                        "matched_pts": "; ".join(all_pts),
                    }
                )

    # Audit unposted Phase 3 trials live as well
    for nct, tname, drug in UNPOSTED_AUDIT_NCTS:
        d = fetch_ctgov_study(nct)
        has_res = bool(d.get("hasResults"))
        ps = d.get("protocolSection", {})
        meta_rows.append(
            {
                "nct_id": nct,
                "trial_name": tname,
                "status": "EXCLUDED_NO_POSTED_RESULTS" if not has_res else "UNEXPECTED_HAS_RESULTS",
                "stratum": "EXCLUDED",
                "payload_family": "",
                "payload_class": "",
                "adc_drug": drug,
                "adc_short": "",
                "target": "",
                "tumor_type": "",
                "allocation": (ps.get("designModule", {}).get("designInfo") or {}).get("allocation", ""),
                "overall_status": ps.get("statusModule", {}).get("overallStatus", ""),
                "results_first_posted": "",
                "other_events_threshold_pct": np.nan,
                "adc_arm_title": "",
                "ctrl_arm_title": "",
                "adc_sae_n": 0,
                "ctrl_sae_n": 0,
                "adc_other_n": 0,
                "ctrl_other_n": 0,
                "total_analyzed_n": 0,
                "allocation_ratio": np.nan,
                "comparator_type": "",
                "combo_confounder": "No ClinicalTrials.gov results posted as of audit date",
                "official_title": ps.get("identificationModule", {}).get("briefTitle", ""),
            }
        )

    df_meta = pd.DataFrame(meta_rows)
    df_ev = pd.DataFrame(event_rows)

    # -----------------------------------------------------------------------
    # Compute Stratified Meta-Analyses (Primary Payload Strata + Drug Substrata
    # + Sensitivity Substrata removing comparator/ICI confounders!)
    # -----------------------------------------------------------------------
    meta_groups: list[tuple[str, str, pd.DataFrame]] = []

    # 1. Direct Head-to-Head HER2 ADC (DESTINY-Breast03: T-DXd vs T-DM1)
    meta_groups.append(("HEAD_TO_HEAD_HER2", "primary_stratum", df_ev[df_ev["stratum"] == "HEAD_TO_HEAD_HER2"]))

    # 2. Primary Payload Strata (non-overlapping vs non-ADC control)
    non_h2h = df_ev[df_ev["stratum"] != "HEAD_TO_HEAD_HER2"]
    for strat in ["TOP1_DXd", "TOP1_SN38", "AURISTATIN_MMAE", "AURISTATIN_MMAF", "MAYTANSINOID_DM"]:
        meta_groups.append((strat, "primary_stratum", non_h2h[non_h2h["stratum"] == strat]))

    # 3. Broad Payload Super-Classes (TOP1 vs Microtubule)
    meta_groups.append(("SUPER_TOP1_ALL", "super_class", non_h2h[non_h2h["stratum"].isin(["TOP1_DXd", "TOP1_SN38"])]))
    meta_groups.append(("SUPER_MICROTUBULE_ALL", "super_class", non_h2h[non_h2h["stratum"].isin(["AURISTATIN_MMAE", "AURISTATIN_MMAF", "MAYTANSINOID_DM"])]))
    meta_groups.append(("ALL_ADC_VS_NON_ADC", "super_class", non_h2h))

    # 4. Drug-Specific Substrata (for all 10 ADCs vs non-ADC control)
    for drug_short in ["T-DXd", "Dato-DXd", "SG", "EV", "TV", "Pola", "BV", "Belamaf", "T-DM1", "Mirv"]:
        sub = non_h2h[non_h2h["adc_short"] == drug_short]
        if len(sub) > 0:
            meta_groups.append((f"DRUG_{drug_short}", "drug_substratum", sub))

    # 5. Mechanistic & Confounder-Controlled Sensitivity Substrata!
    # (a) EV isolating EV without unmatched Pembrolizumab (EV-301 monotherapy + KEYNOTE-905 matched pembro backbone)
    meta_groups.append((
        "SENS_EV_UNCONFOUNDED",
        "sensitivity",
        non_h2h[non_h2h["nct_id"].isin(["NCT03474107", "NCT03924895"])],
    ))
    # (a2) EV with unmatched Pembrolizumab co-administration (EV-302 + KEYNOTE-B15)
    meta_groups.append((
        "SENS_EV_UNMATCHED_ICI",
        "sensitivity",
        non_h2h[non_h2h["nct_id"].isin(["NCT04223856", "NCT04700124"])],
    ))
    # (b) Non-Nectin-4 MMAE ADCs (TV, Pola, BV) — isolates MMAE without Nectin-4 skin targeting!
    meta_groups.append((
        "SENS_MMAE_NON_NECTIN4",
        "sensitivity",
        non_h2h[(non_h2h["stratum"] == "AURISTATIN_MMAE") & (non_h2h["adc_short"] != "EV")],
    ))
    # (c) MMAE excluding ECHELON-1 (removes bleomycin ILD confounding in ABVD control)
    meta_groups.append((
        "SENS_MMAE_NO_BLEOMYCIN",
        "sensitivity",
        non_h2h[(non_h2h["stratum"] == "AURISTATIN_MMAE") & (non_h2h["nct_id"] != "NCT01712490")],
    ))
    # (c2) MMAE excluding both unmatched-ICI EV trials (EV-302, KEYNOTE-B15) and bleomycin control (ECHELON-1)
    meta_groups.append((
        "SENS_MMAE_CLEAN_NO_ICI_NO_BLEO",
        "sensitivity",
        non_h2h[
            (non_h2h["stratum"] == "AURISTATIN_MMAE")
            & (~non_h2h["nct_id"].isin(["NCT01712490", "NCT04223856", "NCT04700124"]))
        ],
    ))
    # (d) MMAE excluding neurotoxic vincristine/oxaliplatin/taxane control arms (ALCANZA + AETHERA + ECHELON-3 + KEYNOTE-905 + Pola-BR)
    meta_groups.append((
        "SENS_MMAE_NON_NEUROTOXIC_CTRL",
        "sensitivity",
        non_h2h[non_h2h["nct_id"].isin(["NCT01578499", "NCT01100502", "NCT04404283", "NCT03924895", "NCT04236141"])],
    ))
    # (e) KATHERINE alone (T-DM1 vs naked Trastuzumab — pure DM1 isolation holding HER2 antibody constant!)
    meta_groups.append((
        "SENS_KATHERINE_TDM1_VS_TRAST",
        "sensitivity",
        non_h2h[non_h2h["nct_id"] == "NCT01772472"],
    ))
    # (f) T-DXd metastatic only (DB-02 + DB-04 + DB-06, excluding neoadjuvant anthracycline ddAC-THP in DB-11)
    meta_groups.append((
        "SENS_TDXD_METASTATIC_ONLY",
        "sensitivity",
        non_h2h[non_h2h["nct_id"].isin(["NCT03523585", "NCT03734029", "NCT04494425"])],
    ))
    # (f2) TOP1-DXd metastatic only (all 5 metastatic DXd RCTs excluding neoadjuvant ddAC-THP DB-11)
    meta_groups.append((
        "SENS_TOP1_DXD_METASTATIC",
        "sensitivity",
        non_h2h[(non_h2h["stratum"] == "TOP1_DXd") & (non_h2h["nct_id"] != "NCT05113251")],
    ))
    # (g) Ocular-flagged ADCs (Belamaf + Mirv + TV + Dato-DXd) vs non-ocular ADCs
    meta_groups.append((
        "SENS_OCULAR_FLAGGED_ADCS",
        "sensitivity",
        non_h2h[non_h2h["adc_short"].isin(["Belamaf", "Mirv", "TV", "Dato-DXd"])],
    ))
    meta_groups.append((
        "SENS_NON_OCULAR_ADCS",
        "sensitivity",
        non_h2h[~non_h2h["adc_short"].isin(["Belamaf", "Mirv", "TV", "Dato-DXd"])],
    ))
    # (h) HER2-targeted ADCs vs Non-HER2 ADCs (for cardiotoxicity/LVEF on-target test!)
    meta_groups.append((
        "SENS_HER2_ADCS_VS_NON_ADC",
        "sensitivity",
        non_h2h[non_h2h["adc_short"].isin(["T-DXd", "T-DM1"])],
    ))
    meta_groups.append((
        "SENS_NON_HER2_ADCS",
        "sensitivity",
        non_h2h[~non_h2h["adc_short"].isin(["T-DXd", "T-DM1"])],
    ))
    # (i) Mirvetuximab 5%-threshold only (MIRASOL alone, excluding 0%-threshold FORWARD I)
    meta_groups.append((
        "SENS_MIRV_5PCT_ONLY",
        "sensitivity",
        non_h2h[non_h2h["nct_id"] == "NCT04209855"],
    ))
    # (j) KEYNOTE-905 exploratory Arm C (EV+Pembro+Surgery, EG002, N=167) vs Arm B (Surgery alone, EG001, N=242)
    kn905_data = fetch_ctgov_study("NCT03924895")
    kn905_aem = (kn905_data.get("resultsSection") or {}).get("adverseEventsModule") or {}
    kn905_groups = {g["id"]: g for g in kn905_aem.get("eventGroups", [])}
    kn905_sae_n = {gid: int(kn905_groups[gid].get("seriousNumAtRisk") or 0) for gid in kn905_groups}
    kn905_oth_n = {gid: int(kn905_groups[gid].get("otherNumAtRisk") or 0) for gid in kn905_groups}
    kn905_cb_rows: list[dict[str, Any]] = []
    for ev_class, ev_key, n_map in [("SAE", "seriousEvents", kn905_sae_n), ("OtherAE", "otherEvents", kn905_oth_n)]:
        ev_list = kn905_aem.get(ev_key, [])
        for domain, pt_set in BASKETS.items():
            adc_lb, adc_ub, adc_n, _ = extract_basket_bounds(ev_list, ["EG002"], n_map, pt_set)
            ctrl_lb, ctrl_ub, ctrl_n, _ = extract_basket_bounds(ev_list, ["EG001"], n_map, pt_set)
            kn905_cb_rows.append(
                {
                    "nct_id": "NCT03924895",
                    "event_class": ev_class,
                    "domain": domain,
                    "adc_lb": adc_lb,
                    "adc_ub": adc_ub,
                    "adc_n": adc_n,
                    "ctrl_lb": ctrl_lb,
                    "ctrl_ub": ctrl_ub,
                    "ctrl_n": ctrl_n,
                }
            )
    meta_groups.append((
        "SENS_KN905_ARMC_VS_ARMB_SURGERY",
        "sensitivity_arm_pairing",
        pd.DataFrame(kn905_cb_rows),
    ))

    summary_rows: list[dict[str, Any]] = []
    for grp_name, grp_type, df_sub in meta_groups:
        for ev_class in ["SAE", "OtherAE"]:
            sub_cls = df_sub[df_sub["event_class"] == ev_class]
            # Collect primary domain rows first so BH-FDR is computed cleanly within each (stratum, event_class)
            block_rows: list[dict[str, Any]] = []
            for dom in BASKETS.keys():
                sub_dom = sub_cls[sub_cls["domain"] == dom]
                st_lb = compute_meta_stats(sub_dom, bound="lb")
                st_ub = compute_meta_stats(sub_dom, bound="ub")
                rec = {
                    "group_name": grp_name,
                    "group_type": grp_type,
                    "event_class": ev_class,
                    "domain": dom,
                    "is_primary_domain": dom in PRIMARY_DOMAINS,
                    "k_trials": st_lb["k_trials"],
                    "k_informative": st_lb["k_informative"],
                    "adc_lb": st_lb["adc_events"],
                    "adc_ub": st_ub["adc_events"],
                    "adc_n": st_lb["adc_n"],
                    "adc_rate_lb_pct": st_lb["adc_rate_pct"],
                    "adc_rate_ub_pct": st_ub["adc_rate_pct"],
                    "ctrl_lb": st_lb["ctrl_events"],
                    "ctrl_ub": st_ub["ctrl_events"],
                    "ctrl_n": st_lb["ctrl_n"],
                    "ctrl_rate_lb_pct": st_lb["ctrl_rate_pct"],
                    "ctrl_rate_ub_pct": st_ub["ctrl_rate_pct"],
                    "ard_lb_pp": st_lb["ard_pp"],
                    "peto_or_lb": st_lb["peto_or"],
                    "peto_ci_lo_lb": st_lb["peto_ci_lo"],
                    "peto_ci_hi_lb": st_lb["peto_ci_hi"],
                    "peto_p_lb": st_lb["peto_p"],
                    "peto_log_or_lb": st_lb["peto_log_or"],
                    "peto_se_lb": st_lb["peto_se"],
                    "peto_or_ub": st_ub["peto_or"],
                    "peto_ci_lo_ub": st_ub["peto_ci_lo"],
                    "peto_ci_hi_ub": st_ub["peto_ci_hi"],
                    "mh_or_lb": st_lb["mh_or"],
                    "mh_ci_lo_lb": st_lb["mh_ci_lo"],
                    "mh_ci_hi_lb": st_lb["mh_ci_hi"],
                    "mh_p_lb": st_lb["mh_p"],
                    "dl_or_lb": st_lb["dl_or"],
                    "dl_ci_lo_lb": st_lb["dl_ci_lo"],
                    "dl_ci_hi_lb": st_lb["dl_ci_hi"],
                    "dl_p_lb": st_lb["dl_p"],
                    "dl_log_or_lb": st_lb["dl_log_or"],
                    "dl_se_lb": st_lb["dl_se"],
                    "cochran_q_lb": st_lb["cochran_q"],
                    "i2_pct_lb": st_lb["i2_pct"],
                    "tau2_lb": st_lb["tau2"],
                    "fisher_p_pooled_lb": st_lb["fisher_p_pooled"],
                }
                block_rows.append(rec)

            # Compute within-stratum BH FDR q-values across the 13 primary domains
            prim_idx = [i for i, r in enumerate(block_rows) if r["is_primary_domain"]]
            prim_pvals = [block_rows[i]["peto_p_lb"] for i in prim_idx]
            prim_qvals = bh_fdr(prim_pvals)
            for idx, qv in zip(prim_idx, prim_qvals):
                block_rows[idx]["peto_q_bh_lb"] = qv
            for r in block_rows:
                if "peto_q_bh_lb" not in r:
                    r["peto_q_bh_lb"] = np.nan
            summary_rows.extend(block_rows)

    df_sum = pd.DataFrame(summary_rows)

    df_meta.to_csv(ROOT / "ctgov_adc_trial_metadata.csv", index=False)
    df_ev.to_csv(ROOT / "ctgov_adc_events.csv", index=False)
    df_sum.to_csv(ROOT / "ctgov_adc_meta_summary.csv", index=False)

    inc = df_meta[df_meta["status"] == "INCLUDED_PRIMARY"]
    print(f"\n[Pillar 1] DONE!")
    print(f"  Included Phase 3 RCTs: {len(inc)} (1 head-to-head + {len(inc)-1} vs non-ADC control)")
    print(f"  Total safety-evaluable patients: {int(inc['total_analyzed_n'].sum()):,} (ADC={int(inc['adc_sae_n'].sum()):,}, Ctrl={int(inc['ctrl_sae_n'].sum()):,})")
    print(f"  otherEvents threshold distribution: {inc['other_events_threshold_pct'].value_counts().to_dict()}")
    print("\n=== HEADLINE PRIMARY STRATA FINDINGS (LB, Peto OR / MH OR / DL OR) ===")
    key_pairs = [
        ("HEAD_TO_HEAD_HER2", "SAE", "ild_pneumonitis"),
        ("HEAD_TO_HEAD_HER2", "SAE", "hepatobiliary_dili"),
        ("HEAD_TO_HEAD_HER2", "SAE", "thrombocytopenia"),
        ("HEAD_TO_HEAD_HER2", "OtherAE", "thrombocytopenia"),
        ("TOP1_DXd", "SAE", "ild_pneumonitis"),
        ("TOP1_DXd", "OtherAE", "ild_pneumonitis"),
        ("TOP1_SN38", "SAE", "ild_pneumonitis"),
        ("TOP1_SN38", "SAE", "neutropenia_fn"),
        ("TOP1_SN38", "SAE", "diarrhea_colitis"),
        ("AURISTATIN_MMAE", "SAE", "peripheral_neuropathy"),
        ("AURISTATIN_MMAE", "OtherAE", "peripheral_neuropathy"),
        ("DRUG_EV", "SAE", "severe_cutaneous_scar"),
        ("DRUG_EV", "OtherAE", "cutaneous_dermatologic"),
        ("SENS_EV_UNCONFOUNDED", "OtherAE", "cutaneous_dermatologic"),
        ("SENS_MMAE_NON_NECTIN4", "OtherAE", "cutaneous_dermatologic"),
        ("DRUG_EV", "SAE", "hyperglycemia_dka"),
        ("DRUG_TV", "OtherAE", "ocular_broad"),
        ("DRUG_TV", "OtherAE", "hemorrhage"),
        ("AURISTATIN_MMAF", "SAE", "ocular_corneal_strict"),
        ("AURISTATIN_MMAF", "OtherAE", "ocular_corneal_strict"),
        ("DRUG_Mirv", "OtherAE", "ocular_corneal_strict"),
        ("DRUG_Mirv", "OtherAE", "ocular_broad"),
        ("DRUG_T-DM1", "SAE", "hepatobiliary_dili"),
        ("DRUG_T-DM1", "SAE", "thrombocytopenia"),
        ("SENS_KATHERINE_TDM1_VS_TRAST", "OtherAE", "thrombocytopenia"),
        ("SENS_KATHERINE_TDM1_VS_TRAST", "OtherAE", "hepatobiliary_dili"),
        ("SENS_HER2_ADCS_VS_NON_ADC", "SAE", "cardiotoxicity_lvef"),
        ("DRUG_T-DXd", "SAE", "cardiotoxicity_lvef"),
        ("DRUG_SG", "OtherAE", "ocular_broad"),
        ("DRUG_SG", "SAE", "ocular_broad"),
        ("DRUG_Dato-DXd", "OtherAE", "ocular_broad"),
        ("SENS_EV_UNMATCHED_ICI", "SAE", "ild_pneumonitis"),
        ("SENS_EV_UNCONFOUNDED", "SAE", "ild_pneumonitis"),
        ("SENS_KN905_ARMC_VS_ARMB_SURGERY", "SAE", "ild_pneumonitis"),
        ("SENS_KN905_ARMC_VS_ARMB_SURGERY", "OtherAE", "cutaneous_dermatologic"),
    ]
    for grp, cls, dom in key_pairs:
        row = df_sum[(df_sum["group_name"] == grp) & (df_sum["event_class"] == cls) & (df_sum["domain"] == dom)]
        if len(row) == 0:
            continue
        r = row.iloc[0]
        print(
            f"  {grp:28s} | {cls:7s} | {dom:22s} | "
            f"ADC {int(r['adc_lb'])}/{int(r['adc_n'])} ({r['adc_rate_lb_pct']:.2f}%) vs "
            f"Ctrl {int(r['ctrl_lb'])}/{int(r['ctrl_n'])} ({r['ctrl_rate_lb_pct']:.2f}%) | "
            f"Peto={r['peto_or_lb']} ({r['peto_ci_lo_lb']}-{r['peto_ci_hi_lb']}) p={r['peto_p_lb']:.2e} | "
            f"MH={r['mh_or_lb']} | DL={r['dl_or_lb']} I2={r['i2_pct_lb']}%"
        )


if __name__ == "__main__":
    main()
