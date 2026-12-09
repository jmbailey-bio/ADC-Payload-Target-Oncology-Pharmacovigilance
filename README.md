# Payload- Versus Target-Driven Pharmacovigilance and FDA Boxed Warning Alignment of Antibody-Drug Conjugates Across Oncology

Not yet passed internal AI review.

[![Verified Reproducible](https://github.com/jmbailey-bio/ADC-Payload-Target-Oncology-Pharmacovigilance/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/ADC-Payload-Target-Oncology-Pharmacovigilance/actions/workflows/verify.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24946950.svg)](https://doi.org/10.5281/zenodo.24946950)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Jacob M. Bailey, Independent Researcher ([ORCID: 0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Date:** December 7, 2026 | **DOI:** [10.5281/zenodo.24946950](https://doi.org/10.5281/zenodo.24946950)  

---

## Overview

This repository provides a reproducible four-pillar translational pharmacovigilance study dissecting **payload-driven versus antigen-target-driven toxicity** across all **10 FDA-approved oncology antibody-drug conjugates (ADCs)** spanning three cytotoxic payload classes (topoisomerase-I inhibitors DXd and SN-38; auristatins MMAE and MMAF; maytansinoids DM1 and DM4) and eight antigen targets (HER2, TROP2, Nectin-4, Tissue Factor, CD79b, CD30, BCMA, and FR-alpha):

1. **Pillar 1 — ClinicalTrials.gov API v2 Phase 3 RCT Synthesis (`ctgov_adc_safety_analysis.py`, Tables 1–2):** 32 posted Phase 3 randomized controlled trials (`N = 18,144` safety-evaluable patients; 26 balanced ~1:1 and 6 unbalanced ~2:1) partitioned into non-overlapping primary strata with zero shared comparator arms (direct same-target head-to-head DESTINY-Breast03 plus five payload strata and confounder-controlled sensitivities, including an exploratory KEYNOTE-905 Arm C vs. Arm B surgery-alone sensitivity and TROP2/SN-38 sacituzumab govitecan ocular negative control). Separately analyzes serious (`seriousEvents`) and non-serious (`otherEvents`) events across MedDRA allowlists audited against 1,559 unique raw (1,312 lowercased) SAE terms and 697 unique raw (592 lowercased) OtherAE terms, with `[LB, UB]` patient-overlap bounds and tri-estimator odds ratios (Yusuf–Peto, Mantel–Haenszel, DerSimonian–Laird).
2. **Pillar 2 — Open Targets Platform v4 FAERS Disproportionality & Entity-Resolution Audit (`opentargets_adc_faers_analysis.py`, Table 3):** Full paginated extraction of 240 significant FAERS preferred-term signals across the 10 approved ADCs plus 8 matched antibody/sibling comparators (304 total rows), deterministic decomposition of disease-progression confounding versus organ toxicity (with tumour lysis syndrome classified under systemic organ toxicity), and live detection of six flagged ChEMBL synonym/trade-name collisions across four drug clusters.
3. **Pillar 3 — Factorial Cochran Q_between Interactions & 12-Locus Target Biology (`adc_payload_target_forensics.py`, Table 4):** Formal indirect cross-trial control-adjusted payload-versus-target interaction tests across all 24 prespecified contrasts (co-reporting Peto fixed-effect `Q_between`/`q_BH`, DerSimonian–Laird random-effects `Q_between`/`p_DL`/`q_DL`, ratio of odds ratios, and exploratory unstandardized cross-trial rate differences, separate from direct within-trial DESTINY-Breast03 and KATHERINE contrasts), anchored to live Open Targets v4 gnomAD LOEUF/`gnomad_pli_score`, curated human safety liabilities, ortholog-filtered mouse knockout phenotypes, and 51-tissue GTEx normal-tissue median TPM across 12 target, payload-target, and metabolism loci.
4. **Pillar 4 — 2025–2026 NIH DailyMed HL7 SPL XML Label Audit (`dailymed_label_audit_adc.py`, Table 5):** Live LOINC-section-scoped audit of Boxed Warnings (`34066-1`), Section 5 Warnings and Precautions (`43685-7`), Section 6 Adverse Reactions (`34084-4`), REMS status, and sentence-anchored verbatim monitoring clauses strictly separating **Mandatory Scheduled Monitoring** (slit-lamp exams, serial LVEF, pre-dose LFTs/platelets/CBC) from **Clinical / As-Indicated Monitoring** (at-risk blood glucose, unscheduled LFTs/bilirubin, and *UGT1A1*\*28 pharmacogenomic alerts) across all 10 originator FDA labels.

---

## Key Deliverables

* **Preprint Manuscript:** [`ADC_Payload_Target_Oncology_Pharmacovigilance_Preprint.md`](ADC_Payload_Target_Oncology_Pharmacovigilance_Preprint.md) and typeset [`ADC_Payload_Target_Oncology_Pharmacovigilance_Preprint.pdf`](ADC_Payload_Target_Oncology_Pharmacovigilance_Preprint.pdf)
* **Publication Figures (300 DPI, 100% CSV-driven, WCAG-verified, byte-identical deterministic):**
  * [`figures/fig1_ctgov_adc_payload_forest.png`](figures/fig1_ctgov_adc_payload_forest.png) — Phase 3 RCT payload- vs. target-driven forest plot (`k = 32`, `N = 18,144`)
  * [`figures/fig2_opentargets_adc_faers_llr.png`](figures/fig2_opentargets_adc_faers_llr.png) — Open Targets FAERS max LLR heatmap, confounding decomposition, and ChEMBL synonym collisions
  * [`figures/fig3_payload_vs_target_matrix.png`](figures/fig3_payload_vs_target_matrix.png) — Formal Cochran `Q_between` interaction RORs and 12-locus GTEx normal-tissue expression & gnomAD constraint
  * [`figures/fig4_dailymed_adc_boxed_warnings.png`](figures/fig4_dailymed_adc_boxed_warnings.png) — 2025–2026 FDA Boxed Warning alignment, Section 5/6 tiers, REMS, and scheduled vs. clinical monitoring matrix
* **Tracked Empirical CSV Tables (8 files):**
  * `ctgov_adc_trial_metadata.csv`, `ctgov_adc_events.csv`, `ctgov_adc_meta_summary.csv`
  * `opentargets_adc_faers_llr.csv`, `opentargets_adc_domain_summary.csv`
  * `adc_payload_target_interactions.csv`, `adc_target_safety_matrix.csv`
  * `dailymed_label_audit_adc.csv`

---

## Reproducing the Pipeline

All scripts use 100% unrestricted live public APIs (ClinicalTrials.gov API v2, Open Targets Platform GraphQL v4, NIH DailyMed REST/SPL XML v2) with local `.cache/` reuse and zero hardcoded machine paths:

```bash
uv run --with scipy --with pandas --with numpy python ctgov_adc_safety_analysis.py
uv run --with pandas python opentargets_adc_faers_analysis.py
uv run --with scipy --with pandas --with numpy python adc_payload_target_forensics.py
uv run --with pandas python dailymed_label_audit_adc.py
uv run --with matplotlib --with pandas --with numpy python make_figures.py
uv run --with markdown --with pymupdf python build_pdf.py
```

---

## Citation & License

Released under the [MIT License](LICENSE). See [`CITATION.cff`](CITATION.cff) for machine-readable citation metadata.

> *Academic Research Notice:* This repository presents retrospective computational pharmacovigilance and public-database synthesis strictly for scientific research; it does not constitute clinical, prescribing, or patient medical advice.
