#!/usr/bin/env python3
"""Pillar 4: Live NIH DailyMed REST & HL7 SPL XML v2 FDA Label Audit Across All 10 ADCs.

Fetches the latest originator FDA Prescribing Information HL7 SPL XML directly
from NIH DailyMed v2 for all 10 FDA-approved oncology ADCs:
  ENHERTU (T-DXd), DATROWAY (Dato-DXd), TRODELVY (SG), PADCEV (EV),
  TIVDAK (TV), POLIVY (Pola), ADCETRIS (BV), BLENREP (Belamaf),
  KADCYLA (T-DM1), and ELAHERE (Mirv).

Parses exact SPL setid, XML effectiveTime, and LOINC-section-scoped presence:
  - Boxed Warning (LOINC 34066-1)
  - Warnings and Precautions (LOINC 43685-7 — scoped to subsection titles + text)
  - Adverse Reactions (LOINC 34084-4)
  - Clinical Pharmacology / Pharmacogenomics (LOINC 34090-1 / 43681-6 / 43682-4 / 34092-7)
  - REMS requirement & mandatory pre-cycle Ophthalmic / LVEF / UGT1A1 / Glucose monitoring

Outputs:
  - dailymed_label_audit_adc.csv
"""

from __future__ import annotations

import json
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import pandas as pd

ROOT = Path(__file__).resolve().parent
CACHE_DIR = ROOT / ".cache" / "dailymed"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

DM_SPLS_URL = "https://dailymed.nlm.nih.gov/dailymed/services/v2/spls.json"
DM_XML_URL = "https://dailymed.nlm.nih.gov/dailymed/services/v2/spls/{setid}.xml"

ADC_LABELS: list[dict[str, str]] = [
    {"brand": "ENHERTU", "drug_short": "T-DXd", "generic": "fam-trastuzumab deruxtecan-nxki", "payload_class": "TOP1-DXd", "target": "HER2"},
    {"brand": "DATROWAY", "drug_short": "Dato-DXd", "generic": "datopotamab deruxtecan-dlnk", "payload_class": "TOP1-DXd", "target": "TROP2"},
    {"brand": "TRODELVY", "drug_short": "SG", "generic": "sacituzumab govitecan-hziy", "payload_class": "TOP1-SN-38", "target": "TROP2"},
    {"brand": "PADCEV", "drug_short": "EV", "generic": "enfortumab vedotin-ejfv", "payload_class": "Auristatin-MMAE", "target": "Nectin-4"},
    {"brand": "TIVDAK", "drug_short": "TV", "generic": "tisotumab vedotin-tftv", "payload_class": "Auristatin-MMAE", "target": "Tissue Factor"},
    {"brand": "POLIVY", "drug_short": "Pola", "generic": "polatuzumab vedotin-piiq", "payload_class": "Auristatin-MMAE", "target": "CD79b"},
    {"brand": "ADCETRIS", "drug_short": "BV", "generic": "brentuximab vedotin", "payload_class": "Auristatin-MMAE", "target": "CD30"},
    {"brand": "BLENREP", "drug_short": "Belamaf", "generic": "belantamab mafodotin-blmf", "payload_class": "Auristatin-MMAF", "target": "BCMA"},
    {"brand": "KADCYLA", "drug_short": "T-DM1", "generic": "ado-trastuzumab emtansine", "payload_class": "Maytansinoid-DM1", "target": "HER2"},
    {"brand": "ELAHERE", "drug_short": "Mirv", "generic": "mirvetuximab soravtansine-gynx", "payload_class": "Maytansinoid-DM4", "target": "FR-alpha"},
]

LOINC_BOXED = "34066-1"
LOINC_WARN_PREC = "43685-7"
LOINC_ADVERSE = "34084-4"
LOINC_CLIN_PHARM = {"34090-1", "43681-6", "43682-4", "66106-6"}


def http_get_text(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "ADC-Pharmacovigilance-Research/1.0"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except Exception as exc:
            if attempt == 2:
                raise RuntimeError(f"DailyMed GET failed ({url}): {exc}") from exc
            time.sleep(1.0)
    raise RuntimeError(f"DailyMed GET failed: {url}")


def fetch_spl_meta_and_xml(brand: str) -> tuple[dict[str, Any], str]:
    meta_fp = CACHE_DIR / f"{brand.lower()}_meta.json"
    xml_fp = CACHE_DIR / f"{brand.lower()}_spl.xml"

    if meta_fp.exists() and xml_fp.exists():
        return json.loads(meta_fp.read_text(encoding="utf-8")), xml_fp.read_text(encoding="utf-8")

    q = urllib.parse.urlencode({"drug_name": brand, "pagesize": 5})
    raw_json = http_get_text(f"{DM_SPLS_URL}?{q}")
    hits = json.loads(raw_json).get("data") or []
    if not hits:
        raise RuntimeError(f"DailyMed returned 0 SPL hits for {brand}")
    # Pick exact originator brand hit (first/latest entry matching brand name)
    chosen = next((h for h in hits if brand.lower() in (h.get("title") or "").lower()), hits[0])
    setid = chosen["setid"]
    time.sleep(0.2)
    xml_text = http_get_text(DM_XML_URL.format(setid=setid))
    meta_fp.write_text(json.dumps(chosen, indent=2), encoding="utf-8")
    xml_fp.write_text(xml_text, encoding="utf-8")
    time.sleep(0.2)
    return chosen, xml_text


def local_tag(tag: str) -> str:
    return tag.split("}", 1)[-1] if "}" in tag else tag


def clean_ws(text: str) -> str:
    return re.sub(r"\s+", " ", text).strip()


def parse_spl_sections(xml_text: str) -> dict[str, Any]:
    root = ET.fromstring(xml_text)

    eff_time = ""
    for ch in root:
        if local_tag(ch.tag) == "effectiveTime":
            eff_time = ch.attrib.get("value", "")
            break

    boxed_texts: list[str] = []
    warn_texts: list[str] = []
    warn_subtitles: list[str] = []
    adverse_texts: list[str] = []
    pharm_texts: list[str] = []
    full_text = clean_ws(" ".join(root.itertext()))

    for sec in root.iter():
        if local_tag(sec.tag) != "section":
            continue
        code_el = None
        title_el = None
        for ch in sec:
            lt = local_tag(ch.tag)
            if lt == "code":
                code_el = ch
            elif lt == "title":
                title_el = ch
        code = code_el.attrib.get("code", "") if code_el is not None else ""
        sec_text = clean_ws(" ".join(sec.itertext()))

        if code == LOINC_BOXED:
            boxed_texts.append(sec_text)
        elif code == LOINC_WARN_PREC:
            warn_texts.append(sec_text)
            # Extract direct subsection titles (5.1, 5.2, ...) inside Warnings and Precautions
            for comp in sec:
                if local_tag(comp.tag) == "component":
                    for subsec in comp:
                        if local_tag(subsec.tag) == "section":
                            for sch in subsec:
                                if local_tag(sch.tag) == "title":
                                    st = clean_ws(" ".join(sch.itertext()))
                                    if st:
                                        warn_subtitles.append(st)
        elif code == LOINC_ADVERSE:
            adverse_texts.append(sec_text)
        elif code in LOINC_CLIN_PHARM:
            pharm_texts.append(sec_text)

    return {
        "effective_time_raw": eff_time,
        "effective_date_iso": f"{eff_time[:4]}-{eff_time[4:6]}-{eff_time[6:8]}" if len(eff_time) >= 8 else eff_time,
        "boxed_text": " ".join(boxed_texts),
        "warn_text": " ".join(warn_texts),
        "warn_subtitles": warn_subtitles,
        "adverse_text": " ".join(adverse_texts),
        "pharm_text": " ".join(pharm_texts),
        "full_text": full_text,
    }


def has_pat(text: str, pattern: str) -> bool:
    return bool(re.search(pattern, text, flags=re.I))


def split_sentences(text: str) -> list[str]:
    """Split normalized SPL section text into concise sentence-level windows."""
    # Protect common abbreviations such as 'e.g.' from splitting mid-sentence
    protected = re.sub(r"\be\.g\.", "e_g_", text, flags=re.I)
    raw_sents = re.split(r"(?<=[.!?])\s+", protected)
    return [s.replace("e_g_", "e.g.").strip() for s in raw_sents if s.strip()]


def extract_window_matches(text: str, pattern: str, max_len: int = 380) -> list[str]:
    """Return deduplicated concise sentence matches strictly anchored within single sentences."""
    hits: list[str] = []
    seen: set[str] = set()
    for s in split_sentences(text):
        if len(s) > max_len:
            # Slice a concise 260-char window around the match if SPL flattened a paragraph
            m = re.search(pattern, s, flags=re.I)
            if not m:
                continue
            lo = max(0, m.start() - 60)
            hi = min(len(s), m.end() + 180)
            cand = s[lo:hi].strip()
        elif re.search(pattern, s, flags=re.I):
            cand = s
        else:
            continue
        key = cand.lower()
        if key not in seen:
            seen.add(key)
            hits.append(cand)
    return hits


def main() -> None:
    print("[Pillar 4] Auditing latest 2025-2026 originator FDA SPL XML labels from NIH DailyMed v2...")
    rows: list[dict[str, Any]] = []

    # Strictly scoped regexes verified against Boxed Warning text & Section 5 subsection headings
    PATTERNS = {
        "ild": r"\b(interstitial lung disease|pneumonitis|pulmonary toxicity)\b",
        "ocular": r"\b(ocular|keratopathy|keratitis|corneal|ophthalmic|visual acuity)\b",
        "scar": r"\b(skin reactions|severe cutaneous|stevens[- ]johnson|toxic epidermal necrolysis|sjs|ten|dermatologic)\b",
        "neuropathy": r"\b(peripheral neuropathy|neuropathy peripheral|motor neuropathy|sensory neuropathy|neurotoxicity)\b",
        "neutropenia": r"\b(neutropenia|febrile neutropenia|myelosuppression|hematologic toxicities)\b",
        "diarrhea": r"\b(severe diarrhea|diarrhea)\b",
        "hepatotox": r"\b(hepatotoxicity|nodular regenerative hyperplasia|hepatic failure|liver toxicity|hepatic)\b",
        "cardiotox": r"\b(left ventricular dysfunction|left ventricular ejection fraction|lvef|cardiac toxicity|cardiotoxicity|cardiomyopathy)\b",
        "hyperglycemia": r"\b(hyperglycemia|diabetic ketoacidosis)\b",
        "hemorrhage": r"\b(hemorrhage|bleeding)\b",
        "pml": r"\b(progressive multifocal leukoencephalopathy|pml)\b",
        "embryofetal": r"\b(embryo[- ]fetal toxicity|embryo[- ]fetal)\b",
    }

    for spec in ADC_LABELS:
        brand = spec["brand"]
        meta, xml_text = fetch_spl_meta_and_xml(brand)
        parsed = parse_spl_sections(xml_text)

        boxed = parsed["boxed_text"]
        warn_sub_joined = " | ".join(parsed["warn_subtitles"])
        warn_all = parsed["warn_text"]
        adv = parsed["adverse_text"]
        pharm = parsed["pharm_text"]
        full = parsed["full_text"]

        has_boxed = len(boxed.strip()) > 20
        has_rems = has_pat(boxed + " " + warn_sub_joined + " " + warn_all, r"\bREMS\b|Risk Evaluation and Mitigation Strategy")

        # Boxed Warning domain flags (strictly scoped to LOINC 34066-1!)
        bw_ild = has_pat(boxed, PATTERNS["ild"])
        bw_ocular = has_pat(boxed, PATTERNS["ocular"])
        bw_scar = has_pat(boxed, PATTERNS["scar"])
        bw_neuro = has_pat(boxed, PATTERNS["neuropathy"])
        bw_neut = has_pat(boxed, PATTERNS["neutropenia"])
        bw_diarr = has_pat(boxed, PATTERNS["diarrhea"])
        bw_hep = has_pat(boxed, PATTERNS["hepatotox"])
        bw_cardio = has_pat(boxed, PATTERNS["cardiotox"])
        bw_pml = has_pat(boxed, PATTERNS["pml"])
        bw_embryo = has_pat(boxed, PATTERNS["embryofetal"])

        # Section 5 Warnings & Precautions (strictly scoped to Section 5 subsection TITLES so incidental mentions never cause false positives!)
        w5_ild = has_pat(warn_sub_joined, PATTERNS["ild"])
        w5_ocular = has_pat(warn_sub_joined, PATTERNS["ocular"])
        w5_scar = has_pat(warn_sub_joined, PATTERNS["scar"])
        w5_neuro = has_pat(warn_sub_joined, PATTERNS["neuropathy"])
        w5_neut = has_pat(warn_sub_joined, PATTERNS["neutropenia"])
        w5_diarr = has_pat(warn_sub_joined, PATTERNS["diarrhea"])
        w5_hep = has_pat(warn_sub_joined, PATTERNS["hepatotox"])
        w5_cardio = has_pat(warn_sub_joined, PATTERNS["cardiotox"])
        w5_hyperglyc = has_pat(warn_sub_joined, PATTERNS["hyperglycemia"])
        w5_hem = has_pat(warn_sub_joined, PATTERNS["hemorrhage"])
        w5_pml = has_pat(warn_sub_joined, PATTERNS["pml"])

        # Section 6 Adverse Reactions presence (LOINC 34084-4)
        s6_ild = has_pat(adv, PATTERNS["ild"])
        s6_ocular = has_pat(adv, PATTERNS["ocular"])
        s6_scar = has_pat(adv, r"\b(stevens[- ]johnson|toxic epidermal necrolysis|rash|pruritus|dermatitis|skin reactions)\b")
        s6_neuro = has_pat(adv, PATTERNS["neuropathy"])
        s6_neut = has_pat(adv, PATTERNS["neutropenia"])
        s6_diarr = has_pat(adv, PATTERNS["diarrhea"])
        s6_hep = has_pat(adv, r"\b(hepatotoxicity|transaminases|aminotransferase|alt|ast|bilirubin|thrombocytopenia|platelet)\b")
        s6_cardio = has_pat(adv, PATTERNS["cardiotox"])

        # Strictly sentence-anchored monitoring extraction separating:
        #   (A) Mandatory Scheduled Monitoring (explicit baseline/cycle/interval cadence)
        #   (B) Clinical / As-Indicated Monitoring (no fixed dosing-cycle schedule)
        bw_w5_text = f"{boxed} {warn_all}".strip()
        w5_pharm_text = f"{warn_all} {pharm}".strip()

        # (A1) Mandatory Scheduled Ophthalmic Exams (baseline + fixed cycle cadence)
        ophth_hits = extract_window_matches(
            bw_w5_text,
            r"(?:conduct\s+(?:an\s+)?ophthalmic\s+exams?|slit\s*lamp\s+exam(?:ination)?)\b[^.]{0,180}\b(?:every\s+\d+\s+cycles|every\s+other\s+cycle|every\s+cycle|before\s+each\s+dose|prior\s+to\s+each\s+dose)",
        )
        mon_ophthalmic = bool(ophth_hits)

        # (A2) Mandatory Scheduled LVEF Assessment (baseline + regular intervals / q3 months)
        lvef_hits = extract_window_matches(
            bw_w5_text,
            r"^Assess\s+(?:left\s+ventricular\s+ejection\s+fraction\s*\(LVEF\)|LVEF)\s+prior\s+to\s+initiation\b[^.]{0,160}\b(?:regular\s+intervals|every\s+three\s+months)",
        ) or extract_window_matches(
            bw_w5_text,
            r"\bassess\s+(?:left\s+ventricular\s+ejection\s+fraction\s*\(lvef\)|lvef)\s+prior\s+to\s+initiation\b[^.]{0,160}\b(?:regular\s+intervals|every\s+three\s+months)",
        )
        mon_lvef = bool(lvef_hits)

        # (A3) Mandatory Scheduled Pre-Dose Liver Enzymes/Bilirubin & Platelets (explicit prior to each dose)
        sched_liv_hits = extract_window_matches(
            bw_w5_text,
            r"\bmonitor\s+serum\s+transaminases\s+and\s+bilirubin\s+prior\s+to\s+(?:initiation[^.]{0,60}and\s+prior\s+to\s+)?each\b",
        )
        sched_plt_hits = extract_window_matches(
            bw_w5_text,
            r"\bmonitor\s+platelet\s+counts\s+prior\s+to\s+(?:initiation[^.]{0,60}and\s+prior\s+to\s+)?each\b",
        )
        mon_sched_liver_platelets = bool(sched_liv_hits or sched_plt_hits)

        # (A4) Mandatory Scheduled Pre-Dose CBC (explicit prior to each dose)
        sched_cbc_hits = extract_window_matches(
            bw_w5_text,
            r"^Monitor\s+complete\s+blood\s+counts?\s+(?:prior\s+to\s+initiation[^.]{0,50}and\s+)?prior\s+to\s+each\s+dose\b",
        ) or extract_window_matches(
            bw_w5_text,
            r"\bmonitor\s+complete\s+blood\s+counts?\s+(?:prior\s+to\s+initiation[^.]{0,50}and\s+)?prior\s+to\s+each\s+dose\b",
        )
        mon_sched_cbc = bool(sched_cbc_hits)

        # (B1) Clinical / As-Indicated Blood Glucose Monitoring (NO fixed prior-to-each-dose schedule)
        clin_gluc_hits = extract_window_matches(
            warn_all,
            r"\b(?:closely\s+)?monitor\s+(?:blood|serum)\s+glucose\b[^.]{0,180}",
        )
        gluc_withhold_hits = extract_window_matches(
            warn_all,
            r"\bblood\s+glucose\b[^.]{0,80}>\s*250\s*mg/dL",
        )
        clin_gluc_combined = clin_gluc_hits[:1] + [s for s in gluc_withhold_hits[:1] if s not in clin_gluc_hits[:1]]
        clin_mon_blood_glucose = bool(clin_gluc_hits)

        # (B2) Clinical / Unscheduled Liver Enzymes & Bilirubin Monitoring (no fixed cadence)
        clin_liv_hits = extract_window_matches(
            warn_all,
            r"^Monitor\s+liver\s+enzymes\s+and\s+bilirubin(?:\s+level)?\.$",
        ) or extract_window_matches(
            warn_all,
            r"\bmonitor\s+liver\s+enzymes\s+and\s+bilirubin(?:\s+level)?\.",
        )
        clin_mon_liver_unscheduled = bool(clin_liv_hits) and not mon_sched_liver_platelets

        # (B3) Clinical Pharmacogenomic Alert: UGT1A1*28 (Section 5.5 clinical monitoring, no mandatory pre-tx genotyping)
        ugt_hits = extract_window_matches(
            w5_pharm_text,
            r"^Closely\s+monitor\s+patients\s+with\s+known\s+reduced\s+UGT1A1\s+activity\b",
        ) or extract_window_matches(
            w5_pharm_text,
            r"\bUGT1A1\s*\*\s*28\s+allele\s+are\s+at\s+increased\s+risk\b",
        )
        clin_mon_ugt1a1_pgx = bool(ugt_hits)

        # Assemble verbatim XML excerpts for full auditability in dailymed_label_audit_adc.csv
        sched_excerpts = ophth_hits[:1] + lvef_hits[:1] + sched_liv_hits[:1] + sched_plt_hits[:1] + sched_cbc_hits[:1]
        clin_excerpts = ugt_hits[:1] + clin_gluc_combined[:2] + clin_liv_hits[:1]

        # Clean tier string per domain: BOXED > WARN_SEC5 > ADVERSE_SEC6 > ABSENT
        def tier(bw: bool, w5: bool, s6: bool) -> str:
            if bw:
                return "BOXED_WARNING"
            if w5:
                return "WARNING_SEC5"
            if s6:
                return "ADVERSE_SEC6_ONLY"
            return "ABSENT"

        rows.append(
            {
                "brand_name": brand,
                "drug_short": spec["drug_short"],
                "generic_name": spec["generic"],
                "payload_class": spec["payload_class"],
                "target": spec["target"],
                "dailymed_setid": meta.get("setid", ""),
                "published_date": meta.get("published_date", ""),
                "spl_effective_date": parsed["effective_date_iso"],
                "has_boxed_warning": has_boxed,
                "has_rems": has_rems,
                "bw_ild_pneumonitis": bw_ild,
                "bw_ocular_keratopathy": bw_ocular,
                "bw_severe_cutaneous": bw_scar,
                "bw_peripheral_neuropathy": bw_neuro,
                "bw_neutropenia_fn": bw_neut,
                "bw_severe_diarrhea": bw_diarr,
                "bw_hepatotoxicity": bw_hep,
                "bw_cardiotoxicity_lvef": bw_cardio,
                "bw_pml": bw_pml,
                "bw_embryofetal": bw_embryo,
                "w5_ild_pneumonitis": w5_ild,
                "w5_ocular_keratopathy": w5_ocular,
                "w5_severe_cutaneous": w5_scar,
                "w5_peripheral_neuropathy": w5_neuro,
                "w5_neutropenia_fn": w5_neut,
                "w5_severe_diarrhea": w5_diarr,
                "w5_hepatotoxicity": w5_hep,
                "w5_cardiotoxicity_lvef": w5_cardio,
                "w5_hyperglycemia": w5_hyperglyc,
                "w5_hemorrhage": w5_hem,
                "w5_pml": w5_pml,
                "tier_ild_pneumonitis": tier(bw_ild, w5_ild, s6_ild),
                "tier_ocular_keratopathy": tier(bw_ocular, w5_ocular, s6_ocular),
                "tier_severe_cutaneous": tier(bw_scar, w5_scar, s6_scar),
                "tier_peripheral_neuropathy": tier(bw_neuro, w5_neuro, s6_neuro),
                "tier_neutropenia_fn": tier(bw_neut, w5_neut, s6_neut),
                "tier_severe_diarrhea": tier(bw_diarr, w5_diarr, s6_diarr),
                "tier_hepatotoxicity": tier(bw_hep, w5_hep, s6_hep),
                "tier_cardiotoxicity_lvef": tier(bw_cardio, w5_cardio, s6_cardio),
                "mon_precycle_ophthalmic": mon_ophthalmic,
                "mon_lvef": mon_lvef,
                "mon_sched_liver_platelets": mon_sched_liver_platelets,
                "mon_sched_cbc": mon_sched_cbc,
                "clin_mon_ugt1a1_pgx": clin_mon_ugt1a1_pgx,
                "clin_mon_blood_glucose": clin_mon_blood_glucose,
                "clin_mon_liver_unscheduled": clin_mon_liver_unscheduled,
                "sched_monitoring_excerpt": " | ".join(sched_excerpts)[:500],
                "clin_monitoring_excerpt": " | ".join(clin_excerpts)[:500],
                "boxed_warning_excerpt": boxed[:320],
                "sec5_subsection_titles": warn_sub_joined,
            }
        )

    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "dailymed_label_audit_adc.csv", index=False)

    print(f"[Pillar 4] DONE! Audited {len(df)} latest originator FDA labels.")
    print("\n=== BOXED WARNING & SECTION 5 TIER MATRIX ===")
    tcols = [
        "drug_short", "spl_effective_date", "has_boxed_warning", "has_rems",
        "tier_ild_pneumonitis", "tier_ocular_keratopathy", "tier_severe_cutaneous",
        "tier_peripheral_neuropathy", "tier_neutropenia_fn", "tier_severe_diarrhea",
        "tier_hepatotoxicity", "tier_cardiotoxicity_lvef",
    ]
    print(df[tcols].to_string(index=False))

    print("\n=== VERBATIM BOXED WARNING EXCERPTS & SEC 5 SUBSECTION TITLES (FOR 0-FP/0-FN AUDIT) ===")
    for _, r in df.iterrows():
        print(f"\n[{r['brand_name']} / {r['drug_short']}] setid={r['dailymed_setid']} eff={r['spl_effective_date']} REMS={r['has_rems']}")
        print(f"  BOXED ({r['has_boxed_warning']}): {r['boxed_warning_excerpt']}")
        print(f"  SEC 5: {r['sec5_subsection_titles']}")
        print(
            f"  SCHED_MON: ophth={r['mon_precycle_ophthalmic']} lvef={r['mon_lvef']} "
            f"liv_plt={r['mon_sched_liver_platelets']} cbc={r['mon_sched_cbc']}"
        )
        print(
            f"  CLIN_MON:  ugt1a1={r['clin_mon_ugt1a1_pgx']} gluc={r['clin_mon_blood_glucose']} "
            f"liv_unsched={r['clin_mon_liver_unscheduled']}"
        )
        print(f"  SCHED_XML: {r['sched_monitoring_excerpt']}")
        print(f"  CLIN_XML:  {r['clin_monitoring_excerpt']}")


if __name__ == "__main__":
    main()
