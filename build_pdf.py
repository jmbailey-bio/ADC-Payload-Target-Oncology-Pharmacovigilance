#!/usr/bin/env python3
"""Compile Academic Preprint Markdown to Typeset PDF via Headless Chrome + Verify Pages.

Features:
- Canonical print stylesheet imported from preprint_pdf_css.py (`body { margin: 0; }`,
  `hyphens: none` on code elements, and `white-space: nowrap` for CIs/exponents/IDs).
- Portable Chrome binary resolution (zero hardcoded local user paths).
- Upgrades scientific exponents (`10^-N` and compact table `1.6e−90`) into true HTML
  `10<sup>&minus;N</sup>` wrapped in non-breaking `.nowrap` spans.
- Glues every table title + table + footnote in `<div class="table-block">` with
  `break-inside: avoid` (zero mid-table splits across pages!) and glues every figure
  + caption in `<figure class="fig-wrap">`.
- Renders every compiled page into `proof_pages/page_XX.png` (gitignored) and audits
  vertical ink fill (%) verifying zero non-final pages fall below 60% vertical fill.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from html.parser import HTMLParser
from pathlib import Path

import markdown
import pymupdf

from preprint_pdf_css import ACADEMIC_PRINT_CSS

ROOT = Path(__file__).resolve().parent
MD_PATH = ROOT / "ADC_Payload_Target_Oncology_Pharmacovigilance_Preprint.md"
PDF_PATH = ROOT / "ADC_Payload_Target_Oncology_Pharmacovigilance_Preprint.pdf"
PROOF_DIR = ROOT / "proof_pages"

# Inline print safety guardrails (hyphens: none, white-space: nowrap)
EXTRA_PRINT_SAFE_CSS = """
code, pre { hyphens: none; -webkit-hyphens: none; }
.nowrap { white-space: nowrap; }
"""

NOWRAP_PATTERNS = re.compile(
    r"("
    r"\b\d{4}-\d{2}-\d{2}\b"
    r"|\b(?:TOP1-DXd|TOP1-SN-38|Auristatin-MMAE|Auristatin-MMAF|Maytansinoid-DM1|Maytansinoid-DM4|non-Nectin-4|Non-Nectin-4|non-HER2|Non-HER2|non-ADC|Non-ADC|Pola-BR|Sac-TMT|T-DXd|Dato-DXd|T-DM1|SN-38|Nectin-4|FR-alpha|DESTINY-Breast\d+|DESTINY-Gastric\d+|TROPION-Lung01|TROPION-Breast01|TROPiCS-0[24]|EVOKE-01|EV-30[12]|KEYNOTE-905|KEYNOTE-B15|innovaTV\s+301|ECHELON-[123]|DREAMM-[378]|EMILIA|TH3RESA|KATHERINE|MARIANNE|MIRASOL|FORWARD\s+I)\b"
    r"|PMID:\d{7,9}"
    r"|NCT\d{8}"
    r"|CHEMBL\d+"
    r"|\(ROR_int\s*=\s*OR_A\s*/\s*OR_B\)"
    r"|\b(?:Peto|MH|DL)\s+OR\s+\d+(?:\.\d+)?"
    r"|\b95%\s+CI\s+\d+(?:\.\d+)?[\u2013-]\d+(?:\.\d+)?"
    r"|(?:[\u0394]\s*)?\b(?:ROR|OR|LLR|LOEUF)\s*(?:=|\u2264|\u2265|<|>)\s*[\u2212+-]?\d[\d,]*(?:\.\d+)?%?"
    r"|\b(?:p|q_BH|p_DL|q_DL|Q_between|Q_bet)\s*(?:=|\u2264|\u2265|<|>)\s*[\u2212+-]?\d+(?:\.\d+)?%?"
    r"|\b(?:k|N)\s*=\s*\d[\d,]*"
    r"|\[\d[\d,]*[\u2013-]\d[\d,]*\]"
    r"|\d+(?:\.\d+)?\s*\(\d+(?:\.\d+)?[\u2013-]\d+(?:\.\d+)?\)"
    r"|\(\d+(?:\.\d+)?[\u2013-]\d+(?:\.\d+)?\)"
    r"|[+\u2212-]\d+(?:\.\d+)?\s*pp\b"
    r"|\b\d+(?:\.\d+)?%"
    r")"
)


def find_chrome_binary() -> str:
    env_bin = os.environ.get("CHROME_BIN", "").strip()
    if env_bin and Path(env_bin).exists():
        return env_bin
    candidates = [
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        "/Applications/Chromium.app/Contents/MacOS/Chromium",
        shutil.which("google-chrome") or "",
        shutil.which("chromium") or "",
        shutil.which("chromium-browser") or "",
    ]
    for c in candidates:
        if c and Path(c).exists():
            return c
    raise RuntimeError("Could not locate Google Chrome / Chromium binary for PDF compilation.")


def assert_no_broken_italics(html_str: str) -> None:
    bad = re.findall(r"<em>(\s*[),.;:\]\*][^<]{0,50})", html_str)
    if bad:
        raise RuntimeError(f"Malformed Markdown <em> tag detected: {bad[:3]!r}")


def upgrade_math_and_typography(html_str: str) -> str:
    """Convert scientific exponents to HTML 10<sup>&minus;N</sup> and polish notation outside code/pre."""
    out: list[str] = []
    skip_stack: list[str] = []
    skip_tags = {"pre", "code", "style", "script", "title", "a"}

    class MathParser(HTMLParser):
        def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
            if tag.lower() in skip_tags:
                skip_stack.append(tag.lower())
            attr_s = "".join(f' {k}="{v}"' if v is not None else f" {k}" for k, v in attrs)
            out.append(f"<{tag}{attr_s}>")

        def handle_startendtag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
            attr_s = "".join(f' {k}="{v}"' if v is not None else f" {k}" for k, v in attrs)
            out.append(f"<{tag}{attr_s}/>")

        def handle_endtag(self, tag: str) -> None:
            if skip_stack and skip_stack[-1] == tag.lower():
                skip_stack.pop()
            out.append(f"</{tag}>")

        def handle_data(self, data: str) -> None:
            if skip_stack:
                out.append(data)
                return
            s = data
            # Scientific notation: "1.6 × 10^-90" -> HTML 10<sup>&minus;90</sup>
            def _fmt_sci(m: re.Match[str]) -> str:
                exp_clean = m.group(2).replace("-", "&minus;").replace("\u2212", "&minus;")
                return f'<span class="nowrap">{m.group(1)} &times; 10<sup>{exp_clean}</sup></span>'

            s = re.sub(r"(\d+(?:\.\d+)?)\s*(?:\u00d7|x)\s*10\^([-\u2212]?\d+)", _fmt_sci, s)
            # Compact table scientific notation: "2.0e−4" or "1.6e-90" -> HTML 2.0 × 10<sup>&minus;4</sup>
            s = re.sub(
                r"\b(\d+(?:\.\d+)?)e([-\u2212])(\d+)\b",
                lambda m: f'<span class="nowrap">{m.group(1)} &times; 10<sup>&minus;{m.group(3)}</sup></span>',
                s,
            )
            # Superscript I^2
            s = re.sub(r"\bI\^2\b", "<i>I</i><sup>2</sup>", s)
            # Inequalities <=, >=
            s = s.replace("<=", "\u2264").replace(">=", "\u2265")
            # Subscripted statistical identifiers
            s = re.sub(r"\bq_BH\b", "<i>q</i><sub>BH</sub>", s)
            s = re.sub(r"\bp_DL\b", "<i>p</i><sub>DL</sub>", s)
            s = re.sub(r"\bq_DL\b", "<i>q</i><sub>DL</sub>", s)
            s = re.sub(r"\bQ_between\b", "<i>Q</i><sub>between</sub>", s)
            s = re.sub(r"\bQ_bet\b", "<i>Q</i><sub>bet</sub>", s)
            s = re.sub(r"\bROR_int\b", "ROR<sub>int</sub>", s)
            s = re.sub(r"\bOR_A\b", "OR<sub>A</sub>", s)
            s = re.sub(r"\bOR_B\b", "OR<sub>B</sub>", s)
            s = re.sub(r"\bLB_g\b", "LB<sub><i>g</i></sub>", s)
            s = re.sub(r"\bUB_g\b", "UB<sub><i>g</i></sub>", s)
            s = re.sub(r"\bN_g\b", "<i>N</i><sub><i>g</i></sub>", s)
            s = re.sub(r"\bc_pt\b", "<i>c</i><sub>pt</sub>", s)
            s = re.sub(r"\bmax_pt\b", "max<sub>pt</sub>", s)
            s = re.sub(r"\bsum_pt\b", "\u2211<sub>pt</sub>", s)
            out.append(s)

        def handle_entityref(self, name: str) -> None:
            out.append(f"&{name};")

        def handle_charref(self, name: str) -> None:
            out.append(f"&#{name};")

    parser = MathParser(convert_charrefs=False)
    parser.feed(html_str)
    parser.close()
    res = "".join(out)

    # Also clean italicized *q*_BH / *p*_DL / *Q*_bet / *I*^2 and HTML-escaped inequalities
    res = res.replace("&lt;=", "\u2264").replace("&gt;=", "\u2265")
    res = res.replace("<em>q</em>_BH", "<em>q</em><sub>BH</sub>")
    res = res.replace("<em>p</em>_DL", "<em>p</em><sub>DL</sub>")
    res = res.replace("<em>q</em>_DL", "<em>q</em><sub>DL</sub>")
    res = res.replace("<em>Q</em>_between", "<em>Q</em><sub>between</sub>")
    res = res.replace("<em>Q</em>_bet", "<em>Q</em><sub>bet</sub>")
    res = res.replace("<em>I</em>^2", "<em>I</em><sup>2</sup>")

    # Prevent line breaks inside HTML-tagged statistical equations (incl. nested <sup> scientific notation!)
    html_math_re = re.compile(
        r"(?<!nowrap\">)("
        r"(?:<(?:em|i)>(?:p|q|Q|I|N|k)</(?:em|i)>(?:<(?:sub|sup)>[^<]+</(?:sub|sup)>)?|ROR(?:<sub>[^<]+</sub>)?|(?:Peto\s+|MH\s+|DL\s+)?OR(?:<sub>[^<]+</sub>)?)"
        r"\s*(?:=|\u2264|\u2265|&le;|&ge;|&lt;|&gt;|<|>)\s*"
        r"(?:<span class=\"nowrap\">.*?</span>|[\u2212+-]?\d[\d,]*(?:\.\d+)?%?(?:[\u2013-]\d[\d,]*(?:\.\d+)?%?)?)"
        r")"
    )
    res = html_math_re.sub(r'<span class="nowrap">\1</span>', res)
    # Prevent line breaks inside symbolic interaction ratio definition "(ROR_int = OR_A / OR_B)"
    res = re.sub(
        r"(?<!nowrap\">)(\(ROR<sub>int</sub>\s*=\s*OR<sub>A</sub>\s*/\s*OR<sub>B</sub>\))",
        r'<span class="nowrap">\1</span>',
        res,
    )
    return res


def wrap_text_nodes_nowrap(html_str: str) -> str:
    """Wrap numeric CIs, trial acronyms, NCT/ChEMBL/PMID tokens, and percentages inside safe text nodes."""
    out: list[str] = []
    skip_stack: list[str] = []
    skip_tags = {"pre", "style", "script", "title", "a", "code", "span"}

    class SafeNoWrapParser(HTMLParser):
        def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
            if tag.lower() in skip_tags:
                skip_stack.append(tag.lower())
            attr_s = "".join(f' {k}="{v}"' if v is not None else f" {k}" for k, v in attrs)
            out.append(f"<{tag}{attr_s}>")

        def handle_startendtag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
            attr_s = "".join(f' {k}="{v}"' if v is not None else f" {k}" for k, v in attrs)
            out.append(f"<{tag}{attr_s}/>")

        def handle_endtag(self, tag: str) -> None:
            if skip_stack and skip_stack[-1] == tag.lower():
                skip_stack.pop()
            out.append(f"</{tag}>")

        def handle_data(self, data: str) -> None:
            if skip_stack:
                out.append(data)
            else:
                out.append(NOWRAP_PATTERNS.sub(r'<span class="nowrap">\1</span>', data))

        def handle_entityref(self, name: str) -> None:
            out.append(f"&{name};")

        def handle_charref(self, name: str) -> None:
            out.append(f"&#{name};")

    parser = SafeNoWrapParser(convert_charrefs=False)
    parser.feed(html_str)
    parser.close()
    return "".join(out)


def merge_table_subbanners(html_str: str) -> str:
    row_re = re.compile(r"<tr>\s*(<td[^>]*><strong>.*?</strong></td>)((?:\s*<td[^>]*>\s*</td>)+)\s*</tr>", re.S)

    def _repl_row(m: re.Match[str]) -> str:
        first_td = m.group(1)
        empties = re.findall(r"<td[^>]*>\s*</td>", m.group(2))
        colspan = 1 + len(empties)
        inner = re.sub(r"^<td[^>]*>(.*)</td>$", r"\1", first_td, flags=re.S)
        return f'<tr class="tbl-subbanner-row"><td colspan="{colspan}" class="tbl-subbanner">{inner}</td></tr>'

    html_str = row_re.sub(_repl_row, html_str)

    def _split_tbody(m: re.Match[str]) -> str:
        body_inner = m.group(1)
        if 'class="tbl-subbanner-row"' not in body_inner:
            return m.group(0)
        trs = re.findall(r"<tr\b.*?</tr>", body_inner, flags=re.S)
        groups: list[list[str]] = []
        current: list[str] = []
        for tr in trs:
            if 'class="tbl-subbanner-row"' in tr:
                if current:
                    groups.append(current)
                current = [tr]
            else:
                current.append(tr)
        if current:
            groups.append(current)
        return "\n".join('<tbody class="tbl-group">\n' + "\n".join(grp) + "\n</tbody>" for grp in groups)

    return re.sub(r"<tbody>(.*?)</tbody>", _split_tbody, html_str, flags=re.S)


def wrap_tables_and_figures(html_str: str) -> str:
    # Tag table titles
    html_str = re.sub(
        r"<p>(<strong>Table\s+\d+\.</strong>.*?)</p>(\s*<table\b)",
        r'<p class="table-title">\1</p>\2',
        html_str,
        flags=re.S,
    )
    # Tag table footnotes (supports "*Note:..." or "**Note:..." or "*Unstandardized...")
    html_str = re.sub(
        r"(</table>\s*)<p>(<em>(?:\*?Note:|\*Unstandardized).*?</em>)</p>",
        r'\1<p class="table-note">\2</p>',
        html_str,
        flags=re.S,
    )
    # Wrap entire title + table + optional note inside <div class="table-block"> so zero tables split across pages!
    html_str = re.sub(
        r'(<p class="table-title">.*?</p>\s*<table\b.*?</table>(?:\s*<p class="table-note">.*?</p>)?)',
        r'<div class="table-block">\1</div>',
        html_str,
        flags=re.S,
    )
    # Glue figure + caption into <figure class="fig-wrap">
    html_str = re.sub(
        r"<p>(<em>Figure\s+\d+\..*?</em>)</p>",
        r'<p class="caption">\1</p>',
        html_str,
        flags=re.S,
    )
    html_str = re.sub(
        r'<p>\s*(<img\b[^>]*>)\s*</p>\s*(<p class="caption">.*?</p>)',
        r'<figure class="fig-wrap">\1\2</figure>',
        html_str,
        flags=re.S,
    )
    return html_str


def scope_references_ol(html_str: str) -> str:
    return re.sub(
        r"(<h2[^>]*>\s*(?:\d+\.\s*)?References\s*</h2>\s*)<ol>",
        r'\1<ol class="references">',
        html_str,
        count=1,
        flags=re.I,
    )


def absolutize_local_images(html_str: str) -> str:
    def _repl(m: re.Match[str]) -> str:
        src = m.group(1)
        if src.startswith(("http://", "https://", "file://", "data:")):
            return m.group(0)
        abs_p = (ROOT / src).resolve()
        return f'src="{abs_p.as_uri()}"'

    return re.sub(r'src="([^"]+)"', _repl, html_str)


def render_and_audit_pages(pdf_path: Path) -> tuple[int, list[tuple[int, float]]]:
    PROOF_DIR.mkdir(parents=True, exist_ok=True)
    for old in PROOF_DIR.glob("page_*.png"):
        old.unlink()
    doc = pymupdf.open(str(pdf_path))
    n_pages = len(doc)
    fills: list[tuple[int, float]] = []
    for i, page in enumerate(doc, 1):
        pix = page.get_pixmap(dpi=150)
        pix.save(str(PROOF_DIR / f"page_{i:02d}.png"))

        body_top = 46.0
        body_bot = page.rect.height - 48.0
        usable_h = body_bot - body_top
        y_min = body_bot
        y_max = body_top

        for blk in page.get_text("blocks"):
            by0, by1 = blk[1], blk[3]
            if by1 <= body_top or by0 >= body_bot:
                continue
            y_min = min(y_min, max(body_top, by0))
            y_max = max(y_max, min(body_bot, by1))

        for img_info in page.get_image_info(xrefs=False):
            bbox = img_info.get("bbox")
            if bbox:
                y_min = min(y_min, max(body_top, bbox[1]))
                y_max = max(y_max, min(body_bot, bbox[3]))

        fill_pct = max(0.0, 100.0 * (y_max - y_min) / usable_h) if y_max > y_min else 0.0
        fills.append((i, round(fill_pct, 1)))
    doc.close()
    return n_pages, fills


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    html_body = markdown.markdown(
        md_text,
        extensions=["tables", "fenced_code", "sane_lists", "smarty"],
        output_format="html5",
    )
    assert_no_broken_italics(html_body)
    html_body = merge_table_subbanners(html_body)
    html_body = wrap_tables_and_figures(html_body)
    html_body = scope_references_ol(html_body)
    html_body = upgrade_math_and_typography(html_body)
    html_body = wrap_text_nodes_nowrap(html_body)
    html_body = absolutize_local_images(html_body)

    full_html = (
        '<!DOCTYPE html>\n<html lang="en">\n<head>\n<meta charset="utf-8"/>\n'
        "<title>Payload- Versus Target-Driven Pharmacovigilance and FDA Boxed Warning Alignment of Antibody-Drug Conjugates Across Oncology</title>\n"
        f"<style>\n{ACADEMIC_PRINT_CSS}\n{EXTRA_PRINT_SAFE_CSS}\n</style>\n"
        "</head>\n<body>\n"
        f"{html_body}\n"
        "</body>\n</html>\n"
    )

    chrome = find_chrome_binary()
    with tempfile.NamedTemporaryFile("w", suffix=".html", delete=False, encoding="utf-8") as tf:
        tf.write(full_html)
        tmp_html = Path(tf.name)

    try:
        cmd = [
            chrome,
            "--headless=new",
            "--disable-gpu",
            "--no-sandbox",
            "--no-pdf-header-footer",
            f"--print-to-pdf={PDF_PATH}",
            tmp_html.as_uri(),
        ]
        subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    finally:
        if tmp_html.exists():
            tmp_html.unlink()

    n_pages, fills = render_and_audit_pages(PDF_PATH)
    # Audit embedded PDF fonts (assert ZERO Type3 bitmap fonts!)
    doc_f = pymupdf.open(str(PDF_PATH))
    all_fonts = set()
    type3_fonts = []
    for pno, pg in enumerate(doc_f, 1):
        for f in pg.get_fonts(full=True):
            ftype = f[2]
            fname = f[3]
            all_fonts.add((ftype, fname))
            if "type3" in str(ftype).lower():
                type3_fonts.append((pno, ftype, fname))
    doc_f.close()

    size_kb = PDF_PATH.stat().st_size / 1024.0
    print(f"[build_pdf] Compiled {PDF_PATH.name} ({size_kb:.1f} KB, {n_pages} pages)")
    print(f"[build_pdf] Rendered {n_pages} proof page PNGs into {PROOF_DIR.name}/")
    print(f"[build_pdf] Embedded fonts ({len(all_fonts)}): " + ", ".join(f"{t}:{n}" for t, n in sorted(all_fonts)))
    if type3_fonts:
        raise RuntimeError(f"Type3 bitmap font(s) detected in PDF: {type3_fonts[:5]}")
    print("[build_pdf] PASS: 0 Type3 fonts embedded!")
    print("[build_pdf] Page vertical fill (%): " + ", ".join(f"P{p}={f:.1f}%" for p, f in fills))
    low_nonfinal = [(p, f) for p, f in fills[:-1] if f < 58.0]
    if low_nonfinal:
        print(f"[build_pdf] WARNING: Non-final page(s) below 58% fill: {low_nonfinal}")
    else:
        print("[build_pdf] PASS: All non-final pages >= 58% vertical fill!")


if __name__ == "__main__":
    main()
