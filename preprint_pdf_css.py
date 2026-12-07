"""Canonical Academic Preprint PDF CSS & Typography Helpers.

Single consolidated print stylesheet for Headless Chrome PDF rendering:
- Zero default browser body margin (`body { margin: 0; }`) so `@page` controls margins cleanly
- Non-breaking mathematical intervals, exponents, p-values, and trial acronyms (`white-space: nowrap`)
- Unbroken inline code tokens (`hyphens: none`)
- Keep-together tables, subgroup blocks, table titles/notes, and glued figure+caption blocks
"""

from __future__ import annotations

UNICODE_MINUS = "\u2212"
EN_DASH = "\u2013"

ACADEMIC_PRINT_CSS = """
@page {
  size: letter;
  margin: 0.68in 0.64in 0.70in 0.64in;
  @top-left {
    content: "Bailey \u2014 Payload- vs. Target-Driven ADC Oncology Pharmacovigilance";
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 7.5pt;
    color: #64748b;
  }
  @bottom-center {
    content: counter(page);
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 8.5pt;
    color: #555;
  }
}
@page :first {
  @top-left {
    content: none;
  }
}
body {
  margin: 0;
  font-family: Georgia, "Times New Roman", serif;
  font-size: 9.35pt;
  line-height: 1.42;
  color: #1a1a1a;
  text-align: left;
}
h1, h2, h3, h4 {
  font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
  break-after: avoid;
  page-break-after: avoid;
}
h1 {
  font-size: 13.8pt;
  line-height: 1.24;
  color: #111827;
  margin-top: 0;
  margin-bottom: 8px;
  border-bottom: 1.5px solid #1e3a8a;
  padding-bottom: 7px;
}
h2 {
  font-size: 11.0pt;
  color: #1e3a8a;
  margin-top: 13px;
  margin-bottom: 4px;
  border-bottom: 0.6px solid #cbd5e1;
  padding-bottom: 2px;
}
h3 {
  font-size: 9.8pt;
  color: #111827;
  margin-top: 10px;
  margin-bottom: 3.5px;
}
p {
  orphans: 3;
  widows: 3;
  margin: 4px 0 6px 0;
}
a {
  color: #1e3a8a;
  text-decoration: none;
}
blockquote {
  margin: 7px 0 9px 0;
  padding: 6px 10px;
  background: #f8fafc;
  border-left: 3px solid #1e3a8a;
  font-size: 8.65pt;
  line-height: 1.38;
  color: #1e293b;
  break-inside: avoid;
  page-break-inside: avoid;
}
blockquote ul {
  margin: 4px 0 2px 0;
  padding-left: 16px;
}
blockquote li {
  margin-bottom: 3px;
}
hr {
  border: 0;
  border-top: 0.6px solid #cbd5e1;
  margin: 7px 0;
}
p.leadin {
  break-after: avoid;
  page-break-after: avoid;
  break-inside: avoid;
  page-break-inside: avoid;
}
div.table-block {
  break-inside: avoid;
  page-break-inside: avoid;
  margin: 8px 0 10px 0;
}
p.table-title {
  font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
  font-size: 8.4pt;
  line-height: 1.28;
  color: #0f172a;
  margin: 0 0 3px 0;
  break-after: avoid;
  page-break-after: avoid;
}
p.table-note {
  font-size: 7.75pt;
  line-height: 1.30;
  color: #374151;
  margin: 2px 0 0 0;
  break-before: avoid;
  page-break-before: avoid;
}
code, pre {
  font-family: Menlo, Consolas, "Courier New", monospace;
  font-size: 0.83em;
  padding: 0 1.5pt;
  background: #f8fafc;
  border-radius: 2px;
  hyphens: none;
  -webkit-hyphens: none;
  word-break: break-word;
}
pre {
  padding: 6px 8px;
  border: 0.6px solid #cbd5e1;
  font-size: 7.45pt;
  white-space: pre-wrap;
  overflow-x: hidden;
  break-inside: avoid;
  page-break-inside: avoid;
}
.nowrap {
  white-space: nowrap;
}
table {
  width: 100%;
  border-collapse: collapse;
  font-size: 6.95pt;
  line-height: 1.20;
  margin: 2px 0 3px 0;
  break-inside: avoid;
  page-break-inside: avoid;
}
table.multi-table {
  break-inside: auto;
  page-break-inside: auto;
}
thead {
  display: table-header-group;
}
tbody.tbl-group {
  break-inside: avoid;
  page-break-inside: avoid;
}
tr {
  break-inside: avoid;
  page-break-inside: avoid;
}
th, td {
  border: 0.7px solid #cbd5e1;
  padding: 1.7px 3.0px;
  vertical-align: top;
}
th {
  background: #eff6ff;
  color: #1e3a8a;
  font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
  font-weight: 600;
  text-align: left;
}
th[style*="text-align: right"], td[style*="text-align: right"],
th[style*="text-align: center"], td[style*="text-align: center"] {
  font-variant-numeric: tabular-nums;
}
td.tbl-subbanner {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
  font-size: 7.15pt;
  padding: 2.6px 4.2px;
  break-after: avoid;
  page-break-after: avoid;
}
tr.tbl-subbanner-row {
  break-after: avoid;
  page-break-after: avoid;
}
figure.fig-wrap {
  margin: 7px 0 9px 0;
  padding: 0;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.fig-wrap img {
  max-width: 100%;
  max-height: 7.25in;
  object-fit: contain;
  display: block;
  margin: 0 auto 4px auto;
}
img {
  max-width: 100%;
  max-height: 7.25in;
  object-fit: contain;
  display: block;
  margin: 7px auto 4px auto;
  break-inside: avoid;
  page-break-inside: avoid;
}
p.caption {
  font-size: 8.0pt;
  line-height: 1.32;
  color: #374151;
  margin-top: 2px;
  margin-bottom: 4px;
  break-before: avoid;
  page-break-before: avoid;
}
ol.references {
  font-size: 7.7pt;
  line-height: 1.28;
  padding-left: 20px;
  margin-top: 4px;
}
ol.references li {
  margin-bottom: 1.8px;
  break-inside: avoid;
  page-break-inside: avoid;
}
sup, sub {
  font-size: 0.72em;
  line-height: 0;
}
"""


def fmt_minus(val: float, digits: int = 2) -> str:
    s = f"{val:.{digits}f}"
    return s.replace("-", UNICODE_MINUS)


def nowrap_ci(lo: float, hi: float, digits: int = 2) -> str:
    return f'<span style="white-space:nowrap;">({fmt_minus(lo, digits)}{EN_DASH}{fmt_minus(hi, digits)})</span>'


def nowrap_sci(mantissa: float, exponent: int, digits: int = 2) -> str:
    exp_str = str(exponent).replace("-", UNICODE_MINUS)
    return f'<span style="white-space:nowrap;">{fmt_minus(mantissa, digits)} &times; 10<sup>{exp_str}</sup></span>'
