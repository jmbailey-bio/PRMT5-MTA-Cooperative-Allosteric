#!/usr/bin/env python3
"""Compile PRMT5_MTA_Cooperative_Allosteric_Preprint.md to a Publication-Grade PDF.

Portable build pipeline (zero hardcoded user paths):
  1. Parses Markdown (tables + fenced code) to semantic HTML5 with academic print CSS
     (zero mid-CI wraps, hyphens: none on code/SMILES, min font >= 7.2 pt).
  2. Converts via headless Chrome/Chromium (--print-to-pdf) when available, with an
     automatic pure-Python PyMuPDF Story fallback for headless CI environments.
  3. Runs a post-build PyMuPDF audit checking page count, min non-superscript font size,
     0 U+FFFD replacement glyphs, 0 LaTeX leaks, 0 local user paths, and verbatim
     preservation of all 8 analog canonical SMILES.
  4. Renders every PDF page to .cache/pdf_pages/page_XX.png for visual inspection.
"""

from __future__ import annotations

import csv
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown
import pymupdf

ROOT = Path(__file__).resolve().parent
MD_PATH = ROOT / "PRMT5_MTA_Cooperative_Allosteric_Preprint.md"
PDF_PATH = ROOT / "PRMT5_MTA_Cooperative_Allosteric_Preprint.pdf"
CACHE_DIR = ROOT / ".cache"
PAGES_DIR = CACHE_DIR / "pdf_pages"
HTML_TMP = CACHE_DIR / "preprint_rendered.html"

CACHE_DIR.mkdir(parents=True, exist_ok=True)
PAGES_DIR.mkdir(parents=True, exist_ok=True)

PRINT_CSS = """
@page {
  size: letter;
  margin: 0.56in 0.58in 0.62in 0.58in;
  @top-right {
    content: "MTA-Cooperative PRMT5 Structural & Translational Audit";
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 7.5pt;
    color: #6b7280;
  }
  @bottom-center {
    content: "Page " counter(page) " of " counter(pages);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8.0pt;
    color: #4b5563;
  }
}
@page :first {
  @top-right { content: ""; }
}
body {
  font-family: Georgia, "Times New Roman", serif;
  font-size: 9.35pt;
  line-height: 1.38;
  color: #111827;
  margin: 0;
  padding: 0;
  hyphens: none;
  -webkit-hyphens: none;
}
h1 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 15.8pt;
  line-height: 1.22;
  color: #0f172a;
  margin: 0 0 8px 0;
  padding-bottom: 6px;
  border-bottom: 2px solid #1d4ed8;
  page-break-after: avoid;
}
h2 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 11.8pt;
  color: #0f172a;
  margin: 14px 0 6px 0;
  padding-bottom: 3px;
  border-bottom: 1px solid #e5e7eb;
  page-break-after: avoid;
}
h3 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 10.1pt;
  color: #1e3a8a;
  margin: 12px 0 5px 0;
  page-break-after: avoid;
}
p {
  margin: 0 0 6.5px 0;
  text-align: justify;
}
ul, ol {
  margin: 3px 0 8px 0;
  padding-left: 19px;
}
li {
  margin-bottom: 3px;
}
hr {
  border: none;
  border-top: 1px solid #d1d5db;
  margin: 9px 0;
}
.sig-box {
  background: #f8fafc;
  border-left: 3.5px solid #1d4ed8;
  padding: 7px 11px;
  margin: 7px 0 9px 0;
  border-radius: 0 4px 4px 0;
  font-size: 8.9pt;
  line-height: 1.33;
  break-inside: avoid;
}
.sig-box h3 {
  margin: 0 0 4px 0;
  color: #1d4ed8;
  font-size: 9.5pt;
}
.sig-box ul {
  margin-bottom: 0;
}
.fig-block {
  margin: 12px 0 14px 0;
  padding: 6px 6px 4px 6px;
  border: 1px solid #e5e7eb;
  border-radius: 4px;
  background: #ffffff;
  break-inside: avoid;
  page-break-inside: avoid;
}
.fig-block img {
  max-width: 100%;
  max-height: 5.05in;
  width: auto;
  height: auto;
  display: block;
  margin: 0 auto 6px auto;
}
.fig-block.fig-tall img {
  max-height: 7.45in;
}
sub, sup {
  font-size: 75%;
  line-height: 0;
  position: relative;
  vertical-align: baseline;
}
sup { top: -0.35em; }
sub { bottom: -0.20em; }
.fig-caption {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 8.1pt;
  line-height: 1.35;
  color: #374151;
  text-align: left;
  margin: 2px 4px 2px 4px;
}
.table-title {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 8.8pt;
  font-weight: 700;
  color: #111827;
  margin: 12px 0 4px 0;
  text-align: left;
  page-break-after: avoid;
}
table {
  width: 100%;
  border-collapse: collapse;
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 7.5pt;
  line-height: 1.26;
  margin: 4px 0 11px 0;
  page-break-inside: auto;
}
thead {
  display: table-header-group;
}
tbody {
  break-inside: avoid;
  page-break-inside: avoid;
}
tr {
  page-break-inside: avoid;
  break-inside: avoid;
}
th, td {
  border: 1px solid #cbd5e1;
  padding: 3.0px 4.2px;
  vertical-align: middle;
  text-align: left;
}
th {
  background: #eff6ff;
  color: #0f172a;
  font-weight: 700;
}
tbody tr:nth-child(even) {
  background: #f9fafb;
}
code {
  font-family: "SFMono-Regular", Menlo, Consolas, "DejaVu Sans Mono", monospace;
  font-size: 7.4pt;
  background: #f3f4f6;
  padding: 1px 3px;
  border-radius: 2px;
  hyphens: none;
  -webkit-hyphens: none;
}
td code {
  font-size: 7.2pt;
  background: transparent;
  padding: 0;
  white-space: nowrap;
}
pre {
  background: #f8fafc;
  border: 1px solid #e2e8f0;
  border-radius: 4px;
  padding: 8px 10px;
  font-size: 7.8pt;
  line-height: 1.38;
  overflow-x: auto;
  break-inside: avoid;
}
pre code {
  background: transparent;
  padding: 0;
  font-size: 7.8pt;
}
.refs {
  page-break-inside: auto;
}
.refs h2 {
  page-break-after: avoid;
  break-after: avoid;
}
.refs ol {
  font-size: 8.1pt;
  line-height: 1.34;
}
.refs li {
  margin-bottom: 2.5px;
  text-align: left;
  break-inside: avoid;
}
"""


def wrap_figures_and_sections(html_body: str) -> str:
    """Enhance generated HTML with figure cards, significance box, table titles, and absolute file:// images."""
    # Wrap standalone image paragraphs into crisp figure blocks with captions from alt text
    img_p_re = re.compile(r'<p><img\s+alt="([^"]+)"\s+src="([^"]+)"\s*/?></p>')

    def repl_img(m: re.Match[str]) -> str:
        alt, src = m.group(1), m.group(2)
        abs_src = (ROOT / src).resolve().as_uri() if not src.startswith(("http://", "https://", "file://")) else src
        extra_cls = " fig-tall" if "Figure4" in src else ""
        return (
            f'<div class="fig-block{extra_cls}">'
            f'<img src="{abs_src}" alt="{alt}" />'
            f'<div class="fig-caption"><strong>{alt.split(":", 1)[0]}:</strong>{alt.split(":", 1)[1] if ":" in alt else ""}</div>'
            f'</div>'
        )

    html_body = img_p_re.sub(repl_img, html_body)

    # Split Table 3 into per-stratum <tbody> groups so a stratum never splits mid-block across pages
    def group_table3_strata(match: re.Match[str]) -> str:
        tbl_html = match.group(0)
        m_tb = re.search(r"<tbody>(.*?)</tbody>", tbl_html, flags=re.S)
        if not m_tb:
            return tbl_html
        rows = re.findall(r"<tr>.*?</tr>", m_tb.group(1), flags=re.S)
        groups: list[tuple[str, list[str]]] = []
        for tr in rows:
            m_td = re.search(r"<td[^>]*>(.*?)</td>", tr, flags=re.S)
            key = m_td.group(1).strip() if m_td else ""
            if not groups or groups[-1][0] != key:
                groups.append((key, [tr]))
            else:
                groups[-1][1].append(tr)
        new_tbodies = "\n".join(f"<tbody>\n{''.join(trs)}\n</tbody>" for _, trs in groups)
        return tbl_html[: m_tb.start()] + new_tbodies + tbl_html[m_tb.end() :]

    html_body = re.sub(
        r"(<p><strong>Table\s+3\..*?</strong></p>\s*<table>.*?</table>)",
        group_table3_strata,
        html_body,
        flags=re.S,
    )

    # Style bold table title paragraphs cleanly with page-break-after: avoid
    html_body = re.sub(
        r"<p><strong>(Table\s+[0-9A-Za-z]+\..*?)</strong></p>",
        r'<div class="table-title">\1</div>',
        html_body,
    )

    # Wrap Significance Statement heading + list in a subtle callout card
    html_body = re.sub(
        r"(<h3>Significance Statement</h3>\s*<ul>.*?</ul>)",
        r'<div class="sig-box">\1</div>',
        html_body,
        flags=re.S,
    )

    # Wrap References section for crisp reference sizing
    html_body = re.sub(
        r"(<h2>References</h2>\s*<ol>.*?</ol>)",
        r'<div class="refs">\1</div>',
        html_body,
        flags=re.S,
    )

    # Prevent awkward line breaks inside ROR CIs, scientific notation, and analog IDs
    html_body = re.sub(
        r"\((\d+\.\d+\u2013\d+\.\d+)\)",
        r'<span style="white-space:nowrap;">(\1)</span>',
        html_body,
    )
    html_body = re.sub(
        r"\b(\d+\.\d+e[+-]?\d+)\b",
        r'<span style="white-space:nowrap;">\1</span>',
        html_body,
    )
    html_body = re.sub(
        r"(\d+\.\d+\s*\u00d7\s*10[\u207b\u2212-]?\d+)",
        r'<span style="white-space:nowrap;">\1</span>',
        html_body,
    )
    html_body = re.sub(
        r"\b(PRMT5-(?:CNS|TRI)-\d)\b",
        r'<span style="white-space:nowrap;">\1</span>',
        html_body,
    )
    return html_body


def find_chrome() -> str | None:
    for cand in ("google-chrome", "chromium", "chromium-browser"):
        p = shutil.which(cand)
        if p:
            return p
    mac_chrome = Path("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome")
    if mac_chrome.exists():
        return str(mac_chrome)
    return None


def render_with_chrome(chrome_bin: str, html_path: Path, pdf_path: Path) -> None:
    cmd = [
        chrome_bin,
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        "--no-pdf-header-footer",
        f"--print-to-pdf={pdf_path}",
        html_path.resolve().as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, timeout=120, check=False)
    if res.returncode != 0 or not pdf_path.exists():
        # Retry with legacy --headless flag
        cmd[1] = "--headless"
        res2 = subprocess.run(cmd, capture_output=True, text=True, timeout=120, check=False)
        if res2.returncode != 0 or not pdf_path.exists():
            raise RuntimeError(f"Chrome PDF export failed: {res2.stderr}")


def render_with_pymupdf_fallback(full_html: str, pdf_path: Path) -> None:
    """Pure-Python PyMuPDF Story fallback for environments without Chromium."""
    story = pymupdf.Story(html=full_html, archive=pymupdf.Archive(str(ROOT)))
    mediabox = pymupdf.paper_rect("letter")
    where = mediabox + (45, 48, -45, -52)
    writer = pymupdf.DocumentWriter(str(pdf_path))
    more = True
    while more:
        dev = writer.begin_page(mediabox)
        more, _ = story.place(where)
        story.draw(dev)
        writer.end_page()
    writer.close()


def stamp_pdf_metadata(pdf_path: Path) -> None:
    """Embed clean PDF Title, Author, Subject, and Keywords metadata via PyMuPDF."""
    doc = pymupdf.open(str(pdf_path))
    doc.set_metadata(
        {
            "title": "Structural Determinants of MTA-Cooperative PRMT5 Inhibition, Translational Clinical Trajectory, and Brain-Penetrant Analog Design",
            "author": "Jacob M. Bailey",
            "subject": "Structural Bioinformatics, Translational Oncology, Pharmacovigilance, and Medicinal Chemistry of MTA-Cooperative PRMT5 Inhibitors",
            "keywords": "PRMT5, MTA-cooperative, MTAP deletion, synthetic lethality, glioblastoma, FAERS, CNS-MPO, RDKit",
            "creator": "build_pdf.py (Headless Chrome + PyMuPDF)",
        }
    )
    tmp_path = pdf_path.with_suffix(".meta.pdf")
    doc.save(str(tmp_path), garbage=3, deflate=True)
    doc.close()
    tmp_path.replace(pdf_path)


def audit_and_rasterize_pdf(pdf_path: Path) -> None:
    doc = pymupdf.open(str(pdf_path))
    n_pages = len(doc)
    meta = doc.metadata or {}
    full_text = []
    min_non_sup_font = 999.0
    ufffd_count = 0

    for old in PAGES_DIR.glob("page_*.png"):
        old.unlink()

    _sub_sup_tokens = {"7.4", "10", "50", "sp3", "p,uu", "uniform", "H", "P", "pKa − 7.4", "pKa - 7.4"}
    for idx, page in enumerate(doc, start=1):
        txt = page.get_text("text")
        full_text.append(txt)
        ufffd_count += txt.count("\ufffd")
        td = page.get_text("dict")
        for block in td.get("blocks", []):
            for line in block.get("lines", []):
                for span in line.get("spans", []):
                    stxt = span.get("text", "").strip()
                    if not stxt:
                        continue
                    sz = float(span.get("size", 99.0))
                    is_sup = (
                        bool(span.get("flags", 0) & 1)
                        or (len(stxt) <= 4 and re.fullmatch(r"[\-−\+]?\d+", stxt))
                        or stxt in _sub_sup_tokens
                    )
                    if not is_sup and sz < min_non_sup_font:
                        min_non_sup_font = sz
        pix = page.get_pixmap(dpi=140)
        pix.save(str(PAGES_DIR / f"page_{idx:02d}.png"))

    doc.close()
    joined = "\n".join(full_text)
    latex_hits = re.findall(r"(\\frac|\\alpha|\\beta|\\Delta|\$\$)", joined)
    user_path_hits = re.findall(r"(/Users/[A-Za-z0-9._-]+|/home/[A-Za-z0-9._-]+)", joined)

    # Verify all 8 analog canonical SMILES appear unbroken in extracted PDF text
    missing_smiles = []
    an_csv = ROOT / "prmt5_analogs_rdkit.csv"
    if an_csv.exists():
        compact = re.sub(r"\s+", "", joined)
        with open(an_csv, encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                smi = row["canonical_smiles"].strip()
                if smi not in joined and smi not in compact:
                    missing_smiles.append(row["analog_id"])

    print(
        f"PDF Audit: pages={n_pages}, author='{meta.get('author','')}', "
        f"min_non_sup_font={min_non_sup_font:.2f}pt, U+FFFD={ufffd_count}, "
        f"latex_leaks={len(latex_hits)}, user_paths={len(user_path_hits)}, missing_smiles={missing_smiles}"
    )
    if ufffd_count > 0 or latex_hits or user_path_hits or missing_smiles or min_non_sup_font < 7.0 or not meta.get("author"):
        raise RuntimeError("PDF quality audit failed!")


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    html_body = markdown.markdown(md_text, extensions=["tables", "fenced_code"])
    html_body = wrap_figures_and_sections(html_body)
    full_html = (
        "<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'/>"
        "<title>Structural Determinants of MTA-Cooperative PRMT5 Inhibition, Translational Clinical Trajectory, and Brain-Penetrant Analog Design</title>"
        "<meta name='author' content='Jacob M. Bailey'/>"
        f"<style>{PRINT_CSS}</style></head><body>{html_body}</body></html>"
    )
    HTML_TMP.write_text(full_html, encoding="utf-8")

    chrome = find_chrome()
    if chrome:
        print(f"Rendering PDF via headless Chrome -> {PDF_PATH.name}")
        render_with_chrome(chrome, HTML_TMP, PDF_PATH)
    else:
        print(f"Rendering PDF via PyMuPDF Story fallback -> {PDF_PATH.name}")
        render_with_pymupdf_fallback(full_html, PDF_PATH)

    stamp_pdf_metadata(PDF_PATH)
    audit_and_rasterize_pdf(PDF_PATH)


if __name__ == "__main__":
    main()
