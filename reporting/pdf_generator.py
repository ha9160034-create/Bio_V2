"""PDF Generator for BioBio Molecular Simulation Platform.

Uses fpdf2 to build professional PDF reports for:
1. Structural Analysis & Variant Comparison (Tab 1)
2. Molecular Docking Simulation (Tab 2)
3. Molecular Dynamics Simulation (Tab 3)
4. Functional Pocket, QSAR/ADMET & Comprehensive Safety Profiling (Tab 4)

Handles missing/optional fields cleanly without raw 'None' values,
sanitizes Unicode for standard PDF latin-1 font compatibility,
and embeds base64 PNG screenshots and high-DPI matplotlib figures.

Tab 4 Wiki Traceability:
- Pocket detection & functional classification:
  wiki/binding-site-detection.md, wiki/fpocket-and-mdpocket.md,
  wiki/p2rank-pocket-detection.md, wiki/pocket-druggability.md,
  wiki/active-site-classification-mcsa.md, wiki/allosteric-site-prediction.md,
  wiki/cryptic-and-allosteric-pockets.md
- Curation, QSAR, AD & ADMET:
  wiki/chemical-structure-curation-rdkit.md, wiki/qsar-modeling-and-oecd-principles.md,
  wiki/applicability-domain-and-splitting.md, wiki/molecular-ml-benchmarks-tdc-moleculenet.md,
  wiki/admet-prediction-platforms.md, wiki/daina-2017-swissadme.md,
  wiki/chemical-screening-artifacts.md
- Multi-endpoint toxicity, AOPs, clinical safety & off-target/DDI:
  wiki/herg-cardiotoxicity.md, wiki/dili-hepatotoxicity.md,
  wiki/mutagenicity-ames-and-toxicophores.md, wiki/acute-toxicity-ld50-ghs-and-protox.md,
  wiki/adverse-outcome-pathways-aop.md, wiki/clinical-toxicity-clintox-and-sider.md,
  wiki/drug-drug-interaction-prediction.md, wiki/off-target-prediction-sea-and-safety44.md,
  wiki/bowes-2012-safety44-profiling.md
"""

from __future__ import annotations

import base64
import io
import math
import re
import unicodedata
from datetime import datetime
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from fpdf import FPDF
from PIL import Image

# ── Unicode Sanitization Mapping ─────────────────────────────────────────────

UNICODE_REPLACEMENTS: dict[str, str] = {
    # Biophysical units & symbols
    "Å": "Angstrom",
    "Å": "Angstrom",
    "±": "+/-",
    "ΔG": "dG",
    "Δ": "d",
    "≥": ">=",
    "≤": "<=",
    "⚯": "x",
    "•": "-",
    "·": "-",
    "×": "x",
    "÷": "/",
    "μ": "u",
    "µ": "u",
    "α": "alpha",
    "β": "beta",
    "γ": "gamma",
    "δ": "delta",
    "ε": "epsilon",
    "Cα": "C-alpha",
    "Cβ": "C-beta",
    "²": "^2",
    "³": "^3",
    "°": " deg",
    "℃": " deg C",
    "℉": " deg F",
    "—": "--",
    "–": "-",
    "“": '"',
    "”": '"',
    "‘": "'",
    "’": "'",
    "…": "...",
    "≈": "~=",
    "≠": "!=",
    "∞": "inf",
    "→": "->",
    "←": "<-",
    "↔": "<->",
    "ρ": "rho",
    "σ": "sigma",
    "χ": "chi",
    "κ": "kappa",
    "τ": "tau",
    "λ": "lambda",
    # Status badges and symbols
    "🟢": "[PASS]",
    "🔴": "[MUTATION]",
    "🟡": "[WARN]",
    "⚪": "[N/A]",
    "🔵": "[INFO]",
    "✅": "[OK]",
    "❌": "[FAIL]",
    "🛡️": "[SAFETY]",
    "🛡": "[SAFETY]",
    "☣️": "[TOX]",
    "☣": "[TOX]",
    "🧪": "[QSAR]",
    "⚠️": "[WARN]",
    "⚠": "[WARN]",
    "ℹ️": "[INFO]",
    "ℹ": "[INFO]",
    "🏆": "[VALIDATED]",
    "🎯": "[TARGET]",
    "🔬": "",
    "📊": "",
    "💊": "",
    "🧬": "",
    "👥": "",
    "🔢": "",
    "📝": "",
    "💡": "",
    "📸": "",
    "🗑️": "",
    "📁": "",
    "💎": "",
    "⚡": "",
    "\ufe0f": "",
    "\u200d": "",
}


def sanitize_text(text: Any) -> str:
    """Sanitize arbitrary text or objects for standard PDF Latin-1 compatibility.
    
    Replaces scientific notation (Å, ±, ΔG, etc.) and emojis, decomposing or
    dropping any remaining non-Latin-1 codepoints to prevent encoding errors.
    """
    if text is None:
        return ""
    s = str(text)
    if not s:
        return ""

    for src, dst in UNICODE_REPLACEMENTS.items():
        if src in s:
            s = s.replace(src, dst)

    clean_chars: list[str] = []
    for ch in s:
        try:
            ch.encode("latin-1")
            clean_chars.append(ch)
        except UnicodeEncodeError:
            # Attempt NFKD decomposition
            decomposed = unicodedata.normalize("NFKD", ch)
            encoded_part = False
            for d in decomposed:
                try:
                    d.encode("latin-1")
                    clean_chars.append(d)
                    encoded_part = True
                except UnicodeEncodeError:
                    pass
            if not encoded_part:
                clean_chars.append("?")

    return "".join(clean_chars)


def decode_image_data(image_input: Any) -> Optional[io.BytesIO]:
    """Decode base64 string, data URL, or bytes into a valid PIL-verified BytesIO stream."""
    if not image_input:
        return None

    try:
        raw_bytes: bytes
        if isinstance(image_input, str):
            clean_str = image_input.strip()
            if not clean_str:
                return None
            if "," in clean_str and "base64" in clean_str.split(",", 1)[0]:
                clean_str = clean_str.split(",", 1)[1]
            raw_bytes = base64.b64decode(clean_str)
        elif isinstance(image_input, (bytes, bytearray)):
            raw_bytes = bytes(image_input)
        elif isinstance(image_input, io.BytesIO):
            image_input.seek(0)
            raw_bytes = image_input.read()
        else:
            return None

        # Verify image using PIL
        buf = io.BytesIO(raw_bytes)
        with Image.open(buf) as img:
            img.verify()
        buf.seek(0)
        return buf
    except Exception:
        return None


# ── PDF Document Base ─────────────────────────────────────────────────────────


class BioBioPDF(FPDF):
    """Customized PDF document styling for BioBio reports."""

    def __init__(self, doc_category: str = "Molecular Report") -> None:
        super().__init__(orientation="P", unit="mm", format="A4")
        self.doc_category = sanitize_text(doc_category)
        self.set_auto_page_break(auto=True, margin=18)
        self.set_margins(left=15, top=18, right=15)
        self.alias_nb_pages()

    def header(self) -> None:
        """Render top page header."""
        self.set_font("Helvetica", "B", 8)
        self.set_text_color(100, 116, 139)  # Slate grey
        self.cell(0, 5, sanitize_text(f"BioBio Platform  |  {self.doc_category}"), align="L")
        self.set_font("Helvetica", "", 8)
        self.cell(0, 5, datetime.now().strftime("%Y-%m-%d %H:%M"), align="R", new_x="LMARGIN", new_y="NEXT")
        self.set_draw_color(226, 232, 240)
        self.set_line_width(0.3)
        self.line(15, self.get_y() + 1, self.w - 15, self.get_y() + 1)
        self.ln(4)

    def footer(self) -> None:
        """Render bottom page footer with page numbers."""
        self.set_y(-14)
        self.set_draw_color(226, 232, 240)
        self.set_line_width(0.3)
        self.line(15, self.get_y(), self.w - 15, self.get_y())
        self.ln(2)
        self.set_font("Helvetica", "", 8)
        self.set_text_color(148, 163, 184)
        self.cell(0, 5, "BioBio Molecular Simulation & Variant Analysis", align="L")
        self.cell(0, 5, f"Page {self.page_no()} of {{nb}}", align="R")

    # ── High-Level Content Layout Helpers ─────────────────────────────────────

    def add_report_banner(self, title: str, subtitle: Optional[str] = None) -> None:
        """Draw top banner with title and optional subtitle."""
        self.set_fill_color(248, 250, 252)
        self.set_draw_color(203, 213, 225)
        self.set_line_width(0.4)
        banner_start = self.get_y()

        self.set_font("Helvetica", "B", 16)
        self.set_text_color(15, 23, 42)  # Dark slate
        sanitized_title = sanitize_text(title)
        self.cell(0, 8, sanitized_title, new_x="LMARGIN", new_y="NEXT")

        if subtitle:
            self.set_font("Helvetica", "", 9)
            self.set_text_color(71, 85, 105)
            self.cell(0, 5, sanitize_text(subtitle), new_x="LMARGIN", new_y="NEXT")

        self.ln(3)

    def add_section_header(self, title: str) -> None:
        """Add styled section header with blue accent bar."""
        # Ensure we don't start header right at the bottom of page
        if self.get_y() > self.page_break_trigger - 25:
            self.add_page()
        else:
            self.ln(3)

        self.set_draw_color(37, 99, 235)  # Royal blue accent
        self.set_line_width(0.8)
        y = self.get_y()
        self.line(self.l_margin, y, self.l_margin + 5, y)

        self.set_font("Helvetica", "B", 11)
        self.set_text_color(30, 41, 59)
        self.cell(0, 6, sanitize_text(f"  {title}"), new_x="LMARGIN", new_y="NEXT")
        self.ln(1)

    def add_key_value_grid(
        self, pairs: Sequence[Tuple[str, Any]], cols: int = 2
    ) -> None:
        """Display clean key-value summary metrics, skipping None/empty gracefully."""
        valid_pairs = [(k, v) for k, v in pairs if v is not None and str(v).strip() != ""]
        if not valid_pairs:
            return

        col_w = self.epw / cols
        row_height = 6

        self.set_font("Helvetica", "B", 8)
        self.set_text_color(100, 116, 139)

        for i in range(0, len(valid_pairs), cols):
            chunk = valid_pairs[i : i + cols]
            # Print keys
            self.set_font("Helvetica", "B", 8)
            self.set_text_color(100, 116, 139)
            for key, _ in chunk:
                self.cell(col_w, 4, sanitize_text(key.upper()))
            self.ln(4)

            # Print values
            self.set_font("Helvetica", "", 9)
            self.set_text_color(15, 23, 42)
            for _, val in chunk:
                val_str = sanitize_text(str(val))
                self.cell(col_w, row_height, val_str)
            self.ln(row_height + 2)

    def add_table(
        self,
        headers: list[str],
        rows: Sequence[Sequence[Any]],
        col_widths: Optional[list[float]] = None,
        max_rows: int = 30,
    ) -> None:
        """Render a clean structured table with alternating row colors."""
        if not rows:
            return

        if not col_widths or len(col_widths) != len(headers):
            col_widths = [self.epw / len(headers)] * len(headers)

        # Table Header
        self.set_font("Helvetica", "B", 8)
        self.set_fill_color(241, 245, 249)
        self.set_text_color(51, 65, 85)
        self.set_draw_color(226, 232, 240)
        self.set_line_width(0.2)

        for i, header in enumerate(headers):
            self.cell(
                col_widths[i],
                6,
                sanitize_text(header),
                border=1,
                align="C",
                fill=True,
            )
        self.ln(6)

        # Table Rows
        self.set_font("Helvetica", "", 8)
        self.set_text_color(15, 23, 42)

        rendered_rows = list(rows)[:max_rows]
        for row_idx, row in enumerate(rendered_rows):
            if self.get_y() > self.page_break_trigger - 10:
                self.add_page()
                # Re-render header on new page
                self.set_font("Helvetica", "B", 8)
                self.set_fill_color(241, 245, 249)
                self.set_text_color(51, 65, 85)
                for i, header in enumerate(headers):
                    self.cell(
                        col_widths[i],
                        6,
                        sanitize_text(header),
                        border=1,
                        align="C",
                        fill=True,
                    )
                self.ln(6)
                self.set_font("Helvetica", "", 8)
                self.set_text_color(15, 23, 42)

            fill = (row_idx % 2 == 1)
            if fill:
                self.set_fill_color(248, 250, 252)

            for col_idx, cell_val in enumerate(row):
                w = col_widths[col_idx]
                val_str = "" if cell_val is None else sanitize_text(str(cell_val))
                self.cell(
                    w,
                    5,
                    val_str,
                    border=1,
                    align="C",
                    fill=fill,
                )
            self.ln(5)

        if len(rows) > max_rows:
            self.set_font("Helvetica", "I", 7)
            self.set_text_color(100, 116, 139)
            self.cell(
                0,
                5,
                sanitize_text(f"(Showing first {max_rows} of {len(rows)} entries)"),
                align="R",
            )
            self.ln(4)

        self.ln(2)

    def add_callout(self, text: str, label: str = "NOTE") -> None:
        """Render a shaded info/warning callout block."""
        if not text or not str(text).strip():
            return
        if self.get_y() > self.page_break_trigger - 18:
            self.add_page()
        sanitized = sanitize_text(text)
        self.set_fill_color(241, 245, 249)
        self.set_draw_color(203, 213, 225)
        self.set_line_width(0.3)
        self.set_font("Helvetica", "B", 8)
        self.set_text_color(30, 41, 59)

        callout_w = self.epw
        self.cell(callout_w, 5, sanitize_text(f"[{label}]"), fill=True, border="TLR")
        self.ln(5)
        self.set_font("Helvetica", "", 8)
        self.multi_cell(callout_w, 4.5, sanitized, fill=True, border="BLR")
        self.ln(3)

    def add_subsection_header(self, title: str) -> None:
        """Add a compact subsection heading with orphan protection."""
        if self.get_y() > self.page_break_trigger - 20:
            self.add_page()
        else:
            self.ln(1.5)
        self.set_font("Helvetica", "B", 9.5)
        self.set_text_color(30, 64, 175)
        self.cell(0, 5.5, sanitize_text(title), new_x="LMARGIN", new_y="NEXT")
        self.set_draw_color(226, 232, 240)
        self.set_line_width(0.2)
        y = self.get_y()
        self.line(self.l_margin, y, self.w - self.r_margin, y)
        self.ln(1.5)

    def add_wrapped_kv_grid(
        self,
        pairs: Sequence[Tuple[str, Any]],
        cols: int = 2,
        font_size: float = 8.5,
    ) -> None:
        """Display multi-column key-value metrics with safe line wrapping."""
        valid_pairs = [
            (k, v)
            for k, v in pairs
            if v is not None and str(v).strip() != "" and str(v).strip().lower() != "none"
        ]
        if not valid_pairs:
            return

        col_w = self.epw / max(cols, 1)
        pad_x = 1.5
        inner_w = max(col_w - 2 * pad_x, 12.0)
        line_h = 4.2

        for i in range(0, len(valid_pairs), cols):
            chunk = valid_pairs[i : i + cols]
            self.set_font("Helvetica", "", font_size)
            val_lines_per_col: list[list[str]] = []
            max_lines = 1
            for _, val in chunk:
                val_str = sanitize_text(str(val))
                lines = self.multi_cell(
                    inner_w,
                    line_h,
                    val_str,
                    dry_run=True,
                    output="LINES",
                    wrapmode="CHAR",
                )
                if not lines:
                    lines = [""]
                val_lines_per_col.append(lines)
                max_lines = max(max_lines, len(lines))

            block_h = 4.0 + max_lines * line_h + 2.0
            if self.get_y() + block_h > self.page_break_trigger:
                self.add_page()

            y_top = self.get_y()
            x_left = self.l_margin
            auto_pb = self.auto_page_break
            b_margin = self.b_margin
            self.set_auto_page_break(False)

            try:
                # Keys row
                self.set_font("Helvetica", "B", 7.5)
                self.set_text_color(100, 116, 139)
                for col_idx, (key, _) in enumerate(chunk):
                    self.set_xy(x_left + col_idx * col_w, y_top)
                    self.cell(col_w - 1.0, 3.8, sanitize_text(key.upper()))

                # Values lines
                self.set_font("Helvetica", "", font_size)
                self.set_text_color(15, 23, 42)
                for col_idx, lines in enumerate(val_lines_per_col):
                    for line_idx, line in enumerate(lines):
                        self.set_xy(
                            x_left + col_idx * col_w,
                            y_top + 4.0 + line_idx * line_h,
                        )
                        self.cell(inner_w, line_h, line)
            finally:
                self.set_auto_page_break(auto_pb, margin=b_margin)

            self.set_xy(self.l_margin, y_top + block_h)

    def add_wrapped_table(
        self,
        headers: Sequence[str],
        rows: Sequence[Sequence[Any]],
        col_widths: Optional[Sequence[float]] = None,
        alignments: Optional[Sequence[str]] = None,
        font_size: float = 7.2,
        line_height: float = 3.6,
        max_rows: int = 30,
    ) -> None:
        """Render a structured table with safe multi-line cell wrapping and page-break handling."""
        if not rows or not headers:
            return

        n_cols = len(headers)
        if not col_widths or len(col_widths) != n_cols:
            widths = [self.epw / n_cols] * n_cols
        else:
            total_w = float(sum(col_widths))
            scale = self.epw / total_w if total_w > 0 else 1.0
            widths = [float(w) * scale for w in col_widths]

        if not alignments or len(alignments) != n_cols:
            aligns = ["L"] * n_cols
        else:
            aligns = list(alignments)

        pad_x = 1.2
        pad_y = 1.0

        def _measure_row(
            cells: Sequence[str], is_header: bool = False
        ) -> Tuple[list[list[str]], float]:
            self.set_font("Helvetica", "B" if is_header else "", font_size)
            wrapped: list[list[str]] = []
            max_lines = 1
            for c_idx in range(n_cols):
                raw_txt = cells[c_idx] if c_idx < len(cells) else ""
                inner_w = max(widths[c_idx] - 2 * pad_x, 4.0)
                if not raw_txt:
                    lines = [""]
                else:
                    lines = self.multi_cell(
                        inner_w,
                        line_height,
                        raw_txt,
                        dry_run=True,
                        output="LINES",
                        wrapmode="CHAR",
                    )
                    if not lines:
                        lines = [""]
                wrapped.append(lines)
                max_lines = max(max_lines, len(lines))
            row_h = max_lines * line_height + 2 * pad_y
            return wrapped, row_h

        def _draw_row(
            wrapped: list[list[str]],
            row_h: float,
            is_header: bool = False,
            fill: bool = False,
        ) -> None:
            y_start = self.get_y()
            x_cur = self.l_margin
            auto_pb = self.auto_page_break
            b_margin = self.b_margin
            self.set_auto_page_break(False)
            try:
                self.set_draw_color(203, 213, 225)
                self.set_line_width(0.2)
                if is_header:
                    self.set_fill_color(241, 245, 249)
                    self.set_text_color(30, 41, 59)
                    self.set_font("Helvetica", "B", font_size)
                else:
                    if fill:
                        self.set_fill_color(248, 250, 252)
                    self.set_text_color(15, 23, 42)
                    self.set_font("Helvetica", "", font_size)

                for c_idx in range(n_cols):
                    w = widths[c_idx]
                    self.rect(
                        x_cur,
                        y_start,
                        w,
                        row_h,
                        style="DF" if (is_header or fill) else "D",
                    )
                    inner_w = max(w - 2 * pad_x, 4.0)
                    col_align = "C" if is_header else aligns[c_idx]
                    for l_idx, line in enumerate(wrapped[c_idx]):
                        self.set_xy(x_cur + pad_x, y_start + pad_y + l_idx * line_height)
                        self.cell(inner_w, line_height, line, align=col_align)
                    x_cur += w
            finally:
                self.set_auto_page_break(auto_pb, margin=b_margin)
            self.set_xy(self.l_margin, y_start + row_h)

        header_cells = [sanitize_text(h) for h in headers]
        header_wrapped, header_h = _measure_row(header_cells, is_header=True)

        if self.get_y() + header_h + 8 > self.page_break_trigger:
            self.add_page()
        _draw_row(header_wrapped, header_h, is_header=True, fill=True)

        rendered_rows = list(rows)[:max_rows]
        for row_idx, row in enumerate(rendered_rows):
            row_cells = [
                "" if val is None else sanitize_text(str(val)) for val in row
            ]
            while len(row_cells) < n_cols:
                row_cells.append("")
            wrapped, row_h = _measure_row(row_cells, is_header=False)
            if self.get_y() + row_h > self.page_break_trigger:
                self.add_page()
                _draw_row(header_wrapped, header_h, is_header=True, fill=True)
            _draw_row(wrapped, row_h, is_header=False, fill=(row_idx % 2 == 1))

        if len(rows) > max_rows:
            self.set_font("Helvetica", "I", 7)
            self.set_text_color(100, 116, 139)
            self.cell(
                0,
                4.5,
                sanitize_text(f"(Showing first {max_rows} of {len(rows)} entries)"),
                align="R",
                new_x="LMARGIN",
                new_y="NEXT",
            )
        self.ln(2)

    def add_bullet_list(self, items: Sequence[Any], font_size: float = 8.0) -> None:
        """Render a clean bulleted list with sanitized Latin-1 text."""
        cleaned = [
            sanitize_text(str(item)).strip()
            for item in (items or [])
            if item is not None and str(item).strip() != "" and str(item).strip().lower() != "none"
        ]
        if not cleaned:
            return
        self.set_font("Helvetica", "", font_size)
        self.set_text_color(15, 23, 42)
        for text in cleaned:
            if self.get_y() > self.page_break_trigger - 10:
                self.add_page()
            self.multi_cell(self.epw, 4.2, f"- {text}", new_x="LMARGIN", new_y="NEXT")
        self.ln(1.5)

    def add_screenshots_section(
        self,
        screenshots: Sequence[Any],
        section_title: str = "3D Structure Views & Snapshots",
        default_caption: str = "3D Structure View",
    ) -> None:
        """Decode base64 PNG data URLs and embed images with sequential captions."""
        if not screenshots:
            return

        valid_buffers: list[io.BytesIO] = []
        for item in screenshots:
            buf = decode_image_data(item)
            if buf:
                valid_buffers.append(buf)

        if not valid_buffers:
            return

        self.add_section_header(section_title)

        target_w = min(130.0, self.epw)
        for i, buf in enumerate(valid_buffers, start=1):
            try:
                buf.seek(0)
                with Image.open(buf) as pil_img:
                    orig_w, orig_h = pil_img.size
                ratio = orig_h / max(orig_w, 1)
                rendered_h = target_w * ratio

                # Check if image + caption will fit on current page
                if self.get_y() + rendered_h + 16 > self.page_break_trigger:
                    self.add_page()

                x_pos = self.l_margin + (self.epw - target_w) / 2
                y_pos = self.get_y()

                buf.seek(0)
                self.image(buf, x=x_pos, y=y_pos, w=target_w)
                self.set_y(y_pos + rendered_h + 2)

                self.set_font("Helvetica", "I", 8)
                self.set_text_color(71, 85, 105)
                caption = sanitize_text(f"Figure {i}: {default_caption}")
                self.cell(0, 5, caption, align="C", new_x="LMARGIN", new_y="NEXT")
                self.ln(4)
            except Exception:
                continue


# ── Builders for Application Tabs ─────────────────────────────────────────────


def build_analysis_pdf(data: dict, screenshots: list[str]) -> bytes:
    """Build PDF report for Tab 1: Structural Analysis & Variant Comparison.
    
    Args:
        data: Analysis dictionary containing protein IDs, alignment, SASA and contact metrics.
        screenshots: List of base64 PNG data URLs of 3D viewer angles.

    Returns:
        Raw PDF document bytes.
    """
    data = data or {}
    screenshots = screenshots or []

    pdf = BioBioPDF(doc_category="Structural Analysis & Variant Comparison")
    pdf.add_page()

    title = data.get("title") or "Structural Analysis & Variant Comparison Report"
    subtitle = data.get("subtitle") or "Pairwise Alignment, Residue Contacts & SASA Profile"
    pdf.add_report_banner(title, subtitle)

    # 1. Target & Input Metadata
    meta_pairs: list[Tuple[str, Any]] = []
    if data.get("wt_id") or data.get("healthy_id") or data.get("h_id"):
        meta_pairs.append(("Wild-Type (WT)", data.get("wt_id") or data.get("healthy_id") or data.get("h_id")))
    if data.get("wt_chain") or data.get("h_chain"):
        meta_pairs.append(("WT Chain", data.get("wt_chain") or data.get("h_chain")))
    if data.get("mt_id") or data.get("mutant_id") or data.get("m_id"):
        meta_pairs.append(("Mutant Variant (MT)", data.get("mt_id") or data.get("mutant_id") or data.get("m_id")))
    if data.get("mt_chain") or data.get("m_chain"):
        meta_pairs.append(("MT Chain", data.get("mt_chain") or data.get("m_chain")))
    if data.get("coordinate_mode"):
        meta_pairs.append(("Coordinate Mode", data.get("coordinate_mode")))

    if meta_pairs:
        pdf.add_section_header("Protein Target Information")
        pdf.add_key_value_grid(meta_pairs, cols=2)

    # 2. Sequence & Structural Alignment Metrics
    align_data = data.get("alignment") or {}
    align_pairs: list[Tuple[str, Any]] = []
    if "score" in align_data or "alignment_score" in data:
        align_pairs.append(("Alignment Score", round(float(align_data.get("score", data.get("alignment_score", 0))), 1)))
    if "identity_pct" in align_data or "sequence_identity" in data:
        pct = align_data.get("identity_pct", data.get("sequence_identity"))
        align_pairs.append(("Sequence Identity", f"{float(pct):.1f}%"))
    if "mutations" in align_data or "mutations_count" in data:
        align_pairs.append(("Mutations", align_data.get("mutations", data.get("mutations_count"))))
    if "gaps" in align_data or "indels_count" in data:
        align_pairs.append(("Gaps & Indels", align_data.get("gaps", data.get("indels_count"))))
    if "ca_rmsd" in align_data or "rmsd" in data:
        rmsd_val = align_data.get("ca_rmsd", data.get("rmsd"))
        if rmsd_val is not None:
            align_pairs.append(("Backbone C-alpha RMSD", f"{float(rmsd_val):.3f} Angstrom"))

    if align_pairs:
        pdf.add_section_header("Sequence & Structural Alignment")
        pdf.add_key_value_grid(align_pairs, cols=3)

    # Text alignment snippet if provided
    align_text = align_data.get("text") or data.get("alignment_text")
    if align_text and str(align_text).strip():
        pdf.set_font("Courier", "", 7)
        pdf.set_fill_color(248, 250, 252)
        pdf.set_text_color(30, 41, 59)
        pdf.multi_cell(pdf.epw, 3.5, sanitize_text(str(align_text)[:2000]), fill=True, border=1)
        pdf.ln(2)

    # 3. Structural Comparison Table (WT vs MT)
    comp_rows = data.get("comparison_rows") or data.get("comparison_data") or []
    if hasattr(comp_rows, "to_dict"):
        comp_rows = comp_rows.to_dict(orient="records")

    if comp_rows and isinstance(comp_rows, list):
        pdf.add_section_header("Residue-Level Comparative Profile (WT vs. MT)")
        headers = ["WT #", "MT #", "WT Res", "MT Res", "WT SASA", "MT SASA", "dSASA", "Status"]
        col_w = [18, 18, 20, 20, 25, 25, 25, 29]
        formatted_rows = []
        for r in comp_rows:
            if isinstance(r, dict):
                formatted_rows.append([
                    r.get("res_num_h", r.get("WT Residue #", "-")),
                    r.get("res_num_m", r.get("MT Residue #", "-")),
                    r.get("WT_Res", r.get("WT Residue", "-")),
                    r.get("MT_Res", r.get("MT Residue", "-")),
                    r.get("SASA_H", r.get("WT SASA", "-")),
                    r.get("SASA_M", r.get("MT SASA", "-")),
                    r.get("SASA_Delta", r.get("Delta SASA", "-")),
                    r.get("Status", "-"),
                ])
        if formatted_rows:
            pdf.add_table(headers, formatted_rows, col_widths=col_w, max_rows=25)

    # 4. Single Chain Structural Results (if comparison not present)
    single_res = data.get("results") or data.get("structural_results") or []
    if hasattr(single_res, "to_dict"):
        single_res = single_res.to_dict(orient="records")
    if not comp_rows and single_res and isinstance(single_res, list):
        pdf.add_section_header("Residue Structural Analysis")
        headers = ["Chain", "Res #", "Residue", "Class", "Contact Dist (Angstrom)", "SASA (Angstrom^2)"]
        col_w = [20, 25, 30, 35, 35, 35]
        s_rows = []
        for r in single_res:
            if isinstance(r, dict):
                s_rows.append([
                    r.get("chain", "-"),
                    r.get("res_num", "-"),
                    r.get("res_name", "-"),
                    r.get("class", "-"),
                    r.get("min_dist", "-"),
                    r.get("sasa", "-"),
                ])
        if s_rows:
            pdf.add_table(headers, s_rows, col_widths=col_w, max_rows=25)

    # 5. Summary / Notes callout
    if data.get("summary") or data.get("notes"):
        pdf.add_callout(data.get("summary") or data.get("notes"), label="SUMMARY")

    # 6. Screenshots
    pdf.add_screenshots_section(
        screenshots,
        section_title="3D Structural Views",
        default_caption="3D Structure View",
    )

    return bytes(pdf.output())


def build_docking_pdf(data: dict, screenshots: list[str]) -> bytes:
    """Build PDF report for Tab 2: Molecular Docking Simulation (AutoDock Vina).
    
    Args:
        data: Docking results dictionary (poses, scores, validation status, properties).
        screenshots: List of base64 PNG data URLs of 3D binding poses.

    Returns:
        Raw PDF document bytes.
    """
    data = data or {}
    screenshots = screenshots or []

    pdf = BioBioPDF(doc_category="Molecular Docking Simulation")
    pdf.add_page()

    title = data.get("title") or "Molecular Docking Simulation Report"
    lig_name = data.get("ligand_name") or data.get("ligand_id")
    target_id = data.get("target_id") or data.get("target_pdb")
    subtitle = f"AutoDock Vina Simulation: {lig_name} in {target_id}" if lig_name and target_id else "AutoDock Vina Simulation & Pose Analysis"
    pdf.add_report_banner(title, subtitle)

    # 1. Docking Setup & Target Metadata
    kpi_pairs: list[Tuple[str, Any]] = []
    if target_id:
        kpi_pairs.append(("Target Receptor", target_id))
    if lig_name:
        kpi_pairs.append(("Ligand Compound", lig_name))
    if data.get("workflow_mode"):
        kpi_pairs.append(("Workflow Mode", data.get("workflow_mode")))
    if data.get("validation_status"):
        kpi_pairs.append(("Validation Status", data.get("validation_status")))

    best_score = data.get("lowest_vina_score", data.get("best_score"))
    if best_score is not None:
        kpi_pairs.append(("Lowest Vina Score", f"{float(best_score):.2f} kcal/mol"))

    poses = data.get("poses") or []
    if poses:
        kpi_pairs.append(("Total Poses", len(poses)))

    clusters = data.get("clusters") or []
    if clusters:
        kpi_pairs.append(("Pose Clusters", len(clusters)))

    if kpi_pairs:
        pdf.add_section_header("Docking Simulation Summary")
        pdf.add_key_value_grid(kpi_pairs, cols=2)

    # Validation Details / Rationale Callout
    val_reason = data.get("validation_details") or data.get("validation_reason")
    if val_reason:
        pdf.add_callout(val_reason, label="VALIDATION RATIONALE")

    # 2. Physicochemical / Lipinski Rule of 5 Properties
    props = data.get("properties") or data.get("drug_properties") or {}
    prop_pairs: list[Tuple[str, Any]] = []
    if "mw" in props:
        prop_pairs.append(("Molecular Weight", f"{props['mw']:.1f} g/mol"))
    if "logp" in props:
        prop_pairs.append(("LogP", f"{props['logp']:.2f}"))
    if "hbd" in props:
        prop_pairs.append(("H-Bond Donors", props["hbd"]))
    if "hba" in props:
        prop_pairs.append(("H-Bond Acceptors", props["hba"]))
    if "rotatable_bonds" in props:
        prop_pairs.append(("Rotatable Bonds", props["rotatable_bonds"]))
    if "lipinski_violations" in props:
        prop_pairs.append(("Lipinski Violations", props["lipinski_violations"]))

    if prop_pairs:
        pdf.add_section_header("Ligand Physicochemical & Drug-Likeness Profile")
        pdf.add_key_value_grid(prop_pairs, cols=3)

    # 3. Poses Summary Table
    if poses and isinstance(poses, list):
        pdf.add_section_header("Binding Pose Conformations")
        headers = ["Rank", "Binding Affinity (kcal/mol)", "RMSD l.b. (Angstrom)", "RMSD u.b. (Angstrom)"]
        col_w = [25, 60, 50, 45]
        p_rows = []
        for idx, p in enumerate(poses, start=1):
            if isinstance(p, dict):
                p_rows.append([
                    p.get("rank", idx),
                    f"{float(p.get('score', p.get('affinity', 0))):.2f}",
                    p.get("rmsd_lb", p.get("rmsd_lower", "-")),
                    p.get("rmsd_ub", p.get("rmsd_upper", "-")),
                ])
        if p_rows:
            pdf.add_table(headers, p_rows, col_widths=col_w, max_rows=15)

    # 4. Pharmacological Interactions
    inter = data.get("interactions")
    if inter and isinstance(inter, (dict, list)):
        pdf.add_section_header("Receptor-Ligand Interaction Profile")
        if isinstance(inter, dict):
            i_pairs = [(k, v) for k, v in inter.items() if v]
            pdf.add_key_value_grid(i_pairs, cols=2)
        elif isinstance(inter, list):
            i_rows = [[i.get("type", "-"), i.get("residue", "-"), i.get("distance", "-")] for i in inter if isinstance(i, dict)]
            if i_rows:
                pdf.add_table(["Interaction Type", "Receptor Residue", "Distance (Angstrom)"], i_rows)

    # 5. Screenshots
    pdf.add_screenshots_section(
        screenshots,
        section_title="3D Binding Pose Visualizations",
        default_caption="3D Docked Pose View",
    )

    return bytes(pdf.output())


def build_md_pdf(data: dict, plots: dict, screenshots: list[str]) -> bytes:
    """Build PDF report for Tab 3: Molecular Dynamics Simulation (GROMACS).
    
    Args:
        data: MD simulation metrics, pose metadata, and thermodynamic summaries.
        plots: Dict of matplotlib Figure objects (or bytes/streams) for RMSD, RMSF, etc.
        screenshots: List of base64 PNG data URLs of 3D trajectory snapshots.

    Returns:
        Raw PDF document bytes.
    """
    data = data or {}
    plots = plots or {}
    screenshots = screenshots or []

    pdf = BioBioPDF(doc_category="Molecular Dynamics Simulation")
    pdf.add_page()

    title = data.get("title") or "Molecular Dynamics Simulation Report"
    lig_name = data.get("ligand_name") or data.get("ligand_id")
    target_id = data.get("target_pdb") or data.get("target_id")
    subtitle = f"GROMACS MD Production: {lig_name} in {target_id}" if lig_name and target_id else "GROMACS 2026.3 GPU-Accelerated Production Dynamics"
    pdf.add_report_banner(title, subtitle)

    # 1. Simulation Parameters & Environment
    sim_pairs: list[Tuple[str, Any]] = []
    if target_id:
        sim_pairs.append(("Target Receptor", target_id))
    if lig_name:
        sim_pairs.append(("Ligand Name", lig_name))
    if data.get("gromacs_version") or data.get("engine"):
        sim_pairs.append(("MD Engine", data.get("gromacs_version") or data.get("engine")))
    if data.get("hardware"):
        sim_pairs.append(("Hardware Acceleration", data.get("hardware")))
    if data.get("unit_cell"):
        sim_pairs.append(("Unit Cell Geometry", data.get("unit_cell")))
    if data.get("duration_ns") or data.get("production_duration"):
        dur = data.get("duration_ns") or data.get("production_duration")
        sim_pairs.append(("Production Duration", f"{dur} ns" if not str(dur).endswith("ns") else str(dur)))
    if data.get("ensemble"):
        sim_pairs.append(("Ensemble", data.get("ensemble")))
    if data.get("temperature_k"):
        sim_pairs.append(("Temperature", f"{data['temperature_k']} K"))
    if data.get("pressure_bar"):
        sim_pairs.append(("Pressure", f"{data['pressure_bar']} bar"))

    if sim_pairs:
        pdf.add_section_header("Simulation Parameters & Setup")
        pdf.add_key_value_grid(sim_pairs, cols=3)

    # 2. Key Dynamic & Stability Metrics
    kpi_pairs: list[Tuple[str, Any]] = []
    if "mean_ligand_rmsd" in data or "mean_rmsd" in data:
        rmsd = data.get("mean_ligand_rmsd", data.get("mean_rmsd"))
        kpi_pairs.append(("Mean Ligand RMSD", f"{float(rmsd):.3f} Angstrom"))
    if "max_rmsd" in data:
        kpi_pairs.append(("Max Ligand RMSD", f"{float(data['max_rmsd']):.3f} Angstrom"))
    if "mean_hbond_count" in data or "mean_hbonds" in data:
        hb = data.get("mean_hbond_count", data.get("mean_hbonds"))
        kpi_pairs.append(("Mean H-Bond Count", f"{float(hb):.1f}"))
    if "duration_ps" in data:
        kpi_pairs.append(("Total Time Steps", f"{data['duration_ps']} ps"))

    if kpi_pairs:
        pdf.add_section_header("Trajectory Stability Metrics")
        pdf.add_key_value_grid(kpi_pairs, cols=2)

    # 3. MM-PB(GB)SA Energetics Summary
    mmpbsa = data.get("mmpbsa") or data.get("mmpbsa_res") or {}
    mmpbsa_pairs: list[Tuple[str, Any]] = []
    if "dg_bind" in mmpbsa or "total_energy" in mmpbsa:
        dg = mmpbsa.get("dg_bind", mmpbsa.get("total_energy"))
        mmpbsa_pairs.append(("Binding Free Energy (dG)", f"{float(dg):.2f} kcal/mol"))
    if "van_der_waals" in mmpbsa or "vdw" in mmpbsa:
        vdw = mmpbsa.get("van_der_waals", mmpbsa.get("vdw"))
        mmpbsa_pairs.append(("Van der Waals (vdW)", f"{float(vdw):.2f} kcal/mol"))
    if "electrostatic" in mmpbsa or "elec" in mmpbsa:
        elec = mmpbsa.get("electrostatic", mmpbsa.get("elec"))
        mmpbsa_pairs.append(("Electrostatic (Elec)", f"{float(elec):.2f} kcal/mol"))
    if "polar_solvation" in mmpbsa or "polar" in mmpbsa:
        polar = mmpbsa.get("polar_solvation", mmpbsa.get("polar"))
        mmpbsa_pairs.append(("Polar Solvation", f"{float(polar):.2f} kcal/mol"))
    if "nonpolar_solvation" in mmpbsa or "sasa" in mmpbsa:
        nonpolar = mmpbsa.get("nonpolar_solvation", mmpbsa.get("sasa"))
        mmpbsa_pairs.append(("Non-polar Solvation (SASA)", f"{float(nonpolar):.2f} kcal/mol"))

    if mmpbsa_pairs:
        pdf.add_section_header("MM-PB(GB)SA Binding Free Energy Decomposition")
        pdf.add_key_value_grid(mmpbsa_pairs, cols=2)

    # 4. Embedded Matplotlib Figures from `plots` dict
    if plots and isinstance(plots, dict):
        valid_plots = []
        for name, plot_obj in plots.items():
            if plot_obj is None:
                continue
            # If matplotlib Figure object: convert via fig.savefig(buf, format='png', dpi=150)
            if hasattr(plot_obj, "savefig"):
                buf = io.BytesIO()
                plot_obj.savefig(buf, format="png", dpi=150, bbox_inches="tight")
                buf.seek(0)
                valid_plots.append((name, buf))
            elif isinstance(plot_obj, (bytes, bytearray)):
                valid_plots.append((name, io.BytesIO(bytes(plot_obj))))
            elif isinstance(plot_obj, io.BytesIO):
                plot_obj.seek(0)
                valid_plots.append((name, plot_obj))
            elif isinstance(plot_obj, str):
                buf = decode_image_data(plot_obj)
                if buf:
                    valid_plots.append((name, buf))

        if valid_plots:
            pdf.add_section_header("Trajectory Analysis Charts")
            target_w = min(140.0, pdf.epw)
            for plot_name, buf in valid_plots:
                try:
                    buf.seek(0)
                    with Image.open(buf) as pil_img:
                        pw, ph = pil_img.size
                    ratio = ph / max(pw, 1)
                    rendered_h = target_w * ratio

                    if pdf.get_y() + rendered_h + 16 > pdf.page_break_trigger:
                        pdf.add_page()

                    x_pos = pdf.l_margin + (pdf.epw - target_w) / 2
                    y_pos = pdf.get_y()

                    buf.seek(0)
                    pdf.image(buf, x=x_pos, y=y_pos, w=target_w)
                    pdf.set_y(y_pos + rendered_h + 2)

                    pdf.set_font("Helvetica", "I", 8)
                    pdf.set_text_color(71, 85, 105)
                    label = sanitize_text(str(plot_name).replace("_", " ").title())
                    pdf.cell(0, 5, sanitize_text(f"Chart: {label}"), align="C", new_x="LMARGIN", new_y="NEXT")
                    pdf.ln(3)
                except Exception:
                    continue

    # 5. Screenshots
    pdf.add_screenshots_section(
        screenshots,
        section_title="3D Molecular Conformations",
        default_caption="MD Trajectory Conformation",
    )

    return bytes(pdf.output())


# ── Tab 4 Safety & Functional Pocket Formatting Helpers ──────────────────────

_NONE_TOKEN_RE = re.compile(r"([=:(,\[]\s*)None(\b)")


def _as_dict(obj: Any) -> dict[str, Any]:
    """Safely coerce a dict or dataclass (with to_dict) into a plain dict."""
    if obj is None:
        return {}
    if isinstance(obj, dict):
        return obj
    if hasattr(obj, "to_dict") and callable(obj.to_dict):
        try:
            converted = obj.to_dict()
            return converted if isinstance(converted, dict) else {}
        except Exception:
            return {}
    return {}


def _clean_text(val: Any, default: str = "N/A") -> str:
    """Return Latin-1 sanitized text, never returning raw 'None'."""
    if val is None:
        return default
    raw = str(val).strip()
    if not raw or raw.lower() == "none":
        return default
    cleaned = _NONE_TOKEN_RE.sub(r"\1N/A\2", raw)
    return sanitize_text(cleaned)


def _fmt_num(
    val: Any,
    digits: int = 2,
    suffix: str = "",
    default: str = "N/A",
) -> str:
    """Format a finite numeric value cleanly with optional unit suffix."""
    if val is None or isinstance(val, bool):
        return default
    try:
        num = float(val)
    except (TypeError, ValueError):
        return default
    if not math.isfinite(num):
        return default
    formatted = f"{num:.{digits}f}"
    return sanitize_text(f"{formatted}{suffix}")


def _fmt_int(val: Any, default: str = "N/A") -> str:
    """Format an integer cleanly without raw 'None'."""
    if val is None or isinstance(val, bool):
        return default
    try:
        return str(int(val))
    except (TypeError, ValueError):
        return default


def _fmt_bool(
    val: Any,
    true_label: str = "Yes",
    false_label: str = "No",
    unknown_label: str = "N/A",
) -> str:
    """Format an optional boolean cleanly."""
    if val is None:
        return unknown_label
    return true_label if bool(val) else false_label


def _fmt_dual_axis_ad(ad_obj: Any) -> str:
    """Format a DualAxisADResult dict into a concise status string."""
    ad = _as_dict(ad_obj)
    if not ad:
        return "Not Evaluated"
    status = _clean_text(ad.get("ad_status"), default="Unknown")
    max_tc = ad.get("max_tanimoto")
    pc_in = ad.get("physchem_in_domain")
    parts: list[str] = [status]
    meta: list[str] = []
    if max_tc is not None:
        meta.append(f"maxTC={_fmt_num(max_tc, 2)}")
    if pc_in is not None:
        meta.append("PC:OK" if bool(pc_in) else "PC:OOD")
    if meta:
        parts.append(f"({', '.join(meta)})")
    return " ".join(parts)


def _lookup_endpoint_metrics(
    ep_obj: Any,
    endpoint_keys: Sequence[str],
    manifest_endpoints: dict[str, Any],
) -> dict[str, Any]:
    """Retrieve scaffold/frontier validation metrics from endpoint or training_manifest."""
    ep = _as_dict(ep_obj)
    cal = _as_dict(ep.get("calibration_metrics"))
    merged: dict[str, Any] = {}
    if isinstance(manifest_endpoints, dict):
        lower_map = {str(k).lower(): v for k, v in manifest_endpoints.items()}
        for key in endpoint_keys:
            entry = manifest_endpoints.get(key) or lower_map.get(str(key).lower())
            if isinstance(entry, dict):
                m = entry.get("metrics") if isinstance(entry.get("metrics"), dict) else entry
                if isinstance(m, dict):
                    merged.update(m)
                    break
    if cal:
        merged.update(cal)
    return merged


def _fmt_split_metrics(split_metrics: Any, task_type: str = "classification") -> str:
    """Format one validation split (Scaffold or Frontier) compactly."""
    m = _as_dict(split_metrics)
    if not m:
        return "N/A"
    task = str(task_type or "classification").strip().lower()
    if task == "regression" or ("spearman" in m or "r2" in m or "rmse" in m) and "prc_auc" not in m:
        parts: list[str] = []
        if m.get("spearman") is not None:
            parts.append(f"rho={_fmt_num(m.get('spearman'), 2)}")
        if m.get("r2") is not None:
            parts.append(f"R2={_fmt_num(m.get('r2'), 2)}")
        if not parts and m.get("rmse") is not None:
            parts.append(f"RMSE={_fmt_num(m.get('rmse'), 2)}")
        return ", ".join(parts) if parts else "N/A"

    parts = []
    if m.get("prc_auc") is not None:
        parts.append(f"PRC={_fmt_num(m.get('prc_auc'), 2)}")
    elif m.get("roc_auc") is not None:
        parts.append(f"ROC={_fmt_num(m.get('roc_auc'), 2)}")
    if m.get("mcc") is not None:
        parts.append(f"MCC={_fmt_num(m.get('mcc'), 2)}")
    elif m.get("balanced_accuracy") is not None:
        parts.append(f"BA={_fmt_num(m.get('balanced_accuracy'), 2)}")
    return ", ".join(parts) if parts else "N/A"


def _pockdrug_tier(res_count: int, existing_tier: str = "") -> str:
    """Return PockDrug residue-count reliability tier (<10, 10-13, >=14)."""
    clean_existing = _clean_text(existing_tier, default="")
    if clean_existing:
        return f"{res_count} ({clean_existing})"
    if res_count < 10:
        return f"{res_count} (<10 Decoy)"
    if res_count < 14:
        return f"{res_count} (10-13 Borderline)"
    return f"{res_count} (>=14 Reliable)"


def _format_alert_names(alerts: Sequence[Any], limit: int = 6) -> str:
    """Summarize a list of alert dicts or strings cleanly."""
    if not alerts:
        return "No alerts triggered"
    names: list[str] = []
    for item in alerts:
        if isinstance(item, dict):
            label = (
                item.get("name")
                or item.get("alert_name")
                or item.get("alert_id")
                or item.get("description")
            )
            if label:
                names.append(_clean_text(label, default=""))
        elif item is not None:
            names.append(_clean_text(item, default=""))
    names = [n for n in names if n]
    if not names:
        return "No alerts triggered"
    if len(names) > limit:
        return f"{', '.join(names[:limit])} (+{len(names) - limit} more)"
    return ", ".join(names)


_TAB4_ADME_CANONICAL_ORDER: Tuple[Tuple[str, str, str], ...] = (
    ("caco2_wang", "Caco-2 Permeability (Wang)", "regression"),
    ("hia_hou", "Human Intestinal Absorption (Hou)", "classification"),
    ("pgp_broccatelli", "P-gp Efflux (Broccatelli)", "classification"),
    ("bbb_martins", "Blood-Brain Barrier (Martins)", "classification"),
    ("vdss_lombardo", "Volume of Distribution VDss (Lombardo)", "regression"),
    ("cyp2c9_veith", "CYP2C9 Inhibition (Veith)", "classification"),
    ("cyp2d6_veith", "CYP2D6 Inhibition (Veith)", "classification"),
    ("cyp3a4_veith", "CYP3A4 Inhibition (Veith)", "classification"),
    ("half_life_obach", "Terminal Half-Life (Obach)", "regression"),
    ("clearance_microsome_az", "Microsomal Clearance (AZ)", "regression"),
    ("clearance_hepatocyte_az", "Hepatocyte Clearance (AZ)", "regression"),
)


def build_safety_pdf(
    data: dict,
    plots: Optional[dict] = None,
    screenshots: Optional[list[str]] = None,
) -> bytes:
    """Build PDF report for Tab 4: Functional Pocket, QSAR/ADMET & Comprehensive Safety.

    Accepts a ``Tab4Report.to_dict()`` dictionary (or ``Tab4Report`` instance / plain dict)
    with optional auxiliary keys ``training_manifest``, ``nephro_neuro``, and
    ``sider_summary``. Sanitizes all text to Latin-1 and omits raw ``"None"`` strings.

    Wiki Traceability:
    - Functional Pocket Detection & Classification:
      ``wiki/binding-site-detection.md``, ``wiki/fpocket-and-mdpocket.md``,
      ``wiki/p2rank-pocket-detection.md``, ``wiki/pocket-druggability.md``,
      ``wiki/active-site-classification-mcsa.md``, ``wiki/allosteric-site-prediction.md``,
      ``wiki/cryptic-and-allosteric-pockets.md``
    - Structure Curation, QSAR, Dual-Axis AD & ADMET:
      ``wiki/chemical-structure-curation-rdkit.md``,
      ``wiki/qsar-modeling-and-oecd-principles.md``,
      ``wiki/applicability-domain-and-splitting.md``,
      ``wiki/molecular-ml-benchmarks-tdc-moleculenet.md``,
      ``wiki/admet-prediction-platforms.md``, ``wiki/daina-2017-swissadme.md``,
      ``wiki/chemical-screening-artifacts.md``
    - Multi-Endpoint Toxicity, AOPs, Clinical Safety & Off-Target / DDI:
      ``wiki/herg-cardiotoxicity.md``, ``wiki/dili-hepatotoxicity.md``,
      ``wiki/mutagenicity-ames-and-toxicophores.md``,
      ``wiki/acute-toxicity-ld50-ghs-and-protox.md``,
      ``wiki/adverse-outcome-pathways-aop.md``,
      ``wiki/clinical-toxicity-clintox-and-sider.md``,
      ``wiki/drug-drug-interaction-prediction.md``,
      ``wiki/off-target-prediction-sea-and-safety44.md``,
      ``wiki/bowes-2012-safety44-profiling.md``

    Args:
        data: Tab 4 report dictionary (``Tab4Report.to_dict()`` plus optional
            ``training_manifest``, ``nephro_neuro``, ``sider_summary``).
        plots: Optional dict mapping chart titles to matplotlib Figures, PNG bytes,
            ``io.BytesIO`` streams, or base64 data URLs.
        screenshots: Optional list of base64 PNG data URLs of 3D pocket views.

    Returns:
        Raw PDF document bytes starting with ``b"%PDF-"``.
    """
    payload = _as_dict(data)
    plots = plots or {}
    screenshots = screenshots or []

    ctx = _as_dict(payload.get("input_context"))
    curated = _as_dict(payload.get("curated_molecule"))
    pocket_rep = _as_dict(payload.get("pocket_report"))
    admet_rep = _as_dict(payload.get("admet_report"))
    herg_rep = _as_dict(payload.get("herg_report"))
    dili_rep = _as_dict(payload.get("dili_report"))
    ames_rep = _as_dict(payload.get("ames_report"))
    acute_rep = _as_dict(payload.get("acute_toxicity_report"))
    aop_rep = _as_dict(payload.get("aop_tox21_report"))
    clintox_rep = _as_dict(payload.get("clintox_report"))
    offtarget_rep = _as_dict(payload.get("off_target_report"))

    manifest = _as_dict(payload.get("training_manifest"))
    manifest_endpoints = _as_dict(manifest.get("endpoints"))
    nephro_neuro = _as_dict(payload.get("nephro_neuro"))
    sider_summary = _as_dict(payload.get("sider_summary"))

    pdb_id = _clean_text(ctx.get("pdb_id") or pocket_rep.get("pdb_id"), default="Unassigned")
    lig_name = _clean_text(ctx.get("ligand_name") or payload.get("ligand_name"), default="Query Ligand")
    inchikey = _clean_text(
        curated.get("inchikey") or admet_rep.get("inchikey"),
        default="Unavailable",
    )
    overall_tier = _clean_text(payload.get("overall_safety_tier"), default="Unknown")
    docked_class = _clean_text(pocket_rep.get("docked_pocket_class"), default="Unassigned")
    docked_conf = _clean_text(pocket_rep.get("docked_pocket_confidence"), default="Low")
    docked_drugg = pocket_rep.get("docked_pocket_druggability")
    runtime_ms = payload.get("runtime_ms")

    pdf = BioBioPDF(doc_category="Functional Pocket, QSAR & Comprehensive Safety")
    pdf.add_page()

    # ── 1. Report Banner & Executive Decision Summary ────────────────────────
    title = _clean_text(
        payload.get("title"),
        default="Functional Pocket, QSAR & Comprehensive Safety Report",
    )
    subtitle_parts: list[str] = []
    if pdb_id != "Unassigned":
        subtitle_parts.append(f"Target PDB: {pdb_id}")
    if lig_name != "Query Ligand" or ctx.get("ligand_name"):
        subtitle_parts.append(f"Ligand: {lig_name}")
    if inchikey != "Unavailable":
        subtitle_parts.append(f"InChIKey: {inchikey}")
    subtitle = (
        "  |  ".join(subtitle_parts)
        if subtitle_parts
        else "Tab 4 Integrated Pocket Function, ADMET, Multi-Endpoint Toxicity & Off-Target Assessment"
    )
    pdf.add_report_banner(title, subtitle)

    pdf.add_section_header("1. Executive Decision Summary")

    docked_summary_val = f"{docked_class} ({docked_conf} confidence)"
    if docked_drugg is not None:
        docked_summary_val += f", Druggability {_fmt_num(docked_drugg, 2)}"

    exec_kpis: list[Tuple[str, Any]] = [
        ("Target PDB", pdb_id),
        ("Ligand Name", lig_name),
        ("Curated InChIKey", inchikey),
        ("Overall Safety Tier", overall_tier),
        ("Docked Pocket Class & Confidence", docked_summary_val),
        ("Analysis Runtime", _fmt_num(runtime_ms, 1, " ms", default="N/A")),
    ]
    if ctx.get("daily_dose_mg") is not None:
        exec_kpis.append(("Daily Dose Input", _fmt_num(ctx.get("daily_dose_mg"), 1, " mg/day")))
    if ctx.get("free_cmax_uM") is not None:
        exec_kpis.append(("Free Cmax Input", _fmt_num(ctx.get("free_cmax_uM"), 3, " uM")))
    if ctx.get("is_covalent_intended"):
        exec_kpis.append(("Covalent Mode", "Intended Covalent Inhibitor"))
    pdf.add_wrapped_kv_grid(exec_kpis, cols=3)

    pdf.add_callout(
        "Core Decision Question: Will the docked ligand inhibit/modulate through this pocket, "
        "and is it pharmacologically safe? The synthesis below integrates functional pocket "
        "classification, ChEMBL-curated Tier-1/Tier-2 ADMET with Dual-Axis Applicability Domain, "
        "ICH-aligned toxicity models, and Safety44/SIDER 4 secondary pharmacology.",
        label="EXECUTIVE DECISION FRAMEWORK",
    )

    exec_bullets = [
        _clean_text(item, default="")
        for item in (payload.get("executive_summary") or [])
        if item is not None and str(item).strip()
    ]
    exec_bullets = [b for b in exec_bullets if b]
    if not exec_bullets:
        exec_bullets = [
            f"Docked pocket classification: {docked_summary_val} (Target: {pdb_id}).",
            f"Overall pharmacological safety triage tier: {overall_tier}.",
        ]
    pdf.add_bullet_list(exec_bullets, font_size=8.2)

    top_warnings = [
        _clean_text(w, default="")
        for w in (payload.get("warnings") or [])
        if w is not None and str(w).strip()
    ]
    top_warnings = [w for w in top_warnings if w]
    if top_warnings:
        pdf.add_callout(" | ".join(top_warnings[:4]), label="PIPELINE WARNINGS")

    # ── 2. Curated Compound & Tier-1 Drug-Likeness ───────────────────────────
    pdf.add_section_header("2. Curated Compound & Tier-1 Drug-Likeness")

    std_smiles = _clean_text(
        curated.get("standardized_smiles")
        or admet_rep.get("standardized_smiles")
        or ctx.get("raw_smiles"),
        default="Not provided",
    )
    curation_kpis: list[Tuple[str, Any]] = [
        ("Standard InChIKey", inchikey),
        ("Curation Backend", _clean_text(curated.get("pipeline_backend"), default="chembl_structure_pipeline")),
        ("Checker Max Score", _fmt_int(curated.get("checker_max_score"), default="0")),
        ("Salts Stripped", _fmt_bool(curated.get("salts_stripped"), unknown_label="No")),
        ("Connectivity Block", _clean_text(curated.get("inchikey_connectivity"), default="N/A")),
        (
            "Inorganic/Organometallic Exclusion",
            (
                f"EXCLUDED ({_clean_text(curated.get('exclude_reason'), default='flagged')})"
                if curated.get("exclude_flag")
                else "Passed (Organic Parent)"
            ),
        ),
    ]
    pdf.add_wrapped_kv_grid(curation_kpis, cols=3)

    # Wrapped standardized SMILES box
    pdf.set_font("Helvetica", "B", 7.5)
    pdf.set_text_color(100, 116, 139)
    pdf.cell(0, 4, "STANDARDIZED SMILES", new_x="LMARGIN", new_y="NEXT")
    pdf.set_font("Courier", "", 7.5)
    pdf.set_fill_color(248, 250, 252)
    pdf.set_draw_color(203, 213, 225)
    pdf.set_text_color(15, 23, 42)
    pdf.multi_cell(pdf.epw, 4.0, std_smiles, fill=True, border=1, wrapmode="CHAR")
    pdf.ln(2)

    physchem = _as_dict(admet_rep.get("physchem"))
    dl = _as_dict(admet_rep.get("drug_likeness"))
    boiled = _as_dict(admet_rep.get("boiled_egg"))

    esol_val = admet_rep.get("esol_log_s", physchem.get("esol_log_s"))
    esol_cls = _clean_text(
        admet_rep.get("esol_solubility_class") or physchem.get("esol_solubility_class"),
        default="",
    )
    esol_display = (
        f"{_fmt_num(esol_val, 2)} ({esol_cls})"
        if esol_val is not None and esol_cls
        else _fmt_num(esol_val, 2)
    )
    boiled_region = _clean_text(boiled.get("region"), default="Not evaluated")
    pgp_marker = _clean_text(boiled.get("pgp_marker"), default="")
    if not pgp_marker and boiled.get("pgp_substrate") is not None:
        pgp_marker = "PGP+ (Efflux Substrate)" if boiled.get("pgp_substrate") else "PGP- (Non-Substrate)"
    boiled_display = f"{boiled_region} | {pgp_marker}" if pgp_marker else boiled_region

    physchem_kpis: list[Tuple[str, Any]] = [
        ("Molecular Weight (MW)", _fmt_num(physchem.get("mw"), 1, " Da")),
        ("WLOGP (Lipophilicity)", _fmt_num(physchem.get("wlogp", physchem.get("logp")), 2)),
        ("TPSA (incl. S/P)", _fmt_num(physchem.get("tpsa"), 1, " Angstrom^2")),
        ("HBD / HBA", f"{_fmt_int(physchem.get('hbd'))} / {_fmt_int(physchem.get('hba'))}"),
        ("Rotatable Bonds", _fmt_int(physchem.get("rotatable_bonds"))),
        ("Fraction Csp3 (Fsp3)", _fmt_num(physchem.get("fsp3"), 3)),
        ("QED Score", _fmt_num(dl.get("qed"), 3)),
        ("Ertl SA Score (1-10)", _fmt_num(admet_rep.get("sa_score", dl.get("sa_score")), 2)),
        ("Abbott Bioavailability", _fmt_num(admet_rep.get("bioavailability_score", dl.get("bioavailability_score")), 2)),
        ("ESOL logS & Class", esol_display),
        ("BOILED-Egg & P-gp", boiled_display),
    ]
    pdf.add_subsection_header("Physicochemical Properties & Oral Bioavailability")
    pdf.add_wrapped_kv_grid(physchem_kpis, cols=3)

    # Drug-Likeness Rules Table
    rule_specs = (
        ("lipinski", "Lipinski (Rule of 5)"),
        ("veber", "Veber"),
        ("egan", "Egan"),
        ("ghose", "Ghose"),
        ("muegge", "Muegge"),
    )
    rule_rows: list[list[str]] = []
    for r_key, r_label in rule_specs:
        rule_obj = _as_dict(dl.get(r_key))
        if not rule_obj:
            continue
        passed = rule_obj.get("passed")
        status = "PASS" if passed is True else ("FAIL" if passed is False else "N/A")
        viols = _fmt_int(rule_obj.get("violations"), default="0")
        criteria = rule_obj.get("violated_criteria") or []
        crit_txt = "; ".join(_clean_text(c, default="") for c in criteria if c) or "All criteria satisfied"
        rule_rows.append([r_label, status, viols, crit_txt])

    if rule_rows:
        pdf.add_subsection_header("Medicinal-Chemistry Drug-Likeness Rules")
        pdf.add_wrapped_table(
            headers=["Rule Filter", "Status", "Violations", "Violated Criteria / Notes"],
            rows=rule_rows,
            col_widths=[36, 18, 20, 106],
            alignments=["L", "C", "C", "L"],
        )

    # Screening Artifacts (PAINS, Brenk, Colloidal Aggregator)
    pains_alerts = admet_rep.get("pains_alerts") or []
    brenk_alerts = admet_rep.get("brenk_alerts") or []
    agg_risk = _as_dict(admet_rep.get("aggregator_risk"))
    agg_level = _clean_text(agg_risk.get("risk_level"), default="Low")
    agg_scaffolds = agg_risk.get("matched_scaffolds") or []
    agg_detail = f"Risk: {agg_level}"
    if agg_risk.get("physchem_triad_triggered"):
        agg_detail += " (logP>3.5, MW>=300, TPSA<75 triad)"
    if agg_scaffolds:
        agg_detail += f"; scaffolds: {', '.join(_clean_text(s) for s in agg_scaffolds)}"

    pdf.add_subsection_header("Screening Artifacts & Triage Guardrails")
    artifact_rows = [
        ["PAINS (A/B/C, 481 SMARTS)", str(len(pains_alerts)), _format_alert_names(pains_alerts)],
        ["Brenk (105 SMARTS)", str(len(brenk_alerts)), _format_alert_names(brenk_alerts)],
        ["Colloidal Aggregator Heuristic", agg_level, agg_detail],
    ]
    pdf.add_wrapped_table(
        headers=["Screening Filter", "Count / Level", "Matched Alerts & Physicochemical Flags"],
        rows=artifact_rows,
        col_widths=[48, 26, 106],
        alignments=["L", "C", "L"],
    )
    pdf.add_callout(
        "Triage Guardrail: PAINS and Brenk structural alerts are medicinal-chemistry triage flags "
        "ONLY and must NOT blindly reject genuine target-specific hits or intentionally covalent "
        "inhibitors. The colloidal aggregator screen is an offline physicochemical/scaffold heuristic "
        "(NOT a live Shoichet Aggregator Advisor lookup); verify flagged compounds with a 0.01% "
        "Triton X-100 (or Tween-20) non-ionic detergent counter-screen.",
        label="SCREENING ARTIFACT & COVALENT GUARDRAIL",
    )

    # ── 3. Functional Pocket Classification ──────────────────────────────────
    pdf.add_section_header("3. Functional Pocket Classification")

    pockets_list = pocket_rep.get("pockets") or []
    md_frames = int(pocket_rep.get("md_frames_analyzed") or 0)
    pocket_kpis: list[Tuple[str, Any]] = [
        ("Detection Engine", _clean_text(pocket_rep.get("engine_used"), default="PurePython-AlphaSphere")),
        ("Docked Pocket ID", _clean_text(pocket_rep.get("docked_pocket_id"), default="Unassigned")),
        ("Docked Functional Class", docked_class),
        ("Classification Confidence", docked_conf),
        ("Docked Druggability", _fmt_num(docked_drugg, 3)),
        ("MD Frames Analyzed", f"{md_frames} frames" if md_frames > 0 else "0 (Static crystal structure)"),
    ]
    pdf.add_wrapped_kv_grid(pocket_kpis, cols=3)

    if pockets_list:
        pocket_rows: list[list[str]] = []
        for idx, p_item in enumerate(pockets_list, start=1):
            p = _as_dict(p_item)
            pid = _clean_text(p.get("pocket_id"), default=f"P{idx}")
            if p.get("is_docked_pocket"):
                pid = f"{pid} [DOCKED]"
            rank_s = _fmt_int(p.get("rank", idx))
            f_cls = _clean_text(p.get("functional_class"), default="Unclassified")
            conf_s = _clean_text(p.get("confidence_badge"), default="Low")
            d_score = _fmt_num(p.get("druggability_score"), 2)
            d_sd = p.get("druggability_sd")
            drugg_s = f"{d_score} +/- {_fmt_num(d_sd, 2)}" if d_sd is not None else d_score
            res_cnt = int(p.get("residue_count") or len(p.get("residues") or []))
            res_tier_s = _pockdrug_tier(res_cnt, p.get("residue_tier", ""))
            ad_inlier_s = _fmt_bool(p.get("ad_inlier"), true_label="Inlier", false_label="Outlier")

            ev_parts: list[str] = []
            if p.get("ligand_overlap_ppc_a") is not None:
                ev_parts.append(f"PPC={_fmt_num(p.get('ligand_overlap_ppc_a'), 1, 'A')}")
            if p.get("mcsa_overlap"):
                ev_parts.append(f"M-CSA({len(p['mcsa_overlap'])})")
            if p.get("uniprot_overlap"):
                ev_parts.append(f"UniProt({len(p['uniprot_overlap'])})")
            if p.get("co_crystal_overlap"):
                ev_parts.append(f"RefLig({len(p['co_crystal_overlap'])})")
            allo_s = p.get("allosteric_score")
            if allo_s is not None and float(allo_s) > 0:
                ev_parts.append(f"Allo={_fmt_num(allo_s, 2)}")
            md_occ = p.get("md_occupancy_frac")
            if md_occ is not None:
                ev_parts.append(f"MD={_fmt_num(float(md_occ) * 100.0, 0, '%')}")
            overlap_str = "; ".join(ev_parts) if ev_parts else "Geometry-only"

            pocket_rows.append([rank_s, pid, f_cls, conf_s, drugg_s, res_tier_s, ad_inlier_s, overlap_str])

        pdf.add_wrapped_table(
            headers=[
                "Rank",
                "Pocket ID",
                "Functional Class",
                "Conf.",
                "Drugg. +/- SD",
                "Res / PockDrug Tier",
                "AD",
                "Overlap / Allo / MD",
            ],
            rows=pocket_rows,
            col_widths=[11, 21, 35, 14, 21, 27, 13, 38],
            alignments=["C", "L", "L", "C", "C", "L", "C", "L"],
            max_rows=15,
        )
    else:
        pdf.add_callout("No binding pockets were reported for this receptor structure.", label="POCKET STATUS")

    pocket_warnings: list[str] = [
        "PockDrug Residue Guardrail: Cavities with <10 lining residues are flagged as likely decoy/inert pockets; 10-13 residues are borderline; >=14 residues provide reliable druggability estimation."
    ]
    if 0 < md_frames < 200:
        pocket_warnings.append(
            f"Insufficient MD Ensemble Sampling: Only {md_frames} MD frames analyzed (<200 frame threshold required for cryptic pocket opening/occupancy stability)."
        )
    elif md_frames == 0:
        pocket_warnings.append(
            "Static Crystal Snapshot: No MD trajectory frames supplied (0 frames; >=200 MD frames recommended to detect cryptic/transient allosteric pockets)."
        )
    seen_pw: set[str] = set()
    for w in list(pocket_rep.get("warnings") or []):
        cw = _clean_text(w, default="")
        if cw and cw not in seen_pw:
            seen_pw.add(cw)
            pocket_warnings.append(cw)
    for p_item in pockets_list[:5]:
        for w in list(_as_dict(p_item).get("warnings") or []):
            cw = _clean_text(w, default="")
            if cw and cw not in seen_pw:
                seen_pw.add(cw)
                pocket_warnings.append(cw)
    pdf.add_callout(" | ".join(pocket_warnings[:6]), label="POCKET GUARDRAILS & WARNINGS")

    # ── 4. Tier-2 ADMET & Dual-Axis Applicability Domain ─────────────────────
    pdf.add_section_header("4. Tier-2 ADMET & Dual-Axis Applicability Domain")

    ad_summary = _as_dict(admet_rep.get("ad_summary"))
    if ad_summary:
        ad_kpis: list[Tuple[str, Any]] = [
            ("Overall Dual-Axis AD Status", _clean_text(ad_summary.get("ad_status"), default="Unknown")),
            ("Confidence Tier", _clean_text(ad_summary.get("confidence_tier"), default="Unknown")),
            ("Max ECFP4 Tanimoto", _fmt_num(ad_summary.get("max_tanimoto"), 3)),
            ("Physchem Density In-Domain", _fmt_bool(ad_summary.get("physchem_in_domain"))),
        ]
        pdf.add_wrapped_kv_grid(ad_kpis, cols=4)

    adme_endpoints = _as_dict(admet_rep.get("endpoints"))
    adme_rows: list[list[str]] = []
    seen_adme: set[str] = set()

    for ep_key, display_name, default_task in _TAB4_ADME_CANONICAL_ORDER:
        seen_adme.add(ep_key)
        ep = _as_dict(adme_endpoints.get(ep_key))
        task_type = str(ep.get("task_type") or default_task).lower()
        metrics = _lookup_endpoint_metrics(ep, [ep_key], manifest_endpoints)

        if not ep or (ep.get("prediction") is None and ep.get("probability") is None and ep.get("value") is None):
            pred_str = "Unavailable"
            risk_str = _clean_text(ep.get("risk_level"), default="Unavailable")
            ad_str = "Not Evaluated"
        else:
            if task_type == "classification" and ep.get("probability") is not None:
                lbl = "Pos" if ep.get("prediction") in (1, True, "1", "Positive") else "Neg"
                pred_str = f"p={_fmt_num(ep.get('probability'), 3)} ({lbl})"
            else:
                val = ep.get("value", ep.get("prediction"))
                units = _clean_text(ep.get("units"), default="")
                pred_str = f"{_fmt_num(val, 2)} {units}".strip() if units and units != "N/A" else _fmt_num(val, 2)
            risk_str = _clean_text(ep.get("risk_level"), default="Unknown")
            ad_str = _fmt_dual_axis_ad(ep.get("ad_result"))

        scaf_str = _fmt_split_metrics(metrics.get("scaffold"), task_type)
        front_str = _fmt_split_metrics(metrics.get("frontier"), task_type)
        adme_rows.append([display_name, pred_str, risk_str, ad_str, scaf_str, front_str])

    # Include any extra ADME endpoints not in the canonical 11
    for ep_key, ep_val in adme_endpoints.items():
        if ep_key in seen_adme:
            continue
        ep = _as_dict(ep_val)
        task_type = str(ep.get("task_type") or "classification").lower()
        metrics = _lookup_endpoint_metrics(ep, [ep_key], manifest_endpoints)
        if task_type == "classification" and ep.get("probability") is not None:
            pred_str = f"p={_fmt_num(ep.get('probability'), 3)}"
        else:
            pred_str = _fmt_num(ep.get("value", ep.get("prediction")), 2)
        adme_rows.append([
            _clean_text(ep_key),
            pred_str,
            _clean_text(ep.get("risk_level"), default="Unknown"),
            _fmt_dual_axis_ad(ep.get("ad_result")),
            _fmt_split_metrics(metrics.get("scaffold"), task_type),
            _fmt_split_metrics(metrics.get("frontier"), task_type),
        ])

    pdf.add_wrapped_table(
        headers=[
            "ADME Endpoint",
            "Prediction",
            "Risk / Label",
            "Dual-Axis AD",
            "Scaffold Val.",
            "Frontier Val.",
        ],
        rows=adme_rows,
        col_widths=[40, 26, 20, 34, 30, 30],
        alignments=["L", "C", "C", "L", "C", "C"],
        max_rows=20,
    )
    pdf.add_callout(
        "Dual-Axis Applicability Domain & Structural-Frontier Uncertainty: Every prediction pairs "
        "Morgan/ECFP4 Tanimoto similarity with physicochemical descriptor density (never relying on "
        "Scaffold Split alone). Under Zheng et al. (2026) Structural-Frontier splitting, pharmacokinetic "
        "endpoints -- especially Terminal Half-Life (Obach) and Hepatocyte Clearance (AZ) -- exhibit "
        "substantially higher extrapolation uncertainty on novel scaffolds and must be verified experimentally.",
        label="ADMET VALIDATION & FRONTIER PROVENANCE",
    )

    # ── 5. Comprehensive Multi-Endpoint Toxicity ─────────────────────────────
    pdf.add_section_header("5. Comprehensive Multi-Endpoint Toxicity")

    # 5.1 hERG Cardiotoxicity
    pdf.add_subsection_header("5.1 hERG Cardiotoxicity (ICH S7B / KCNH2)")
    herg_metrics = _lookup_endpoint_metrics(herg_rep.get("prediction"), ["herg"], manifest_endpoints)
    ise_adl = herg_rep.get("ise_adl_level")
    ise_cl = herg_rep.get("ise_cl_level")
    if ise_adl is not None and ise_cl is not None:
        hi_conf = (int(ise_adl), int(ise_cl)) in {(0, 4), (0, 5), (1, 5)}
        ise_str = f"ADL={ise_adl}, CL={ise_cl} ({'High-Conf Stratum' if hi_conf else 'Standard Stratum'})"
    else:
        ise_str = "Not Evaluated"

    margin_fold = herg_rep.get("safety_margin_fold")
    margin_ok = herg_rep.get("safety_margin_adequate")
    if margin_fold is not None:
        margin_str = f"{_fmt_num(margin_fold, 1)}x ({'Adequate >=30x' if margin_ok else 'Inadequate <30x'})"
    else:
        margin_str = "Free Cmax not supplied (>=30x ICH S7B margin unverified)"

    sb_trig = bool(herg_rep.get("sb_docking_triggered"))
    sb_score = herg_rep.get("sb_7cn1_mean_score")
    if sb_trig:
        sb_str = (
            f"TRIGGERED (maxTC < 0.50; 7CN1 mean={_fmt_num(sb_score, 2)} kcal/mol)"
            if sb_score is not None
            else "TRIGGERED (maxTC < 0.50 -- run cryo-EM 7CN1 multi-pose docking)"
        )
    else:
        sb_str = "Not triggered (maxTC >= 0.50; 7CN1 fallback reserved for maxTC < 0.50)"

    herg_kpis: list[Tuple[str, Any]] = [
        ("hERG Risk Level", _clean_text(herg_rep.get("risk_level"), default="Unknown")),
        ("MBDS Blocker Probability", _fmt_num(herg_rep.get("probability"), 3)),
        ("Predicted IC50 / pIC50", f"{_fmt_num(herg_rep.get('predicted_ic50_uM'), 2, ' uM')} (pIC50={_fmt_num(herg_rep.get('predicted_pic50'), 2)})"),
        ("ISE-map (ADL, CL)", ise_str),
        ("Dual-Axis AD", _fmt_dual_axis_ad(herg_rep.get("ad_result"))),
        (">=30x Free-Cmax Margin", margin_str),
        ("Cryo-EM 7CN1 Trigger", sb_str),
        ("Scaffold / Frontier Val.", f"Scaf: {_fmt_split_metrics(herg_metrics.get('scaffold'))} | Front: {_fmt_split_metrics(herg_metrics.get('frontier'))}"),
    ]
    pdf.add_wrapped_kv_grid(herg_kpis, cols=2)
    herg_notes = list(herg_rep.get("mitigation_notes") or [])
    if herg_rep.get("borderline_10uM_flag"):
        herg_notes.insert(0, "Borderline 10 uM (pK ~ 5.0 +/- 0.5) zone: confirm potency by automated patch-clamp.")
    if herg_notes:
        pdf.add_bullet_list(herg_notes[:5], font_size=7.8)

    # 5.2 DILI Hepatotoxicity
    pdf.add_subsection_header("5.2 DILI Hepatotoxicity (DILIst / DILIrank & Liver AOPs)")
    dili_metrics = _lookup_endpoint_metrics(dili_rep.get("prediction"), ["dili"], manifest_endpoints)
    ro2_trig = dili_rep.get("rule_of_two_triggered")
    ro2_dose = dili_rep.get("rule_of_two_daily_dose_mg")
    ro2_logp = dili_rep.get("rule_of_two_logp")
    if ro2_trig is True:
        ro2_str = f"TRIGGERED (dose={_fmt_num(ro2_dose, 1, ' mg/day')} >=100 & logP={_fmt_num(ro2_logp, 2)} >=3.0)"
    elif ro2_trig is False:
        ro2_str = f"Not Triggered (dose={_fmt_num(ro2_dose, 1, ' mg/day')}, logP={_fmt_num(ro2_logp, 2)})"
    else:
        ro2_str = f"Dose omitted (logP={_fmt_num(ro2_logp, 2)}; Rule-of-Two requires daily dose >=100 mg/day & logP >=3.0)"

    dili_kpis: list[Tuple[str, Any]] = [
        ("DILI Risk Level", _clean_text(dili_rep.get("risk_level"), default="Unknown")),
        ("DILIst/DILIrank Probability", _fmt_num(dili_rep.get("probability"), 3)),
        ("Rule-of-Two (RO2)", ro2_str),
        ("Dual-Axis AD", _fmt_dual_axis_ad(dili_rep.get("ad_result"))),
        ("HILI Botanical Drift Flag", _fmt_bool(dili_rep.get("hili_botanical_drift_flag"), unknown_label="No")),
        ("Scaffold / Frontier Val.", f"Scaf: {_fmt_split_metrics(dili_metrics.get('scaffold'))} | Front: {_fmt_split_metrics(dili_metrics.get('frontier'))}"),
    ]
    pdf.add_wrapped_kv_grid(dili_kpis, cols=2)

    bsep = _as_dict(dili_rep.get("bsep_inhibition"))
    nrf2 = _as_dict(dili_rep.get("nrf2_oxidative_stress"))
    mito = _as_dict(dili_rep.get("mitochondrial_toxicity"))
    rm_alerts = dili_rep.get("reactive_metabolite_alerts") or []
    liver_aop_rows = [
        ["BSEP Inhibition (AOP 27)", _clean_text(bsep.get("risk_level"), default="Not Evaluated"), _clean_text((bsep.get("evidence_notes") or [""])[0], default="Transporter cholestasis screen")],
        ["Nrf2 / ARE Oxidative Stress (AOP 220)", _clean_text(nrf2.get("risk_level"), default="Not Evaluated"), f"Prob: {_fmt_num(nrf2.get('probability'), 3)}"],
        ["Mitochondrial Toxicity (AOP 273)", _clean_text(mito.get("risk_level"), default="Not Evaluated"), f"Prob: {_fmt_num(mito.get('probability'), 3)}"],
        ["Reactive Metabolite Alerts", str(len(rm_alerts)), _format_alert_names(rm_alerts)],
    ]
    pdf.add_wrapped_table(
        headers=["Liver AOP Mechanism", "Signal / Count", "Details"],
        rows=liver_aop_rows,
        col_widths=[56, 30, 94],
        alignments=["L", "C", "L"],
    )
    pdf.add_callout(
        "DILI External Sensitivity & Idiosyncratic Caveat: Even state-of-the-art structure-based DILI "
        "models plateau at ~55-65% external sensitivity because immune-mediated / idiosyncratic DILI "
        "(iDILI, HLA-linked) cannot be predicted from chemical structure alone.",
        label="DILI SCIENTIFIC GUARDRAIL",
    )

    # 5.3 Mutagenicity (AMES — ICH M7)
    pdf.add_subsection_header("5.3 Mutagenicity (AMES -- ICH M7 Two-System Consensus)")
    ames_metrics = _lookup_endpoint_metrics(ames_rep.get("prediction"), ["ames"], manifest_endpoints)
    ames_alerts = ames_rep.get("toxicophore_alerts") or []
    steric_exc = ames_rep.get("steric_detoxification_exceptions") or []
    ames_kpis: list[Tuple[str, Any]] = [
        ("ICH M7 Consensus", _clean_text(ames_rep.get("ich_m7_consensus"), default="Inconclusive")),
        ("AMES Risk Level", _clean_text(ames_rep.get("risk_level"), default="Unknown")),
        ("QSAR Probability", _fmt_num(ames_rep.get("probability"), 3)),
        ("Dual-Axis AD", _fmt_dual_axis_ad(ames_rep.get("ad_result"))),
        ("3D Planarity (PBF / Spherocity)", f"PBF={_fmt_num(ames_rep.get('planarity_pbf'), 3)} / Spherocity={_fmt_num(ames_rep.get('spherocity_index'), 3)}"),
        ("Scaffold / Frontier Val.", f"Scaf: {_fmt_split_metrics(ames_metrics.get('scaffold'))} | Front: {_fmt_split_metrics(ames_metrics.get('frontier'))}"),
        ("Toxicophore Alerts", f"{len(ames_alerts)} ({_format_alert_names(ames_alerts, limit=4)})"),
        ("Ortho-Steric Detox. Exceptions", "; ".join(_clean_text(e) for e in steric_exc) if steric_exc else "No steric exceptions applied"),
    ]
    pdf.add_wrapped_kv_grid(ames_kpis, cols=2)
    pdf.add_callout(
        "ICH M7 Scope Guardrail: The bacterial Ames assay and Ames QSAR models assess point/frameshift "
        "mutagenicity ONLY and do NOT cover clastogenicity or aneugenicity (structural/numerical "
        "chromosomal damage requires dedicated in vitro micronucleus or chromosome aberration assays).",
        label="AMES GENOTOXICITY SCOPE LIMITATION",
    )

    # 5.4 Acute Oral Toxicity (LD50 / UN GHS Rev. 10)
    pdf.add_subsection_header("5.4 Acute Oral Toxicity (Rodent LD50 & UN GHS Rev. 10)")
    acute_metrics = _lookup_endpoint_metrics(acute_rep.get("prediction"), ["ld50_zhu", "LD50_Zhu"], manifest_endpoints)
    ghs_cls = acute_rep.get("ghs_class")
    ghs_lbl = _clean_text(acute_rep.get("ghs_label"), default="")
    ghs_display = ghs_lbl if ghs_lbl else (f"GHS Class {ghs_cls}" if ghs_cls is not None else "Unassigned")
    acute_kpis: list[Tuple[str, Any]] = [
        ("Acute Toxicity Risk", _clean_text(acute_rep.get("risk_level"), default="Unknown")),
        ("Predicted Oral LD50", f"{_fmt_num(acute_rep.get('predicted_ld50_mg_kg'), 1, ' mg/kg')} (-log10={_fmt_num(acute_rep.get('predicted_log_ld50'), 3)})"),
        ("UN GHS Rev. 10 Class (I-VI)", ghs_display),
        ("WHO Highly Toxic (<5 mg/kg)", _fmt_bool(acute_rep.get("who_highly_toxic_flag"), true_label="ALERT (<5 mg/kg)", false_label="No")),
        ("Dual-Axis AD", _fmt_dual_axis_ad(acute_rep.get("ad_result"))),
        ("Scaffold / Frontier Val.", f"Scaf: {_fmt_split_metrics(acute_metrics.get('scaffold'), 'regression')} | Front: {_fmt_split_metrics(acute_metrics.get('frontier'), 'regression')}"),
    ]
    pdf.add_wrapped_kv_grid(acute_kpis, cols=2)

    analogs = acute_rep.get("top3_analogs") or []
    if analogs:
        analog_rows: list[list[str]] = []
        for idx, a_obj in enumerate(analogs[:3], start=1):
            a = _as_dict(a_obj)
            analog_rows.append([
                _fmt_int(a.get("rank", idx)),
                _fmt_num(a.get("tanimoto"), 3),
                _fmt_num(a.get("ld50_mg_kg"), 1, " mg/kg"),
                _clean_text(a.get("ghs_label") or a.get("ghs_class"), default="N/A"),
                _clean_text(a.get("smiles") or a.get("inchikey"), default="N/A"),
            ])
        pdf.add_wrapped_table(
            headers=["Rank", "ECFP4 Tanimoto", "Analog LD50", "GHS Class", "Nearest Training Analog (SMILES / ID)"],
            rows=analog_rows,
            col_widths=[13, 25, 28, 28, 86],
            alignments=["C", "C", "C", "C", "L"],
        )

    # 5.5 Pathway / AOP Screening (Tox21 12 Pathways)
    pdf.add_subsection_header("5.5 Pathway / AOP Screening (Tox21 12 Pathways: 7 NR + 5 SR)")
    active_nr = int(aop_rep.get("active_nr_count") or 0)
    active_sr = int(aop_rep.get("active_sr_count") or 0)
    aop_kpis: list[Tuple[str, Any]] = [
        ("Pathway / AOP Risk Level", _clean_text(aop_rep.get("risk_level"), default="Unknown")),
        ("Active Nuclear Receptors (NR)", f"{active_nr} / 7"),
        ("Active Stress Responses (SR)", f"{active_sr} / 5"),
        ("Active MIE Hits", str(len(aop_rep.get("mie_hits") or []))),
    ]
    pdf.add_wrapped_kv_grid(aop_kpis, cols=4)

    mie_hits = aop_rep.get("mie_hits") or []
    linked_aops = aop_rep.get("linked_aops") or []
    if mie_hits:
        aop_by_assay = {_clean_text(_as_dict(x).get("assay"), default=""): _as_dict(x) for x in linked_aops}
        mie_rows: list[list[str]] = []
        for h_obj in mie_hits:
            h = _as_dict(h_obj)
            assay = _clean_text(h.get("assay"))
            linked = aop_by_assay.get(assay, {})
            mie_rows.append([
                assay,
                _clean_text(h.get("group"), default="N/A"),
                _fmt_num(h.get("probability"), 3),
                _clean_text(h.get("ad_status"), default="N/A"),
                _clean_text(linked.get("aop_id"), default="OECD AOP"),
                _clean_text(h.get("mie") or linked.get("adverse_outcome"), default="Active MIE"),
            ])
        pdf.add_wrapped_table(
            headers=["Tox21 Assay", "Group", "Prob.", "AD", "AOP ID", "Molecular Initiating Event (MIE)"],
            rows=mie_rows,
            col_widths=[26, 13, 15, 22, 24, 80],
            alignments=["L", "C", "C", "C", "L", "L"],
        )
    elif aop_rep.get("tox21_endpoints"):
        pdf.add_bullet_list(
            ["All evaluated Tox21 pathways (7 Nuclear Receptor + 5 Stress Response) scored below active threshold."],
            font_size=7.8,
        )

    pdf.add_callout(
        "MIE/Tox21 activation or structural alerts alone do NOT guarantee an in vivo apical adverse "
        "outcome. Pathway hits represent Molecular Initiating Events (MIEs) requiring dose-exposure "
        "and downstream Key Event confirmation.",
        label="OECD AOP NON-APICAL GUARDRAIL",
    )

    # 5.6 Clinical Toxicity (ClinTox / PrOCTOR) & Nephro/Neuro Mechanistic Screen
    pdf.add_subsection_header("5.6 Clinical Toxicity (ClinTox / PrOCTOR) & Nephro/Neuro Screen")
    clintox_metrics = _lookup_endpoint_metrics(clintox_rep.get("prediction"), ["clintox", "ClinTox"], manifest_endpoints)
    clintox_kpis: list[Tuple[str, Any]] = [
        ("ClinTox Risk Level", _clean_text(clintox_rep.get("risk_level"), default="Unknown")),
        ("ClinTox Failure Probability", _fmt_num(clintox_rep.get("clintox_probability"), 3)),
        ("PrOCTOR-like Log2 Odds", _fmt_num(clintox_rep.get("proctor_score"), 2)),
        ("Target Biology Features Used", _fmt_bool(clintox_rep.get("proctor_used_target_biology"), unknown_label="No")),
        ("Dual-Axis AD", _fmt_dual_axis_ad(clintox_rep.get("ad_result"))),
        ("Scaffold / Frontier Val.", f"Scaf: {_fmt_split_metrics(clintox_metrics.get('scaffold'))} | Front: {_fmt_split_metrics(clintox_metrics.get('frontier'))}"),
    ]
    pdf.add_wrapped_kv_grid(clintox_kpis, cols=2)

    scaf_mcc = _as_dict(clintox_metrics.get("scaffold")).get("mcc")
    front_mcc = _as_dict(clintox_metrics.get("frontier")).get("mcc")
    mcc_note = (
        f" (observed structure-only ClinTox MCC: Scaffold={_fmt_num(scaf_mcc, 3)}, Frontier={_fmt_num(front_mcc, 3)})"
        if scaf_mcc is not None or front_mcc is not None
        else ""
    )
    pdf.add_callout(
        f"Clinical Safety Provenance: Structure-only ClinTox models suffer very low MCC{mcc_note}, "
        "and drug-likeness rules like QED (AUROC 0.581, p=0.1069) or Lipinski fail to separate "
        "FDA-approved drugs from clinical toxicity failures. Target-biology-informed PrOCTOR "
        "(GTEx tissue expression, network connectivity, ExAC LoF; AUROC 0.8263) and SIDER 4 "
        "post-marketing context should be prioritized over structure-only scores.",
        label="CLINTOX / PROCTOR PROVENANCE",
    )

    if nephro_neuro:
        nephro = _as_dict(nephro_neuro.get("nephrotoxicity"))
        neuro = _as_dict(nephro_neuro.get("neurotoxicity"))
        ev_lvl = _clean_text(
            nephro_neuro.get("evidence_level"),
            default="Mechanistic / MIE Rule-Based Screen (not apical in vivo proof)",
        )
        nn_rows = [
            [
                "Nephrotoxicity",
                _clean_text(nephro.get("risk_level"), default="Unknown"),
                _format_alert_names(nephro.get("alerts") or []),
            ],
            [
                "Neurotoxicity (BBB-Informed)",
                f"{_clean_text(neuro.get('risk_level'), default='Unknown')} (BBB+: {_fmt_bool(neuro.get('bbb_permeant'))})",
                _format_alert_names(neuro.get("alerts") or []),
            ],
        ]
        pdf.add_wrapped_table(
            headers=["Organ Screen", "Mechanistic Risk", "Matched Structural / MIE Alerts"],
            rows=nn_rows,
            col_widths=[44, 42, 94],
            alignments=["L", "C", "L"],
        )
        pdf.add_callout(
            f"Evidence Level: {ev_lvl}. Mechanistic alerts indicate pathway hypotheses only and do "
            "NOT constitute proof of in vivo clinical nephrotoxicity or neurotoxicity.",
            label="NEPHRO / NEURO MECHANISTIC DISCLAIMER",
        )
    else:
        pdf.add_callout(
            "Nephro/Neuro Mechanistic Screen: Not supplied in report payload. When evaluated, "
            "nephro/neuro flags are strictly a Mechanistic / MIE Rule-Based Screen (not apical in vivo proof).",
            label="NEPHRO / NEURO MECHANISTIC DISCLAIMER",
        )

    # ── 6. Off-Target Safety44, SIDER 4 & Tier-1 DDI ─────────────────────────
    pdf.add_section_header("6. Off-Target Safety44, SIDER 4 & Tier-1 DDI")

    s44_hits = offtarget_rep.get("safety44_hits") or offtarget_rep.get("hits") or []
    s44_kpis: list[Tuple[str, Any]] = [
        (
            "Bowes Promiscuity Index",
            f"{_fmt_num(offtarget_rep.get('promiscuity_index_pct'), 1, '%')} ({_clean_text(offtarget_rep.get('promiscuity_tier'), default='Selective')})",
        ),
        ("Overall Max Morgan2 TC", _fmt_num(offtarget_rep.get("max_tc_overall"), 3)),
        ("Low-Similarity Warning (<0.33)", _fmt_bool(offtarget_rep.get("low_similarity_warning"), unknown_label="No")),
        ("Safety44 Hits Evaluated", str(len(s44_hits))),
    ]
    pdf.add_wrapped_kv_grid(s44_kpis, cols=4)

    if s44_hits:
        s44_rows: list[list[str]] = []
        for h_obj in s44_hits[:12]:
            h = _as_dict(h_obj)
            tc_val = h.get("max_tc_morgan2")
            low_conf = bool(h.get("low_confidence_flag")) or (
                tc_val is not None and float(tc_val) < 0.33
            )
            tier_base = _clean_text(h.get("confidence_tier"), default="Low")
            tier_str = "Low (<0.33 Unreliable)" if low_conf else tier_base
            p_val = h.get("sea_p_value")
            p_str = f"{float(p_val):.2e}" if p_val is not None else "N/A"
            votes = f"{_fmt_int(h.get('sea_votes'), '0')}/{_fmt_int(h.get('sea_total_fps'), '0')}"
            s44_rows.append([
                _clean_text(h.get("gene_symbol") or h.get("target_name")),
                _clean_text(h.get("target_class"), default="Safety44"),
                p_str,
                votes,
                _fmt_num(tc_val, 3),
                tier_str,
                _clean_text(h.get("safety_implication"), default="Secondary pharmacology liability"),
            ])
        pdf.add_wrapped_table(
            headers=["Gene", "Class", "SEA P-val", "Votes", "maxTC", "Confidence Tier", "Clinical Liability"],
            rows=s44_rows,
            col_widths=[18, 22, 19, 14, 16, 33, 58],
            alignments=["L", "L", "C", "C", "C", "L", "L"],
            max_rows=12,
        )
    else:
        pdf.add_bullet_list(["No Safety44 off-target hits exceeded reporting thresholds."], font_size=7.8)

    pdf.add_callout(
        "Safety44 Screening Disclaimers: (1) Predictions with Morgan2 maxTC < 0.33 are explicitly "
        "flagged Low-Confidence / Unreliable (SwissTargetPrediction threshold). (2) 2D similarity / "
        "SEA predicts binding probability only and CANNOT distinguish agonism vs. antagonism. "
        "(3) The Bowes Safety44 panel covers ~1.5% of the human druggable genome (~44 critical acute "
        "organ-liability targets) and does not rule out off-targets outside the panel.",
        label="SAFETY44 LIMITATIONS",
    )

    # SIDER 4 MedDRA SOC Summary
    pdf.add_subsection_header("6.1 SIDER 4 MedDRA System Organ Class (SOC) Profile")
    matched_drug = _clean_text(
        sider_summary.get("matched_drug") or clintox_rep.get("sider_matched_drug"),
        default="No marketed drug match",
    )
    sider_max_tc = sider_summary.get("max_tc")
    sider_socs = sider_summary.get("predicted_socs") or clintox_rep.get("sider_adrs") or []

    sider_kpis: list[Tuple[str, Any]] = [
        ("Nearest SIDER 4 Marketed Drug", matched_drug),
        ("SIDER 4 Max Tanimoto", _fmt_num(sider_max_tc, 3)),
        ("Flagged MedDRA SOCs", str(len(sider_socs))),
    ]
    pdf.add_wrapped_kv_grid(sider_kpis, cols=3)

    if sider_socs:
        soc_rows: list[list[str]] = []
        for s_obj in sider_socs[:10]:
            s = _as_dict(s_obj)
            soc_name = _clean_text(s.get("soc") or s.get("name") or s.get("adr"))
            score_s = _fmt_num(s.get("combined_score", s.get("sider_similarity_score")), 3)
            neigh = (
                f"{s.get('sider_neighbor_count')}/{s.get('top_k')}"
                if s.get("sider_neighbor_count") is not None and s.get("top_k") is not None
                else "N/A"
            )
            genes = ", ".join(_clean_text(g) for g in (s.get("safety44_linked_genes") or [])) or "No Safety44 link"
            conf = _clean_text(s.get("confidence_tier"), default="N/A")
            soc_rows.append([soc_name, score_s, neigh, genes, conf])
        pdf.add_wrapped_table(
            headers=["MedDRA System Organ Class (SOC)", "Score", "Neighbors", "Safety44 Links", "Confidence"],
            rows=soc_rows,
            col_widths=[74, 18, 22, 42, 24],
            alignments=["L", "C", "C", "L", "C"],
            max_rows=10,
        )

    pdf.add_callout(
        "SIDER 4 Caveats: 61% of SIDER 4 drug-ADR pairs lack quantitative reporting frequency data "
        "(only 39% carry frequency values), only 19% include placebo comparisons, and FDA package "
        "inserts / Phase IV post-marketing labels suffer from indication and reporting bias.",
        label="SIDER 4 DATA LIMITATIONS",
    )

    # Tier-1 PK CYP & PD Safety44 DDI Alerts
    pdf.add_subsection_header("6.2 Tier-1 PK (CYP450) & PD (Safety44) Drug-Drug Interactions")
    cyp_alerts = offtarget_rep.get("cyp_ddi_alerts") or []
    pd_alerts = offtarget_rep.get("pd_ddi_collisions") or []

    ddi_rows: list[list[str]] = []
    for c_obj in cyp_alerts:
        c = _as_dict(c_obj)
        victims = "; ".join(_clean_text(v) for v in (c.get("victim_drug_classes") or [])[:2])
        ddi_rows.append([
            "PK (CYP450)",
            _clean_text(c.get("isoform") or c.get("endpoint")),
            _clean_text(c.get("severity"), default="Moderate"),
            f"p={_fmt_num(c.get('probability'), 3)} | {victims or _clean_text(c.get('clinical_consequence'))}",
        ])
    for pd_obj in pd_alerts:
        p = _as_dict(pd_obj)
        classes = "; ".join(_clean_text(v) for v in (p.get("interacting_drug_classes") or [])[:2])
        ddi_rows.append([
            "PD (Safety44)",
            _clean_text(p.get("gene_symbol") or p.get("target_name")),
            _clean_text(p.get("severity"), default="Moderate"),
            f"{_clean_text(p.get('collision_type'))} ({classes})" if classes else _clean_text(p.get("collision_type")),
        ])

    if ddi_rows:
        pdf.add_wrapped_table(
            headers=["DDI Type", "Isoform / Target", "Severity", "Victim Classes / Collision Mechanism"],
            rows=ddi_rows,
            col_widths=[26, 28, 20, 106],
            alignments=["C", "L", "C", "L"],
            max_rows=15,
        )
    else:
        pdf.add_bullet_list(["No Tier-1 PK CYP450 or PD Safety44 DDI collision alerts triggered."], font_size=7.8)

    cold_start_warn = _clean_text(offtarget_rep.get("ddi_cold_start_warning"), default="")
    if not cold_start_warn or "50.3%" not in cold_start_warn:
        cold_start_warn = (
            "CSK-DDI Cold-Start Uncertainty: For novel/unseen drugs, even SOTA knowledge-graph DDI "
            "models (CSK-DDI) drop to 50.3% Macro-F1 in S1 (one unseen drug) and 23.8% Macro-F1 in S2 "
            "(both drugs unseen), with high false-negative rates on long-tail DDI classes (<=50 pairs). "
            "Rely on Tier-1 mechanistic CYP450 PK and Safety44 PD alerts rather than uncalibrated multi-class DDI labels."
        )
    pdf.add_callout(cold_start_warn, label="DDI COLD-START WARNING (CSK-DDI)")

    # ── 7. Embedded Summary Charts & 3D Pocket Visualizations ──────────────────
    if plots and isinstance(plots, dict):
        valid_plots: list[Tuple[str, io.BytesIO]] = []
        for name, plot_obj in plots.items():
            if plot_obj is None:
                continue
            try:
                if hasattr(plot_obj, "savefig"):
                    buf = io.BytesIO()
                    plot_obj.savefig(buf, format="png", dpi=150, bbox_inches="tight")
                    buf.seek(0)
                    valid_plots.append((str(name), buf))
                elif isinstance(plot_obj, (bytes, bytearray)):
                    buf = decode_image_data(bytes(plot_obj))
                    if buf:
                        valid_plots.append((str(name), buf))
                elif isinstance(plot_obj, io.BytesIO):
                    buf = decode_image_data(plot_obj)
                    if buf:
                        valid_plots.append((str(name), buf))
                elif isinstance(plot_obj, str):
                    buf = decode_image_data(plot_obj)
                    if buf:
                        valid_plots.append((str(name), buf))
            except Exception:
                continue

        if valid_plots:
            pdf.add_section_header("7. Summary Charts & Risk Visualizations")
            target_w = min(145.0, pdf.epw)
            for plot_name, buf in valid_plots:
                try:
                    buf.seek(0)
                    with Image.open(buf) as pil_img:
                        pw, ph = pil_img.size
                    ratio = ph / max(pw, 1)
                    rendered_h = min(target_w * ratio, 115.0)
                    actual_w = rendered_h / max(ratio, 1e-6) if rendered_h < target_w * ratio else target_w

                    if pdf.get_y() + rendered_h + 16 > pdf.page_break_trigger:
                        pdf.add_page()

                    x_pos = pdf.l_margin + (pdf.epw - actual_w) / 2
                    y_pos = pdf.get_y()

                    buf.seek(0)
                    pdf.image(buf, x=x_pos, y=y_pos, w=actual_w)
                    pdf.set_y(y_pos + rendered_h + 2)

                    pdf.set_font("Helvetica", "I", 8)
                    pdf.set_text_color(71, 85, 105)
                    label = _clean_text(plot_name.replace("_", " ").title(), default="Summary Chart")
                    pdf.cell(0, 5, sanitize_text(f"Chart: {label}"), align="C", new_x="LMARGIN", new_y="NEXT")
                    pdf.ln(3)
                except Exception:
                    continue

    pdf.add_screenshots_section(
        screenshots,
        section_title="3D Pocket & Ligand Visualizations",
        default_caption="3D Functional Pocket View",
    )

    return bytes(pdf.output())
