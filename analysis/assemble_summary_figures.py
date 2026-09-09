#!/usr/bin/env python3
"""
assemble_summary_figures.py

Assembles a single-page summary PDF for every combination perturbation in the
CSM HeLa GI screen.  For each GENE1_GENE2 pair, all available figure PDFs are
arranged in a grid on one A4-landscape page with a numbered caption legend.

Layout (when PHATE is available — P spans a 2x2 block, ~4x the area of other cells)
------
  ┌──────────────────────────── header bar ────────────────────────────────┐
  │  GENE1  +  GENE2           CSM HeLa Genetic Interaction Screen         │
  ├───────────┬───────────┬─────────┬─────────┐
  │     P     │     P     │    A    │    B    │
  │  PHATE    │  PHATE    │ fig 3   │ fig 4   │
  │     P     │     P     │    C    │    D    │
  │  PHATE    │  PHATE    │ fig 5   │ fig 6   │
  ├───────────┼───────────┼─────────┼─────────┤
  │   fig 1   │   fig 7   │  fig 8  │         │
  ├───────────┴───────────┴─────────┴─────────┤
  │  1. Caption …  │  2. Caption …  │  3. …  │  4. …  │
  │  5. Caption …  │  6. Caption …  │  7. …  │  8. …  │
  └────────────────────────────────────────────────────┘

Usage
-----
    conda activate CSM
    python assemble_summary_figures.py              # all combinations
    python assemble_summary_figures.py --combo GSK3B_GSK3A   # one combo (test)
    python assemble_summary_figures.py --list       # print combination list

Output
------
    <repo root of this checkout>/figures/summary_figures/<GENE1_GENE2>_summary.pdf
"""

import argparse
import math
import re
import sys
import subprocess
from pathlib import Path

import fitz  # PyMuPDF  — install with: pip install pymupdf

# ── Paths ──────────────────────────────────────────────────────────────────────
REPO_ROOT = Path(subprocess.run(
    ["git", "-C", str(Path(__file__).resolve().parent), "rev-parse", "--show-toplevel"],
    capture_output=True, text=True, check=True,
).stdout.strip())
FIGURES_DIR = REPO_ROOT / "figures"
OUTPUT_DIR  = FIGURES_DIR / "summary_figures"

# ── Page dimensions (A4 landscape in points; 1 pt = 1/72 inch) ────────────────
PW = 842
PH = 595

# ── Layout constants (all in points) ──────────────────────────────────────────
MARGIN      = 8    # outer page margin
HEADER_H    = 34   # top header band
CELL_LABEL  = 14   # figure-number label strip inside each grid cell
GAP         = 5    # gap between grid cells
CAP_H       = 112  # caption legend block at bottom
CAP_COLS    = 4    # number of caption columns

# ── Colors (RGB 0-1) ──────────────────────────────────────────────────────────
HEADER_BG  = (0.12, 0.25, 0.55)
CELL_BG    = (0.96, 0.96, 0.98)
CELL_LBL   = (0.20, 0.35, 0.62)
CAP_BG     = (0.93, 0.93, 0.96)
SEP_LINE   = (0.60, 0.65, 0.75)
WHITE      = (1.00, 1.00, 1.00)
DARK       = (0.10, 0.10, 0.12)
MUTED      = (0.40, 0.40, 0.46)
ACCENT     = (0.80, 0.88, 1.00)

# ── Figure definitions ─────────────────────────────────────────────────────────
# Each tuple: (path_template, short_title, caption_text)
# Placeholders {g1}, {g2}, {combo} are substituted per-combination at runtime.
FIGURES = [
    # ── Overview ──────────────────────────────────────────────────────────────
    (
        "PHATE_combo/{combo}_PHATE.pdf",
        "PHATE Embedding",
        "PHATE embedding of OPS profiles. {g1}, {g2}, {g1}_{g2}, and DKO-neighbor cells are highlighted.",
    ),
    (
        "OPS_dotplot/{combo}.pdf",
        "OPS Profile",
        "Dot plot of normalized morphological features for {g1}, {g2}, and {g1}_{g2} across OPS measurements.",
    ),
    (
        "GI_quantification_combo/{combo}.pdf",
        "GI Quantification",
        "Quantification of GI additivity across viability, OPS, Perturb-seq, and combined screens.",
    ),
    (
        "DGE_combo/{combo}_DEG_venn.pdf",
        "DEG Venn Diagram",
        "Venn diagram of DEGs (adj. p < 0.05, |log2FC| > 0.5) in {g1}, {g2}, and {g1}_{g2} vs. intergenic controls.",
    ),
    # ── Volcano plots ─────────────────────────────────────────────────────────
    (
        "DGE_volcano/{g1}.pdf",
        "{g1} Volcano",
        "Volcano plot of differential gene expression for {g1} vs. intergenic controls.",
    ),
    (
        "DGE_volcano/{g2}.pdf",
        "{g2} Volcano",
        "Volcano plot of differential gene expression for {g2} vs. intergenic controls.",
    ),
    (
        "DGE_volcano/{combo}.pdf",
        "{g1}_{g2} Volcano",
        "Volcano plot of differential gene expression for {g1}_{g2} DKO vs. intergenic controls.",
    ),
    # ── GO Enrichment ─────────────────────────────────────────────────────────
    (
        "DGE_combo/{combo}_up_DEG_nonoverlapping_GSEA.pdf",
        "GO enrichment of Upregulated",
        "GO of upregulated DEGs unique to {g1}_{g2} DKO - not shared with {g1} or {g2} alone.",
    ),
    (
        "DGE_combo/{combo}_down_DEG_nonoverlapping_GSEA.pdf",
        "GO enrichment of Downregulated",
        "GO enrichment of downregulated DEGs unique to {g1}_{g2} DKO - not shared with {g1} or {g2} alone.",
    ),
    # ── Cosine similarity heatmaps ────────────────────────────────────────────
    (
        "cosine_heatmap/{combo}_OPS_cosine_heatmap.pdf",
        "OPS Cosine Similarity",
        "Pairwise cosine similarity between OPS morphological profiles of {g1}, {g2}, and {g1}_{g2}.",
    ),
    (
        "cosine_heatmap/{combo}_PS_cosine_heatmap.pdf",
        "PS Cosine Similarity",
        "Pairwise cosine similarity between Perturb-seq transcriptomic profiles of {g1}, {g2}, and {g1}_{g2}.",
    ),
    (
        "cosine_heatmap/{combo}_combined_cosine_heatmap.pdf",
        "Combined Cosine Similarity",
        "Pairwise cosine similarity integrating OPS and Perturb-seq profiles for {g1}, {g2}, and {g1}_{g2}.",
    ),
]

# ── Combination discovery ──────────────────────────────────────────────────────
_COMBO_RE = re.compile(r"^[A-Z][A-Z0-9]+_[A-Z][A-Z0-9]+$")


def discover_combos():
    """Return sorted list of GENE1_GENE2 identifiers from OPS_dotplot/."""
    return sorted(
        p.stem
        for p in (FIGURES_DIR / "OPS_dotplot").glob("*.pdf")
        if _COMBO_RE.match(p.stem)
    )


def _resolve(tmpl, g1, g2):
    return FIGURES_DIR / tmpl.format(g1=g1, g2=g2, combo=f"{g1}_{g2}")


# ── Grid geometry ──────────────────────────────────────────────────────────────

def _grid_dims(n):
    """Return (n_cols, n_rows) for n figures arranged compactly (fallback layout)."""
    if n <= 2:
        return n, 1
    if n <= 4:
        return 2, 2
    if n <= 6:
        return 3, 2
    if n <= 8:
        return 4, 2
    if n <= 9:
        return 3, 3
    return 4, 3   # up to 12 figures; any empty cells are left blank


def _cell_rects(n, grid_x0, grid_y0, grid_x1, grid_y1):
    """
    Yield fitz.Rect for each of the n figure cells, left-to-right, top-to-bottom.
    Rects are fully contained within [grid_x0, grid_y0, grid_x1, grid_y1].
    """
    n_cols, n_rows = _grid_dims(n)
    total_w = grid_x1 - grid_x0
    total_h = grid_y1 - grid_y0
    cell_w = (total_w - (n_cols - 1) * GAP) / n_cols
    cell_h = (total_h - (n_rows - 1) * GAP) / n_rows

    for i in range(n):
        col = i % n_cols
        row = i // n_cols
        x0 = grid_x0 + col * (cell_w + GAP)
        y0 = grid_y0 + row * (cell_h + GAP)
        yield fitz.Rect(x0, y0, x0 + cell_w, y0 + cell_h)


def _phate_featured_rects(n, phate_pos, gx0, gy0, gx1, gy1):
    """
    Return a list of n fitz.Rects using a 4-column x 3-row grid where the
    PHATE figure (at index phate_pos in the available list) spans the
    top-left 2x2 block (~4x the area of a regular cell).

    Grid layout (P = PHATE 2x2 block, letters = regular slots in order):
        [ P  P  A  B ]
        [ P  P  C  D ]
        [ E  F  G  H ]

    Non-PHATE figures are assigned to slots A-H in the order they appear in
    available; any trailing slots are left unused (blank).
    """
    # Use 5-column grid for 10+ figures, 4-column for up to 9
    n_cols = 5 if n >= 10 else 4
    n_rows = 3
    cw = (gx1 - gx0 - (n_cols - 1) * GAP) / n_cols
    ch = (gy1 - gy0 - (n_rows - 1) * GAP) / n_rows

    def rect_at(row, col, rspan=1, cspan=1):
        x0 = gx0 + col * (cw + GAP)
        y0 = gy0 + row * (ch + GAP)
        return fitz.Rect(
            x0, y0,
            x0 + cspan * cw + (cspan - 1) * GAP,
            y0 + rspan * ch + (rspan - 1) * GAP,
        )

    phate_rect = rect_at(0, 0, rspan=2, cspan=2)

    # Reading-order slots not covered by the PHATE 2x2 block
    if n_cols == 5:
        regular_slots = [
            rect_at(0, 2), rect_at(0, 3), rect_at(0, 4),   # A, B, C
            rect_at(1, 2), rect_at(1, 3), rect_at(1, 4),   # D, E, F
            rect_at(2, 0), rect_at(2, 1), rect_at(2, 2),   # G, H, I
            rect_at(2, 3), rect_at(2, 4),                   # J, K
        ]
    else:
        regular_slots = [
            rect_at(0, 2), rect_at(0, 3),   # A, B
            rect_at(1, 2), rect_at(1, 3),   # C, D
            rect_at(2, 0), rect_at(2, 1),   # E, F
            rect_at(2, 2), rect_at(2, 3),   # G, H
        ]

    result = []
    reg_iter = iter(regular_slots)
    for i in range(n):
        result.append(phate_rect if i == phate_pos else next(reg_iter))
    return result


# ── Page assembly ──────────────────────────────────────────────────────────────

def build_page(doc, g1, g2, available):
    """
    Create one page in doc containing all figures in available.

    Parameters
    ----------
    available : list of (Path, short_title, caption_text)
    """
    page = doc.new_page(width=PW, height=PH)

    n = len(available)

    # Header
    page.draw_rect(fitz.Rect(0, 0, PW, HEADER_H),
                   color=HEADER_BG, fill=HEADER_BG)
    page.insert_text(
        (MARGIN + 2, HEADER_H - 10),
        f"{g1}  +  {g2}",
        fontsize=15, fontname="Helvetica-Bold", color=WHITE,
    )
    exp_label = "CSM HeLa Genetic Interaction Screen -- Combination Summary"
    page.insert_textbox(
        fitz.Rect(0, 4, PW - MARGIN, HEADER_H - 4),
        exp_label,
        fontsize=7, fontname="Helvetica-Oblique", color=ACCENT, align=2,
    )

    # Grid area bounds
    grid_x0 = MARGIN
    grid_y0 = HEADER_H + GAP
    grid_x1 = PW - MARGIN
    grid_y1 = PH - CAP_H - GAP

    # Choose layout: PHATE-featured (4x3 with 2x2 PHATE block) or regular grid
    phate_pos = next(
        (i for i, (p, _, _) in enumerate(available) if "PHATE" in p.name),
        None,
    )

    if phate_pos is not None and n >= 5:
        cell_rects = _phate_featured_rects(
            n, phate_pos, grid_x0, grid_y0, grid_x1, grid_y1
        )
    else:
        cell_rects = list(_cell_rects(n, grid_x0, grid_y0, grid_x1, grid_y1))

    # Draw figure cells
    for idx, (cell_rect, (path, short_title, _)) in enumerate(
        zip(cell_rects, available)
    ):
        page.draw_rect(cell_rect, color=CELL_BG, fill=CELL_BG)

        lbl_rect = fitz.Rect(
            cell_rect.x0, cell_rect.y0,
            cell_rect.x1, cell_rect.y0 + CELL_LABEL,
        )
        page.draw_rect(lbl_rect, color=CELL_LBL, fill=CELL_LBL)
        page.insert_text(
            (lbl_rect.x0 + 3, lbl_rect.y1 - 3),
            f"{idx + 1}.  {short_title}",
            fontsize=6.5, fontname="Helvetica-Bold", color=WHITE,
        )

        fig_rect = fitz.Rect(
            cell_rect.x0 + 1,
            cell_rect.y0 + CELL_LABEL + 1,
            cell_rect.x1 - 1,
            cell_rect.y1 - 1,
        )
        try:
            src = fitz.open(path)
            page.show_pdf_page(fig_rect, src, 0)
            src.close()
        except Exception as exc:
            page.insert_textbox(
                fig_rect,
                f"[Error loading figure:\n{exc}]",
                fontsize=6, fontname="Helvetica", color=(0.7, 0.1, 0.1),
            )

    # Caption legend
    cap_y0 = PH - CAP_H
    page.draw_rect(fitz.Rect(0, cap_y0, PW, PH), color=CAP_BG, fill=CAP_BG)
    page.draw_line(
        fitz.Point(MARGIN, cap_y0 + 0.5),
        fitz.Point(PW - MARGIN, cap_y0 + 0.5),
        color=SEP_LINE, width=0.5,
    )

    n_cap_rows = math.ceil(n / CAP_COLS)
    total_cap_w = PW - 2 * MARGIN
    col_w = (total_cap_w - (CAP_COLS - 1) * GAP) / CAP_COLS
    row_h = (CAP_H - 6) / n_cap_rows

    for idx, (path, short_title, caption_tmpl) in enumerate(available):
        cap_col = idx % CAP_COLS
        cap_row = idx // CAP_COLS
        caption = caption_tmpl.format(g1=g1, g2=g2, combo=f"{g1}_{g2}")

        cx0 = MARGIN + cap_col * (col_w + GAP)
        cy0 = cap_y0 + 4 + cap_row * row_h

        page.insert_text(
            (cx0, cy0 + 7.5),
            f"{idx + 1}. {short_title}",
            fontsize=6.5, fontname="Helvetica-Bold", color=DARK,
        )
        page.insert_textbox(
            fitz.Rect(cx0, cy0 + 9, cx0 + col_w, cy0 + row_h - 1),
            caption,
            fontsize=5.8, fontname="Helvetica", color=(0.18, 0.18, 0.24),
            align=0,
        )


# ── Per-combination assembly ───────────────────────────────────────────────────

def assemble_combination(combo):
    """Build a single-page summary PDF for one combination. Returns n figures."""
    g1, g2 = combo.split("_", 1)
    output_path = OUTPUT_DIR / f"{combo}_summary.pdf"

    _fmt = dict(g1=g1, g2=g2, combo=f"{g1}_{g2}")
    available = [
        (path, short_title.format(**_fmt), caption)
        for tmpl, short_title, caption in FIGURES
        if (path := _resolve(tmpl, g1, g2)).exists()
    ]

    if not available:
        return 0

    doc = fitz.open()
    build_page(doc, g1, g2, available)
    doc.save(output_path, garbage=4, deflate=True)
    doc.close()
    return len(available)


# ── Entry point ────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--combo", metavar="GENE1_GENE2",
        help="Process a single combination only (useful for testing)",
    )
    parser.add_argument(
        "--list", action="store_true",
        help="Print all discovered combinations and exit",
    )
    args = parser.parse_args()

    combos = discover_combos()
    print(f"Discovered {len(combos)} combinations in OPS_dotplot/.", file=sys.stderr)

    if args.list:
        print("\n".join(combos))
        return

    if args.combo:
        if args.combo not in combos:
            print(
                f"Warning: {args.combo!r} not found in OPS_dotplot/; proceeding anyway.",
                file=sys.stderr,
            )
        combos = [args.combo]

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    print(f"Writing to {OUTPUT_DIR}\n", file=sys.stderr)

    total_figs = 0
    for i, combo in enumerate(combos, 1):
        g1, g2 = combo.split("_", 1)
        print(f"[{i:3d}/{len(combos)}] {g1:16s}+ {g2:16s}... ", end="", flush=True)
        n = assemble_combination(combo)
        if n:
            print(f"{n} figures")
            total_figs += n
        else:
            print("skipped (no matching figures found)")

    print(f"\nDone. {total_figs} figures across {len(combos)} combinations.")
    print(f"Output: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
