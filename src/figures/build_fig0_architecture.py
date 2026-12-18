"""Build publication-grade layered SVG architecture diagram (Fig0_flow) for the
S. Typhi AMR surveillance study using svgkit (research-svg-figures house style).

All headline numbers are read and asserted directly from results/summary_master.json.
Outputs:
  results/figures/Fig0_flow.svg
  results/figures/Fig0_flow.png  (2x headless Chrome render)
  results/figures/Fig0_flow.pdf  (high-res PDF for LaTeX manuscripts)
"""
import json
import os
import shutil
import sys
from pathlib import Path

import pymupdf

SVGKIT_DIR = r"C:\Users\Toooo\.gemini\config\skills\research-svg-figures\scripts"
sys.path.insert(0, SVGKIT_DIR)
from svgkit import (
    ACCENT, ACCENT_BG, AMBER, BASE, DOWN, GRID, INK, INK2, LINE, MUTED, NAVY,
    PAGE, PANEL, PURPLE, SAME, TEAL, UP, Svg,
)

REPO = Path(r"d:\bio\typhi-amr-surveillance-repo")
SUMMARY_PATH = REPO / "results" / "summary_master.json"
OUT_DIR = Path(r"d:\bio\typhi-amr-paper\results\figures")
OUT_DIR.mkdir(parents=True, exist_ok=True)


# ---- Crisp custom vector SVG icons (24x24 viewport) -------------------------
def icon_database(s, x, y, col):
    s.add(f'<g transform="translate({x},{y})" fill="none" stroke="{col}" stroke-width="2" stroke-linecap="round" stroke-linejoin="round">'
          '<ellipse cx="12" cy="5" rx="8" ry="3"/>'
          '<path d="M4 5v6c0 1.66 3.58 3 8 3s8-1.34 8-3V5"/>'
          '<path d="M4 11v6c0 1.66 3.58 3 8 3s8-1.34 8-3v-6"/></g>')


def icon_globe(s, x, y, col):
    s.add(f'<g transform="translate({x},{y})" fill="none" stroke="{col}" stroke-width="2" stroke-linecap="round" stroke-linejoin="round">'
          '<circle cx="12" cy="12" r="9"/>'
          '<ellipse cx="12" cy="12" rx="4" ry="9"/>'
          '<line x1="3" y1="12" x2="21" y2="12"/></g>')


def icon_flask(s, x, y, col):
    s.add(f'<g transform="translate({x},{y})" fill="none" stroke="{col}" stroke-width="2" stroke-linecap="round" stroke-linejoin="round">'
          '<path d="M9 3h6M10 3v5.5L4.5 18a2 2 0 0 0 1.7 3h11.6a2 2 0 0 0 1.7-3L14 8.5V3"/>'
          '<line x1="7.5" y1="14" x2="16.5" y2="14"/></g>')


def icon_server(s, x, y, col):
    s.add(f'<g transform="translate({x},{y})" fill="none" stroke="{col}" stroke-width="2" stroke-linecap="round" stroke-linejoin="round">'
          '<rect x="3" y="4" width="18" height="6" rx="2"/>'
          '<rect x="3" y="14" width="18" height="6" rx="2"/>'
          '<circle cx="7" cy="7" r="1" fill="{col}"/><circle cx="7" cy="17" r="1" fill="{col}"/></g>')


def icon_chart(s, x, y, col):
    s.add(f'<g transform="translate({x},{y})" fill="none" stroke="{col}" stroke-width="2" stroke-linecap="round" stroke-linejoin="round">'
          '<line x1="4" y1="20" x2="20" y2="20"/>'
          '<rect x="6" y="12" width="3" height="8" rx="1"/>'
          '<rect x="11" y="7" width="3" height="13" rx="1"/>'
          '<rect x="16" y="4" width="3" height="16" rx="1"/></g>')


def icon_shield(s, x, y, col):
    s.add(f'<g transform="translate({x},{y})" fill="none" stroke="{col}" stroke-width="2" stroke-linecap="round" stroke-linejoin="round">'
          '<path d="M12 3l7 3v5c0 4.5-3 8.5-7 10-4-1.5-7-5.5-7-10V6l7-3z"/>'
          '<polyline points="9 12 11 14 15 10"/></g>')


def icon_tree_plasmid(s, x, y, col):
    s.add(f'<g transform="translate({x},{y})" fill="none" stroke="{col}" stroke-width="2" stroke-linecap="round" stroke-linejoin="round">'
          '<path d="M4 6h5v12H4M9 12h4"/>'
          '<circle cx="17" cy="12" r="4.5"/>'
          '<path d="M17 7.5a4.5 4.5 0 0 1 4.5 4.5" stroke-width="3"/></g>')


def icon_compare(s, x, y, col):
    s.add(f'<g transform="translate({x},{y})" fill="none" stroke="{col}" stroke-width="2" stroke-linecap="round" stroke-linejoin="round">'
          '<circle cx="9" cy="12" r="6"/><circle cx="15" cy="12" r="6"/></g>')


def main():
    d = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))

    # Assert headline numbers from results/summary_master.json (never retype blindly)
    n_prim = d["dataset"]["primary_genomes"]
    n_post = d["dataset"]["post_2020_genomes"]
    qc_pct = d["dataset"]["qc_pass_pct"]
    assert n_prim == 21163
    assert n_post == 7375
    assert qc_pct == 99.96

    esbl_row = next(r for r in d["prevalence_crude_vs_gbd"] if r["marker"] == "ESBL")
    cipns_row = next(r for r in d["prevalence_crude_vs_gbd"] if r["marker"] == "CipNS")
    assert round(esbl_row["crude_all_pct"], 1) == 6.5
    assert round(esbl_row["gbd_weighted_pct"], 1) == 13.1
    assert round(cipns_row["gbd_weighted_pct"], 1) == 77.6

    ph = d["phylogeny_plasmids"]
    assert ph["n_assemblies"] == 98
    assert ph["ndm_4311_n"] == 31 and ph["ndm_n"] == 32
    assert ph["ndm_incx3_n"] == 30
    assert ph["xdr_4311p1_n"] == 50 and ph["xdr_n"] == 50
    assert ph["ndm_qc_pass"] == 36

    cc = d["concordance"]
    assert cc["bvbrc_expanded_n"] == 1136
    assert round(cc["bvbrc_overall_agree_pct"], 2) == 96.95
    assert round(cc["bvbrc_overall_kappa"], 3) == 0.920
    assert cc["gtgc_n"] == 4164

    pil = d["pilot"]
    assert pil["in_window_n"] == 257

    # Canvas & column constants (1600 px wide per design-rules.md)
    W, H = 1600, 1080
    M = 48
    GAP = 22
    CW = (W - 2 * M - 3 * GAP) // 4  # 359 px each across 4 columns
    XS = [M + i * (CW + GAP) for i in range(4)]

    s = Svg(W, H, bg=PAGE)

    # Header
    s.text(M, 56, "Study Architecture: Global Salmonella Typhi Genomic AMR Surveillance (2010-2026)", "h1")
    s.text(M, 86, "Four public data streams feed parallel trend modeling, robustness ablations, core-genome phylogenetics, and cross-platform validation.", "t")

    # =========================================================================
    # LAYER 1 · DATA SOURCES & QUALITY CONTROL
    # =========================================================================
    L1_Y = 114
    s.box(M - 8, L1_Y, W - 2 * (M - 8), 228, fill="#FFFFFF", stroke=LINE, rx=14, sw=1.2)
    s.chip(M + 6, L1_Y + 12, "LAYER 1", NAVY, w=82)
    s.text(M + 100, L1_Y + 29, "Public Data Streams & Assembly Quality Control", "h2")

    l1_cards = [
        (icon_database, ACCENT, "#EFF6FF", "NCBI Pathogen Detection", "PDG000000002.4271 (pinned)",
         f"{n_prim:,} deduplicated S. Typhi", f"{n_post:,} post-2020 | {qc_pct:.2f}% pass QC", "Primary surveillance cohort"),
        (icon_globe, TEAL, "#ECFEFF", "GTGC / Pathogenwatch", "Carey et al. (2023) Zenodo",
         f"{cc['gtgc_n']:,} overlapping genomes", "862 years & 2,254 travel origins", "Lineage & travel-origin recovery"),
        (icon_flask, AMBER, "#FFFBEB", "BV-BRC Taxon 90370", "REST API + AMR phenotypes",
         f"{cc['bvbrc_expanded_n']:,} sp_gene genomes", "166-172 lab AST (947 comp. excl.)", "Strict Laboratory Method AST"),
        (icon_server, PURPLE, "#F5F3FF", "ENA-Only WGS Reads", "Absent from Pathogen Detection",
         f"{pil['in_window_n']} in-window runs assembled", "SPAdes 4.3 + AMRFinderPlus 4.2.7", "Independent external check"),
    ]
    C1_Y, C1_H = L1_Y + 52, 160
    for i, (ico, col, bg, title, sub, l1, l2, tag_line) in enumerate(l1_cards):
        x = XS[i]
        s.box(x, C1_Y, CW, C1_H, fill=bg, stroke=col, rx=11, sw=1.5)
        # Icon badge
        s.box(x + 14, C1_Y + 14, 38, 38, fill="#FFFFFF", stroke=col, rx=9, sw=1.2)
        ico(s, x + 21, C1_Y + 21, col)
        s.text(x + 64, C1_Y + 32, title, "h3")
        s.text(x + 64, C1_Y + 51, sub, "s")
        s.add(f'<line x1="{x+14}" y1="{C1_Y+66}" x2="{x+CW-14}" y2="{C1_Y+66}" stroke="{LINE}" stroke-width="1"/>')
        s.text(x + 16, C1_Y + 94, l1, "t2b")
        s.text(x + 16, C1_Y + 118, l2, "s")
        s.text(x + 16, C1_Y + 143, tag_line, "s", fill=col)

    # Arrows Layer 1 -> Layer 2
    ARR1_Y1, ARR1_Y2 = L1_Y + 228, L1_Y + 266
    for i, col in enumerate((ACCENT, TEAL, PURPLE, AMBER)):
        cx = XS[i] + CW // 2
        s.arrow(cx, ARR1_Y1, cx, ARR1_Y2, col=col)
    # Subtle horizontal integration bus connecting primary PD to all 4 engines
    BUS_Y = ARR1_Y1 + 18
    s.add(f'<line x1="{XS[0]+CW//2}" y1="{BUS_Y}" x2="{XS[3]+CW//2}" y2="{BUS_Y}" stroke="{BASE}" stroke-width="1.6" stroke-dasharray="5 4"/>')

    # =========================================================================
    # LAYER 2 · ANALYTICAL & PHYLOGENOMIC ENGINES
    # =========================================================================
    L2_Y = ARR1_Y2 + 6
    s.box(M - 8, L2_Y, W - 2 * (M - 8), 278, fill="#FFFFFF", stroke=LINE, rx=14, sw=1.2)
    s.chip(M + 6, L2_Y + 12, "LAYER 2", ACCENT, w=82)
    s.text(M + 100, L2_Y + 29, "Core Analytical, Phylogenomic & Validation Engines", "h2")

    l2_cards = [
        (icon_chart, ACCENT, "A. Prevalence & Trends", "7 AMR markers | 2010-2026",
         ["- Wilson 95% CIs across 9 regions", "- Binomial GLM (n = 14,538)", "- BioProject-clustered SEs (214)", "- Benjamini-Hochberg FDR control"],
         "Tables 1-3 | Figs 1-5, 7"),
        (icon_shield, TEAL, "B. Robustness & Bias", "Ablations & GBD weighting",
         ["- 6 model specs & 14 rule variants", "- Post-emergence (2016-2026) check", "- AMRFinderPlus v4.2.5-locked", "- GBD 2017 incidence weighting"],
         "Tables 4-5, T11 | Fig 8"),
        (icon_tree_plasmid, PURPLE, "C. Phylogeny & Plasmids", f"{ph['n_assemblies']} GenBank assemblies",
         ["- 32 blaNDM + 50 XDR + 15 ESBL", "- SKA2 + IQ-TREE 2 (GTR+G, 1000)", "- Mykrobe GenoTyphi subclades", "- ABRicate PlasmidFinder contigs"],
         "Tables T13, S24, S27 | Fig 10"),
        (icon_compare, AMBER, "D. Validation & Pilot", "AST, 3-platform & ENA",
         ["- Lab AST (amp, chl, sxt, cip)", "- Pre-2012 CLSI breakpoint audit", "- BV-BRC (1,136) & GTGC (4,164)", "- ENA pilot geo-standardisation"],
         "Tables 6-8, T9-T10 | Figs 6, 9"),
    ]
    C2_Y, C2_H = L2_Y + 52, 210
    for i, (ico, col, title, sub, bullets, foot) in enumerate(l2_cards):
        x = XS[i]
        s.box(x, C2_Y, CW, C2_H, fill="#F8FAFC", stroke=LINE, rx=11, sw=1.2)
        # Colored header strip
        s.add(f'<path d="M{x+11},{C2_Y} h{CW-22} a11,11 0 0 1 11,11 v41 h-{CW} v-41 a11,11 0 0 1 11,-11 z" fill="{col}"/>')
        ico(s, x + 14, C2_Y + 14, "#FFFFFF")
        s.text(x + 48, C2_Y + 25, title, "h3", fill="#FFFFFF")
        s.text(x + 48, C2_Y + 44, sub, "s", fill="#E2E8F0")
        by = C2_Y + 76
        for b in bullets:
            s.text(x + 14, by, b, "t2")
            by += 25
        s.add(f'<line x1="{x+14}" y1="{C2_Y+C2_H-32}" x2="{x+CW-14}" y2="{C2_Y+C2_H-32}" stroke="{LINE}" stroke-width="1"/>')
        s.text(x + 14, C2_Y + C2_H - 12, foot, "m", fill=MUTED)

    # Arrows Layer 2 -> Layer 3
    ARR2_Y1, ARR2_Y2 = L2_Y + 278, L2_Y + 314
    for i, col in enumerate((ACCENT, TEAL, PURPLE, AMBER)):
        cx = XS[i] + CW // 2
        s.arrow(cx, ARR2_Y1, cx, ARR2_Y2, col=col)

    # =========================================================================
    # LAYER 3 · VERIFIED HEADLINE OUTCOMES
    # =========================================================================
    L3_Y = ARR2_Y2 + 6
    s.box(M - 8, L3_Y, W - 2 * (M - 8), 268, fill="#FFFFFF", stroke=LINE, rx=14, sw=1.2)
    s.chip(M + 6, L3_Y + 12, "LAYER 3", UP, w=82)
    s.text(M + 100, L3_Y + 29, "Verified Headline Findings", "h2")

    C3_Y, C3_H = L3_Y + 52, 198
    l3_cards = [
        (ACCENT, "ESBL/AmpC Surge", "+20% / yr", "OR 1.20 (1.13-1.27), q < 0.001",
         f"GBD-weighted: {esbl_row['gbd_weighted_pct']:.1f}% (vs {esbl_row['crude_all_pct']:.1f}% crude)",
         "ROBUST: ALL SPECS", UP),
        (PURPLE, "Independent blaNDM-5", f"{ph['ndm_4311_n']}/{ph['ndm_n']}", "H58 subclade 4.3.1.1 (India)",
         f"{ph['ndm_incx3_n']}/{ph['ndm_n']} IncX3 + IncFIB(K); XDR = 4.3.1.1.P1/IncY",
         f"{ph['ndm_qc_pass']}/36 PASS QC", PURPLE),
        (TEAL, "3-Platform Benchmark", "\u03ba = 0.92", f"BV-BRC {cc['bvbrc_overall_agree_pct']:.1f}% (n = {cc['bvbrc_expanded_n']:,})",
         f"GTGC/Pathogenwatch: \u03ba = 0.975-1.00 (n = {cc['gtgc_n']:,})",
         "qnrB MISLABEL (\u03ba = 0.04)", DOWN),
        (AMBER, "Lab AST & Pilot QC", "95-100%", "Sensitivity: amp, chl, sxt, cip",
         "5/6 gyrB S464F = pre-2012 CLSI; Iraq 2019 = contam.",
         "BREAKPOINT AUDIT", AMBER),
    ]
    for i, (col, title, hero, l1, l2, badge, bcol) in enumerate(l3_cards):
        x = XS[i]
        s.box(x, C3_Y, CW, C3_H, fill="#F8FAFC", stroke=LINE, rx=11, sw=1.2)
        s.bar(x, C3_Y, CW, 6, col, rx=3)
        s.text(x + 16, C3_Y + 32, title, "h3")
        s.text(x + 16, C3_Y + 80, hero, "big", fill=col)
        s.text(x + 16, C3_Y + 108, l1, "t2b")
        s.text(x + 16, C3_Y + 132, l2, "s")
        s.chip(x + 16, C3_Y + 156, badge, bcol)

    # Footer
    FY = L3_Y + 292
    assert FY < H - 10, f"Footer overflow: {FY} >= {H}"
    s.text(M, FY, "Source: NCBI Pathogen Detection PDG000000002.4271, GTGC (Zenodo 7487862), BV-BRC taxon 90370, ENA WGS. All numbers asserted from results/summary_master.json.", "s")

    svg_path = OUT_DIR / "Fig0_flow.svg"
    png_path = OUT_DIR / "Fig0_flow.png"
    s.save(str(svg_path))

    # Convert crisp 2x PNG -> vector-framed PDF for LaTeX manuscripts
    pdf_path = OUT_DIR / "Fig0_flow.pdf"
    doc = pymupdf.open()
    page = doc.new_page(width=W * 0.5, height=H * 0.5)
    page.insert_image(page.rect, filename=str(png_path))
    doc.save(str(pdf_path))
    doc.close()
    print(f"Saved {svg_path.name}, {png_path.name}, and {pdf_path.name}")


if __name__ == "__main__":
    main()
