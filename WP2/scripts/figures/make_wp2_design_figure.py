#!/usr/bin/env python3
"""WP2 design schematic (no data needed): datasets -> gene maps -> SAMap -> evaluation, plus the two side studies.

    python scripts/figures/make_wp2_design_figure.py --out paper/      (from WP2/)
"""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

plt.rcParams.update({"font.family": ["Inter", "DejaVu Sans"], "font.size": 7.5, "savefig.dpi": 300,
                     "savefig.bbox": "tight"})
INK, MUTED, LINE = "#191919", "#555555", "#9a9a9a"
SPECIES = {"human": "#e24d8b", "mouse": "#6a4ce2", "zebrafish": "#008a17"}
MAPS = {"map1": "#257de0", "map2": "#f47230", "map3": "#00a888", "map3b": "#f2a600"}


def tint(hex_color, amount=0.88):
    r, g, b = (int(hex_color[i:i + 2], 16) for i in (1, 3, 5))
    return "#{:02x}{:02x}{:02x}".format(*(round(c + (255 - c) * amount) for c in (r, g, b)))


def card(ax, x, y, w, h, color, title, lines, title_size=8.5, line_size=7, edge=None, fill=None, step=0.027):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.012",
                                linewidth=1.1, edgecolor=edge or color, facecolor=fill or tint(color)))
    ax.text(x + 0.012, y + h - 0.016, title, fontsize=title_size, fontweight="bold", color=INK, va="top")
    for i, (text, swatch) in enumerate(lines):
        ty = y + h - 0.05 - i * step
        tx = x + 0.012
        if swatch:
            ax.add_patch(FancyBboxPatch((tx, ty - 0.008), 0.014, 0.016, boxstyle="round,pad=0,rounding_size=0.003",
                                        facecolor=swatch, edgecolor="none"))
            tx += 0.022
        ax.text(tx, ty, text, fontsize=line_size, color=INK, va="center")


def arrow(ax, start, end, color=LINE, style="-|>", lw=1.3, ls="-"):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle=style, mutation_scale=10, linewidth=lw, color=color,
                                 linestyle=ls, shrinkA=0, shrinkB=0))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=Path("."))
    out = parser.parse_args().out
    out.mkdir(parents=True, exist_ok=True)

    fig = plt.figure(figsize=(7.2, 4.6))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 0.64)
    ax.axis("off")

    # Column headers
    for x, text in [(0.01, "1  Single-cell datasets"), (0.305, "2  Gene homology maps"),
                    (0.635, "3  SAMap"), (0.815, "4  Evaluation")]:
        ax.text(x, 0.625, text, fontsize=9, fontweight="bold", color=INK, va="top")

    # 1. Datasets
    datasets = [
        ("Human", "human", ["Embryonic limb, muscle lineage", "12,376 cells · 8 types",
                            "10x · GENCODE v32"]),
        ("Mouse", "mouse", ["Embryo atlas E8–P0, muscle", "305,003 nuclei · 10 types",
                            "Comb. indexing · GENCODE vM12"]),
        ("Zebrafish", "zebrafish", ["Embryos, myogenic tissues", "101,871 cells · 10 types",
                                    "Hashed embryos · Ensembl 116"]),
    ]
    top = 0.585
    for i, (title, key, lines) in enumerate(datasets):
        y = top - (i + 1) * 0.148 + 0.01
        card(ax, 0.01, y, 0.265, 0.138, SPECIES[key], title, [(t, None) for t in lines])

    # 2. Gene maps
    gm_y, gm_h = 0.165, 0.42
    card(ax, 0.305, gm_y, 0.30, gm_h, "#7a7a7a",
         "One sequence per gene", [("cDNA for BLAST and MMseqs2,", None),
                                   ("protein for OrthoFinder,", None),
                                   ("named as the SAMap features", None)],
         fill="#f4f4f4", edge="#bdbdbd")
    maps = [
        ("map1  BLAST (tblastx), reference", MAPS["map1"]),
        ("map2  MMseqs2, translated search", MAPS["map2"]),
        ("map3  map1 kept within OrthoFinder", MAPS["map3"]),
        ("orthogroups (hs, mm, dr)", None),
        ("map3b  map3 + spotted gar + rescue", MAPS["map3b"]),
        ("of genes OrthoFinder left out", None),
    ]
    for i, (text, color) in enumerate(maps):
        ty = gm_y + gm_h - 0.16 - i * 0.032
        tx = 0.318
        if color:
            ax.add_patch(FancyBboxPatch((tx, ty - 0.009), 0.016, 0.018, boxstyle="round,pad=0,rounding_size=0.003",
                                        facecolor=color, edgecolor="none"))
        ax.text(tx + 0.024 + (0 if color else 0.04), ty, text, fontsize=7.3, color=INK, va="center")
    ax.text(0.318, gm_y + 0.022, "3 species pairs × 2 directions per map", fontsize=6.8, color=MUTED, va="center")

    # 3. SAMap
    card(ax, 0.635, 0.305, 0.16, 0.28, "#6b6b6b", "sc-samap 3.0.1",
         [("3 species at once", None), ("default parameters", None), ("(3 iterations, k = 20)", None),
          ("same backend (GPU)", None), ("map1 run twice", None), ("→ run-to-run noise", None)],
         fill="#f4f4f4", edge="#bdbdbd", line_size=7)

    # 4. Evaluation
    card(ax, 0.815, 0.165, 0.175, 0.42, "#6b6b6b", "Against map1",
         [("Differences beyond", None), ("the noise level", None), ("Robust best-partner", None),
          ("changes", None), ("Stage concordance", None), ("(vs chance)", None),
          ("3-species consistency", None), ("Gene pairs & marker", None), ("families (MRFs, PAX3/7,", None),
          ("myosin heavy chains)", None)],
         fill="#f4f4f4", edge="#bdbdbd", line_size=7)

    # Arrows main flow
    for i in range(3):
        y = top - (i + 1) * 0.148 + 0.01 + 0.069
        arrow(ax, (0.278, y), (0.302, 0.375))
    arrow(ax, (0.607, 0.445), (0.632, 0.445))
    arrow(ax, (0.797, 0.445), (0.812, 0.445))

    # Side studies
    side_y, side_h = 0.012, 0.118
    card(ax, 0.305, side_y, 0.30, side_h, "#257de0", "Side study: number of iterations",
         [("mouse–zebrafish, map1, CPU", None), ("1, 3 (default), 4 and 5 iterations", None)], line_size=7)
    card(ax, 0.635, side_y, 0.355, side_h, "#6a4ce2", "Second tissue: human–mouse liver",
         [("HLiCA × rebuilt Guilliams et al. 2022 atlas", None),
          ("MMseqs2 map (same scripts), MGI ortholog check", None)], line_size=7)
    arrow(ax, (0.455, 0.163), (0.455, 0.133), ls="--")
    arrow(ax, (0.715, 0.303), (0.715, 0.133), ls="--")

    fig.savefig(out / "wp2_fig0_design.png")
    plt.close(fig)
    print("written", out / "wp2_fig0_design.png")


if __name__ == "__main__":
    main()
