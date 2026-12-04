#!/usr/bin/env python3
"""Synthesis figures of WP2 for the BioHackrXiv report.

Figure 1  gene-map benchmark (three species): input coverage, differences beyond run-to-run noise,
          stage concordance, three-species consistency.
Figure 2  OrthoFinder case study: genes left out of orthogroups, marker gene pairs used by SAMap,
          key myocyte correspondences.
Figure 3  number of SAMap iterations (two-species mouse-zebrafish runs, map1).

Inputs
  --comparison   folder written by SAMap_3species_compare_gene_maps.ipynb (comparison_3maps/)
  --samap-dir    folder with MappingT_mm_dr_hs_annot_<tag>.csv (exact values for Fig. 2c); optional
  --orthofinder-stats  Statistics_PerSpecies.tsv of the OrthoFinder run (Fig. 2a); optional
Values not stored in these files (iteration runs, Fig. 3) are listed in ITERATION_RUNS below,
with their source.

    python scripts/figures/make_wp2_figures.py --comparison data/samap/comparison_3maps --samap-dir data/samap \
        --orthofinder-stats refs/orthofinder_gar/results/Results_Dec02/Comparative_Genomics_Statistics/Statistics_PerSpecies.tsv \
        --out paper/
"""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({
    "font.family": ["Inter", "DejaVu Sans"], "font.size": 8, "axes.titlesize": 9, "axes.titleweight": "bold",
    "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#555555",
    "axes.grid": True, "axes.grid.axis": "y", "grid.color": "#e6e6e6", "grid.linewidth": 0.6,
    "axes.axisbelow": True, "savefig.dpi": 300, "savefig.bbox": "tight",
})
INK, MUTED = "#191919", "#666666"

RUNS = ["map1", "map1_rep2", "map2", "map3", "map3b"]
MAIN = ["map1", "map2", "map3", "map3b"]
TAGS = {"map1": "3spec_map1", "map1_rep2": "3spec_map1_rep2", "map2": "3spec_map2",
        "map3": "3spec_map3", "map3b": "3spec_map3b"}
FOLDERS = {"maps_blast_fixed": "map1", "maps_mmseqs": "map2", "maps_orthofinder": "map3",
           "maps_orthofinder_gar_rescued": "map3b"}
LABEL = {"map1": "map1 BLAST", "map1_rep2": "map1 repeat", "map2": "map2 MMseqs2",
         "map3": "map3 OrthoFinder", "map3b": "map3b OrthoFinder + gar + rescue"}
SHORT = {"map1": "map1\nBLAST", "map1_rep2": "map1\nrepeat", "map2": "map2\nMMseqs2",
         "map3": "map3\nOrthoFinder", "map3b": "map3b\nOF + gar\n+ rescue"}
COLOR = {"map1": "#257de0", "map1_rep2": "#9a9a9a", "map2": "#f47230", "map3": "#00a888", "map3b": "#f2a600"}
MARKER = {"map1": "o", "map1_rep2": "o", "map2": "s", "map3": "^", "map3b": "D"}
PAIRS = ["hs-mm", "hs-dr", "mm-dr"]
SPECIES_NAME = {"hs": "human", "mm": "mouse", "dr": "zebrafish", "lo": "spotted gar"}

# Two-species mouse-zebrafish runs with map1 (SAMap 3.0.1, CPU), from the parameter-sweep notebook.
# Alignment scores: zebrafish->mouse / mouse->zebrafish after the last iteration. The baseline run time
# excludes mapping scores and gene pairs (lower bound).
ITERATION_RUNS = pd.DataFrame([
    {"run": "iter1", "n_iter": 1, "dr_mm": 0.619, "mm_dr": 0.531, "r": 0.916, "mean_abs": 0.033, "max_abs": 0.260,
     "minutes": 106, "minutes_lower_bound": False, "ram_gb": 124},
    {"run": "baseline", "n_iter": 3, "dr_mm": 0.707, "mm_dr": 0.618, "r": 1.0, "mean_abs": 0.0, "max_abs": 0.0,
     "minutes": 109, "minutes_lower_bound": True, "ram_gb": np.nan},
    {"run": "iter4", "n_iter": 4, "dr_mm": 0.713, "mm_dr": 0.620, "r": 0.997, "mean_abs": 0.006, "max_abs": 0.057,
     "minutes": 207, "minutes_lower_bound": False, "ram_gb": 123},
    {"run": "iter5", "n_iter": 5, "dr_mm": 0.716, "mm_dr": 0.624, "r": 0.993, "mean_abs": 0.009, "max_abs": 0.066,
     "minutes": 247, "minutes_lower_bound": False, "ram_gb": 123},
])
# Alignment score of the baseline run after each of its three iterations.
BASELINE_TRAJECTORY = {"dr_mm": [0.619, 0.679, 0.707], "mm_dr": [0.533, 0.609, 0.618]}

# OrthoFinder 3.2 run with spotted gar (Statistics_PerSpecies.tsv), used if --orthofinder-stats is not given.
ORTHOFINDER_UNASSIGNED_PCT = {"dr": 11.4, "hs": 2.3, "lo": 3.2, "mm": 4.1}

# Cell-type correspondences shown in Fig. 2c: (row label, cell type a, cell type b).
CORRESPONDENCES = [
    ("human MYH3+ myocytes ↔ zf fast muscle", "hs_MYH3+MyoC", "dr_fast muscle cell"),
    ("human MYH3+ myocytes ↔ zf slow muscle", "hs_MYH3+MyoC", "dr_slow muscle cell"),
    ("mouse Myh3 myocytes ↔ zf fast muscle", "mm_MyoC_Myh3", "dr_fast muscle cell"),
    ("mouse Myh3 myocytes ↔ zf slow muscle", "mm_MyoC_Myh3", "dr_slow muscle cell"),
    ("human MYL3+ myocytes ↔ zf fast muscle", "hs_MYL3+MyoC", "dr_fast muscle cell"),
    ("mouse Myh8 myocytes ↔ zf slow muscle", "mm_MyoC_Myh8", "dr_slow muscle cell"),
]
# Fallback when MappingT files are not available: values read from the comparison notebook output
# (celltype_mutual_best_links.tsv where present, otherwise the cell-type heatmaps, 2 decimals).
CORRESPONDENCE_FALLBACK = {
    "map1":  [0.40, 0.181, 0.42, 0.010, 0.858, 0.01],
    "map2":  [0.11, 0.566, 0.35, 0.024, 0.429, 0.35],
    "map3":  [0.09, 0.492, 0.06, 0.347, 0.401, 0.26],
    "map3b": [0.50, 0.003, 0.28, 0.019, 0.824, 0.24],
}

MAMMAL_FAST = {"MYH1", "MYH2", "MYH3", "MYH4", "MYH8", "MYH13"}
MAMMAL_SLOW = {"MYH7"}
MRF = {"MYOD1", "MYF5", "MYF6", "MYOG"}


def base(gene):
    return gene.split("__")[0]


def zebrafish_myosin_class(gene):
    g = base(gene)
    if g.startswith("myhz") or g == "myhc4":
        return "fast"
    if g.startswith("smyhc"):
        return "slow"
    return None


def gene_pair_class(row):
    a, b = base(row["gene_a"]), base(row["gene_b"])
    if row["family"] == "MRFs":
        return "MRF ortholog pairs" if a.upper() == b.upper() else "MRF pairs between paralogues"
    if row["family"] == "PAX3-7":
        return "PAX3/7 ↔ pax3b/pax7b (teleost paralogues)" if b in {"pax3b", "pax7b"} else None
    if row["pair"] == "hs-mm":
        return None
    mammal, fish = a.upper(), zebrafish_myosin_class(b)
    if mammal in MAMMAL_FAST and fish == "fast":
        return "MYH fast/embryonic ↔ zf fast (myhz, myhc4)"
    if mammal in MAMMAL_SLOW and fish == "slow":
        return "MYH7 slow ↔ zf slow (smyhc)"
    if (mammal in MAMMAL_FAST and fish == "slow") or (mammal in MAMMAL_SLOW and fish == "fast"):
        return "MYH fast ↔ slow (fibre-type mismatch)"
    return None


GENE_PAIR_CLASSES = [
    "MYH fast/embryonic ↔ zf fast (myhz, myhc4)",
    "MYH7 slow ↔ zf slow (smyhc)",
    "MYH fast ↔ slow (fibre-type mismatch)",
    "PAX3/7 ↔ pax3b/pax7b (teleost paralogues)",
    "MRF ortholog pairs",
    "MRF pairs between paralogues",
]


def panel_label(ax, letter):
    ax.text(-0.02, 1.06, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom", ha="right")


def legend_handles(runs):
    return [plt.Line2D([], [], marker=MARKER[r], color=COLOR[r], markeredgecolor="white", linestyle="none",
                       markersize=7, label=LABEL[r]) for r in runs]


def dots(ax, x, y, run, size=36, zorder=3):
    ax.scatter(x, y, s=size, marker=MARKER[run], color=COLOR[run], edgecolor="white", linewidth=0.8, zorder=zorder)


# ---------------------------------------------------------------------------------------------- Figure 1
def figure1(comp, out):
    maps = pd.read_csv(comp / "input_maps_summary.tsv", sep="\t")
    maps["run"] = maps["maps"].map(FOLDERS)
    stability = pd.read_csv(comp / "stability_vs_reference.tsv", sep="\t")
    stages = pd.read_csv(comp / "stage_concordance.tsv", sep="\t")
    triangles = pd.read_csv(comp / "triangle_consistency.tsv", sep="\t")

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.6), layout="constrained")

    # (a) genes covered per species
    ax = axes[0, 0]
    width = 0.19
    for i, run in enumerate(MAIN):
        sub = maps[maps["run"] == run]
        values = [sub[f"genes_{s}"].max() / 1000 for s in ["hs", "mm", "dr"]]
        xs = np.arange(3) + (i - 1.5) * width
        ax.bar(xs, values, width=width * 0.9, color=COLOR[run], edgecolor="white", linewidth=0.5)
    ax.set_xticks(range(3), [SPECIES_NAME[s] for s in ["hs", "mm", "dr"]])
    ax.set_ylabel("genes with ≥1 homolog (×1,000)")
    ax.set_title("Genes covered by each gene map", loc="left")
    partners = maps.groupby("run")["partners_per_gene"].mean()
    note = "  ".join(f"{r}: {partners[r]:.1f}" for r in MAIN)
    ax.text(0.0, -0.2, f"mean homologs per gene — {note}", transform=ax.transAxes, fontsize=6.5, color=MUTED)
    panel_label(ax, "a")

    # (b) cell-type pairs differing from map1 beyond run-to-run noise
    ax = axes[0, 1]
    compared = ["map2", "map3", "map3b"]
    width = 0.24
    for i, run in enumerate(compared):
        sub = stability[stability["run"] == run].set_index("pair").loc[PAIRS]
        pct = 100 * sub["n_beyond_noise"] / sub["n_cell_type_pairs"]
        xs = np.arange(3) + (i - 1) * width
        ax.bar(xs, pct, width=width * 0.9, color=COLOR[run], edgecolor="white", linewidth=0.5)
        for x, v in zip(xs, pct):
            ax.text(x, v + 0.3, f"{v:.0f}", ha="center", va="bottom", fontsize=6.5, color=INK)
    ax.set_xticks(range(3), ["human–mouse", "human–zebrafish", "mouse–zebrafish"])
    ax.set_ylim(0, 22)
    ax.set_ylabel("cell-type pairs beyond noise (%)")
    ax.set_title("Differences from map1 larger than the repeat", loc="left")
    panel_label(ax, "b")

    # (c) stage concordance
    ax = axes[1, 0]
    main = stages[stages["variant"] == "main"]
    offsets = np.linspace(-0.27, 0.27, len(RUNS))
    for off, run in zip(offsets, RUNS):
        sub = main[main["run"] == run].set_index("pair").loc[PAIRS]
        dots(ax, np.arange(3) + off, sub["concordance"], run)
    chance = main[main["run"] == "map1"].set_index("pair").loc[PAIRS, "chance"]
    ax.scatter(range(3), chance, marker="_", s=500, color=MUTED, linewidth=1.5, zorder=2)
    ax.text(2.42, chance.iloc[-1], "chance", va="center", fontsize=6.5, color=MUTED)
    ax.set_xticks(range(3), ["human–mouse", "human–zebrafish", "mouse–zebrafish"])
    ax.set_ylim(0.3, 0.8)
    ax.set_ylabel("same-stage share of mapping score")
    ax.set_title("Stage concordance", loc="left")
    panel_label(ax, "c")

    # (d) three-species consistency
    ax = axes[1, 1]
    paths = list(triangles["path"].unique())
    for off, run in zip(offsets, RUNS):
        sub = triangles[triangles["run"] == run].set_index("path").loc[paths]
        dots(ax, np.arange(len(paths)) + off, sub["cosine"], run, size=28)
    for run in RUNS:
        mean = triangles[triangles["run"] == run]["cosine"].mean()
        ax.axhline(mean, color=COLOR[run], linewidth=0.8, linestyle=(0, (3, 2)), zorder=1, alpha=0.9)
    labels = [p.replace("hs", "H").replace("mm", "M").replace("dr", "Z") for p in paths]
    ax.set_xticks(range(len(paths)), labels, rotation=30, ha="right")
    ax.set_ylabel("cosine, direct vs through third species")
    ax.set_title("Consistency between the three species", loc="left")
    panel_label(ax, "d")

    fig.legend(handles=legend_handles(RUNS), loc="outside lower center", ncol=5, frameon=False)
    fig.savefig(out / "wp2_fig1_gene_maps.png")
    plt.close(fig)


# ---------------------------------------------------------------------------------------------- Figure 2
def correspondence_scores(samap_dir):
    if samap_dir is None:
        return pd.DataFrame(CORRESPONDENCE_FALLBACK, index=[c[0] for c in CORRESPONDENCES]), True
    values = {}
    for run in MAIN:
        table = pd.read_csv(samap_dir / f"MappingT_mm_dr_hs_annot_{TAGS[run]}.csv", sep="\t")
        table.index = table.columns
        values[run] = [table.at[a, b] for _, a, b in CORRESPONDENCES]
    return pd.DataFrame(values, index=[c[0] for c in CORRESPONDENCES]), False


def figure2(comp, out, samap_dir, stats_path):
    fig = plt.figure(figsize=(7.2, 6.6), layout="constrained")
    grid = fig.add_gridspec(2, 2, width_ratios=[1, 1.9], height_ratios=[1, 1.15])

    # (a) genes left out of orthogroups
    ax = fig.add_subplot(grid[0, 0])
    if stats_path is not None:
        stats = pd.read_csv(stats_path, sep="\t", index_col=0)
        unassigned = stats.loc["Percentage of unassigned genes"].astype(float).to_dict()
    else:
        unassigned = ORTHOFINDER_UNASSIGNED_PCT
    order = ["hs", "mm", "lo", "dr"]
    values = [unassigned[s] for s in order]
    colors = ["#c9c9c9", "#c9c9c9", "#c9c9c9", "#257de0"]
    ax.barh(range(4), values, color=colors, edgecolor="white", height=0.65)
    for y, v in enumerate(values):
        ax.text(v + 0.3, y, f"{v:.1f} %", va="center", fontsize=7)
    ax.set_yticks(range(4), [SPECIES_NAME[s] for s in order])
    ax.set_xlim(0, 14)
    ax.grid(axis="x", color="#e6e6e6", linewidth=0.6)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("genes in no orthogroup (%)")
    ax.set_title("OrthoFinder: unassigned genes", loc="left")
    panel_label(ax, "a")

    # (b) marker gene pairs used by SAMap
    ax = fig.add_subplot(grid[0, 1])
    frames = []
    for family in ["MRFs", "PAX3-7", "myosin_heavy_chains"]:
        used = pd.read_csv(comp / f"family_gene_pairs_used_{family}.tsv", sep="\t")
        frames.append(used.assign(family=family))
    used = pd.concat(frames)
    used["class"] = used.apply(gene_pair_class, axis=1)
    counts = (used.dropna(subset=["class"]).groupby(["class", "run"]).size().unstack(fill_value=0)
              .reindex(index=GENE_PAIR_CLASSES, columns=MAIN, fill_value=0))
    image = ax.imshow(counts.to_numpy(), cmap="Blues", aspect="auto", vmin=0, vmax=max(counts.to_numpy().max(), 1))
    for (r, c), v in np.ndenumerate(counts.to_numpy()):
        ax.text(c, r, str(v), ha="center", va="center", fontsize=7.5,
                color="white" if v > 0.6 * counts.to_numpy().max() else INK)
    ax.set_xticks(range(len(MAIN)), MAIN)
    ax.set_yticks(range(len(GENE_PAIR_CLASSES)), [c.replace(" (", "\n(") for c in GENE_PAIR_CLASSES], fontsize=6.8)
    ax.tick_params(length=0)
    ax.grid(False)
    ax.set_title("Marker gene pairs used by SAMap", loc="left")
    panel_label(ax, "b")

    # (c) key myocyte correspondences
    ax = fig.add_subplot(grid[1, :])
    scores, fallback = correspondence_scores(samap_dir)
    rows = list(scores.index)
    offsets = np.linspace(-0.24, 0.24, len(MAIN))
    for off, run in zip(offsets, MAIN):
        y = np.arange(len(rows)) + off
        ax.scatter(scores[run], y, s=40, marker=MARKER[run], color=COLOR[run], edgecolor="white",
                   linewidth=0.8, zorder=3)
    ax.set_yticks(range(len(rows)), rows)
    ax.invert_yaxis()
    ax.set_xlim(-0.02, 0.92)
    ax.grid(axis="x", color="#e6e6e6", linewidth=0.6)
    ax.grid(axis="y", visible=False)
    for y in np.arange(len(rows) - 1) + 0.5:
        ax.axhline(y, color="#eeeeee", linewidth=0.6)
    ax.set_xlabel("SAMap mapping score")
    title = "Myocyte correspondences with each gene map"
    ax.set_title(title, loc="left")
    if fallback:
        ax.text(1.0, -0.16, "values rounded to 2 decimals (draft)", transform=ax.transAxes, ha="right",
                fontsize=6, color=MUTED)
    panel_label(ax, "c")
    fig.legend(handles=legend_handles(MAIN), loc="outside lower center", ncol=4, frameon=False)

    fig.savefig(out / "wp2_fig2_orthofinder_myocytes.png")
    plt.close(fig)


# ---------------------------------------------------------------------------------------------- Figure 3
def figure3(out, noise):
    runs = ITERATION_RUNS
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), layout="constrained")

    ax = axes[0]
    for key, label, color in [("dr_mm", "zebrafish → mouse", "#257de0"), ("mm_dr", "mouse → zebrafish", "#f47230")]:
        ax.plot([1, 2, 3], BASELINE_TRAJECTORY[key], color=color, linewidth=1, linestyle=(0, (3, 2)), alpha=0.7)
        ax.plot(runs["n_iter"], runs[key], color=color, linewidth=2, marker="o", markersize=5,
                markeredgecolor="white", label=label)
    ax.set_xticks([1, 2, 3, 4, 5])
    ax.set_xlabel("number of SAMap iterations")
    ax.set_ylabel("alignment score")
    ax.set_title("Alignment score", loc="left")
    ax.legend(frameon=False, loc="lower right")
    panel_label(ax, "a")

    ax = axes[1]
    ax.plot(runs["n_iter"], runs["max_abs"], color="#257de0", linewidth=2, marker="o", markersize=5,
            markeredgecolor="white", label="maximum |Δ|")
    ax.plot(runs["n_iter"], runs["mean_abs"], color="#00a888", linewidth=2, marker="s", markersize=5,
            markeredgecolor="white", label="mean |Δ|")
    if noise is not None:
        ax.axhline(noise, color=MUTED, linestyle=(0, (3, 2)), linewidth=1, label="3-species repeat, max |Δ|")
    ax.set_xticks([1, 2, 3, 4, 5])
    ax.set_xlim(0.6, 5.5)
    ax.set_ylim(-0.04, 0.29)
    ax.set_xlabel("number of SAMap iterations")
    ax.set_ylabel("|mapping score − default run|")
    ax.set_title("Difference from the default (3)", loc="left")
    ax.legend(frameon=False, loc="upper right", fontsize=6.5)
    panel_label(ax, "b")

    ax = axes[2]
    bars = ax.bar(runs["n_iter"], runs["minutes"], color="#257de0", width=0.6, edgecolor="white")
    for bar, lower in zip(bars, runs["minutes_lower_bound"]):
        if lower:
            bar.set_facecolor("white")
            bar.set_edgecolor("#257de0")
            bar.set_hatch("///")
    for x, v, lower in zip(runs["n_iter"], runs["minutes"], runs["minutes_lower_bound"]):
        ax.text(x, v + 4, f"{'≥' if lower else ''}{v}", ha="center", fontsize=7)
    ax.set_xticks([1, 2, 3, 4, 5])
    ax.set_xlabel("number of SAMap iterations")
    ax.set_ylabel("run time (min)")
    ax.set_title("Cost", loc="left")
    ax.text(0.02, 0.98, "peak RAM ≈ 123 GB for every run", transform=ax.transAxes, va="top", fontsize=6,
            color=MUTED)
    panel_label(ax, "c")

    fig.savefig(out / "wp2_fig3_iterations.png")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--comparison", type=Path, required=True)
    parser.add_argument("--samap-dir", type=Path, default=None)
    parser.add_argument("--orthofinder-stats", type=Path, default=None)
    parser.add_argument("--out", type=Path, default=Path("."))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    stability = pd.read_csv(args.comparison / "stability_vs_reference.tsv", sep="\t")
    noise = stability.query("run == 'map1_rep2' and pair == 'mm-dr'")["max_abs_delta"]
    figure1(args.comparison, args.out)
    figure2(args.comparison, args.out, args.samap_dir, args.orthofinder_stats)
    figure3(args.out, float(noise.iloc[0]) if len(noise) else None)
    print("Figures written to", args.out)


if __name__ == "__main__":
    main()
