#!/usr/bin/env python3
"""WP2 figure describing the three muscle datasets used by SAMap (fn1 mouse, fn2 zebrafish, fn3 human).

Two steps, so the heavy one runs once:
  1. --extract  reads the three SAMap input H5AD files without loading them fully (h5py, row chunks) and writes small
                summary tables to <out>/dataset_summary/: a random subsample of UMAP coordinates with cell type and
                developmental time, and, per cell type, the number of cells and the expression of marker genes
                (mean of log1p(counts per 10,000) and fraction of cells with at least one count).
  2. --plot     draws the figure from these tables.
Without option, both steps run.

Run in the SAMapv3 environment (needs h5py and anndata):
    python scripts/figures/make_wp2_dataset_figure.py --out paper/      (from WP2/)
"""
import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

# ---- Inputs: the H5AD files given to SAMap (fn1, fn2, fn3 of the SAMap notebook) -------------------------------
PROJECT_DIR = Path(__file__).resolve().parents[2]  # the WP2 folder (this script is in WP2/scripts/figures/)
PROCESSED_DIR = PROJECT_DIR / "data" / "processed_h5ad"
FILES = {
    "mm": PROCESSED_DIR / "mouse_annot_SKM_samap_ready.h5ad",   # fn1
    "dr": PROCESSED_DIR / "zebrafish_SKM_samap_ready.h5ad",     # fn2
    "hs": PROCESSED_DIR / "human_SKM_samap_ready.h5ad",         # fn3
}
CELL_TYPE_KEYS = {"hs": "celltype", "mm": "cell_type", "dr": "cell_type"}
TIME_KEYS = {"hs": "adj_stage", "mm": "author_day", "dr": "timepoint"}
TIME_UNITS = {"hs": "post-conception week", "mm": "embryonic day", "dr": "hours post-fertilisation"}
SPECIES_ORDER = ["hs", "mm", "dr"]
SPECIES_NAME = {"hs": "Human", "mm": "Mouse", "dr": "Zebrafish"}
SPECIES_COLOR = {"hs": "#e24d8b", "mm": "#6a4ce2", "dr": "#008a17"}
MAX_CELLS_PLOTTED = 40_000
CHUNK_ROWS = 20_000

# Stage of each cell type, as in the comparison notebook (the last stage listed sets the colour).
STAGES = {
    "hs": {"PAX3+MyoProg": ["Progenitor"], "PAX7+MyoProg": ["Progenitor"],
           "MyoB1": ["Myoblast"], "MyoB2": ["Myoblast"],
           "MyoC1": ["Myocyte"], "MyoC2": ["Myocyte"], "MYH3+MyoC": ["Myocyte"], "MYL3+MyoC": ["Myocyte"]},
    "mm": {"MyoProg_Pax3": ["Progenitor"], "MyoProg_Pax7_Col15": ["Progenitor"],
           "MyoProg_Pax3_Pax7": ["Progenitor"], "MyoProg_Pax7_Mki67": ["Progenitor"],
           "MyoB_Jam3": ["Myoblast"], "MyoB_Cadm1_Myf5": ["Myoblast"], "MyoB_Mki67": ["Myoblast"],
           "MyoC": ["Myocyte"], "MyoC_Myh3": ["Myocyte"], "MyoC_Myh8": ["Myocyte"]},
    "dr": {"adaxial cell": ["Progenitor"], "myoblast": ["Progenitor", "Myoblast"],
           "fast muscle myoblast": ["Myoblast"], "slow muscle myoblast": ["Myoblast"],
           "fast muscle cell": ["Myocyte"], "slow muscle cell": ["Myocyte"], "muscle cell": ["Myocyte"],
           "mesenchymal cell": ["Other"], "mesodermal cell": ["Other"], "tendon cell": ["Other"]},
}
STAGE_ORDER = ["Progenitor", "Myoblast", "Myocyte", "Other"]
STAGE_RAMP = {"Progenitor": "Blues", "Myoblast": "Oranges", "Myocyte": "Greens", "Other": "Greys"}

# Marker groups: label, then candidate gene names for human, mouse, zebrafish (first one found is used;
# "name__ENS..." SAMap names also match).
MARKERS = [
    ("PAX3", ["PAX3"], ["Pax3"], ["pax3a"]),
    ("PAX7", ["PAX7"], ["Pax7"], ["pax7a", "pax7b"]),
    ("MEOX1", ["MEOX1"], ["Meox1"], ["meox1"]),
    ("MKI67", ["MKI67"], ["Mki67"], ["mki67"]),
    ("MYF5", ["MYF5"], ["Myf5"], ["myf5"]),
    ("MYOD1", ["MYOD1"], ["Myod1"], ["myod1"]),
    ("MYOG", ["MYOG"], ["Myog"], ["myog"]),
    ("MYMK", ["MYMK", "TMEM8C"], ["Mymk", "Tmem8c"], ["mymk"]),
    ("Embryonic/fast MyHC", ["MYH3"], ["Myh3"], ["myhz2"]),
    ("Slow MyHC", ["MYH7"], ["Myh7"], ["smyhc1"]),
    ("SCX", ["SCX"], ["Scx"], ["scxa"]),
    ("COL1A1", ["COL1A1"], ["Col1a1"], ["col1a1a"]),
]

plt.rcParams.update({
    "font.family": ["Inter", "DejaVu Sans"], "font.size": 7.5, "axes.titlesize": 8.5, "axes.titleweight": "bold",
    "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
    "axes.spines.right": False, "axes.edgecolor": "#555555", "savefig.dpi": 300, "savefig.bbox": "tight",
})
INK, MUTED = "#191919", "#666666"


# ------------------------------------------------------------------------------------------------- extraction
def _read_elem():
    try:
        from anndata.io import read_elem
    except ImportError:
        from anndata.experimental import read_elem
    return read_elem


def _matrix_format(group):
    encoding = group.attrs.get("encoding-type", group.attrs.get("h5sparse_format", ""))
    encoding = encoding.decode() if isinstance(encoding, bytes) else str(encoding)
    return "csc" if "csc" in encoding else "csr"


def find_gene(var_names, candidates):
    names = pd.Index(var_names)
    for candidate in candidates:
        if candidate in names:
            return candidate
        prefixed = [n for n in names if n.startswith(candidate + "__")]
        if prefixed:
            return prefixed[0]
    return None


def library_and_markers(f, n_obs, n_var, marker_idx):
    """Per-cell total counts and the count columns of the marker genes, read chunk by chunk."""
    import scipy.sparse as sp
    X = f["X"]
    markers = np.zeros((n_obs, len(marker_idx)), dtype=np.float32)
    if not hasattr(X, "keys"):                                         # dense matrix
        totals = np.zeros(n_obs)
        for r0 in range(0, n_obs, CHUNK_ROWS):
            block = X[r0:r0 + CHUNK_ROWS]
            totals[r0:r0 + len(block)] = block.sum(1)
            markers[r0:r0 + len(block)] = block[:, marker_idx]
        return totals, markers
    indptr = X["indptr"][:]
    if _matrix_format(X) == "csr":
        totals = np.zeros(n_obs)
        for r0 in range(0, n_obs, CHUNK_ROWS):
            r1 = min(r0 + CHUNK_ROWS, n_obs)
            s, e = indptr[r0], indptr[r1]
            block = sp.csr_matrix((X["data"][s:e], X["indices"][s:e], indptr[r0:r1 + 1] - s), shape=(r1 - r0, n_var))
            totals[r0:r1] = np.asarray(block.sum(1)).ravel()
            markers[r0:r1] = block[:, marker_idx].toarray()
            print(f"    rows {r1:,}/{n_obs:,}", end="\r", flush=True)
        print()
        return totals, markers
    totals = np.zeros(n_obs)                                           # CSC: columns are genes
    step = 50_000_000
    for s in range(0, int(indptr[-1]), step):
        totals += np.bincount(X["indices"][s:s + step], weights=X["data"][s:s + step], minlength=n_obs)
    for k, j in enumerate(marker_idx):
        s, e = indptr[j], indptr[j + 1]
        markers[X["indices"][s:e], k] = X["data"][s:e]
    return totals, markers


def extract(out_dir):
    import h5py
    read_elem = _read_elem()
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0)
    for sid in SPECIES_ORDER:
        path = FILES[sid]
        print(f"{SPECIES_NAME[sid]}: {path}", flush=True)
        with h5py.File(path, "r") as f:
            obs = read_elem(f["obs"])
            var_names = read_elem(f["var"]).index.astype(str)
            n_obs, n_var = len(obs), len(var_names)
            cell_type = obs[CELL_TYPE_KEYS[sid]].astype(str).to_numpy()
            time_key = TIME_KEYS[sid]
            time = obs[time_key].astype(str).to_numpy() if time_key in obs else np.full(n_obs, "")
            if "obsm" not in f or "X_umap" not in f["obsm"]:
                raise KeyError(f"{path} has no obsm['X_umap']")
            umap = f["obsm"]["X_umap"][:, :2]

            used, marker_idx = {}, []
            for label, *candidates in MARKERS:
                gene = find_gene(var_names, candidates[SPECIES_ORDER.index(sid)])
                used[label] = gene
                if gene is not None:
                    marker_idx.append(var_names.get_loc(gene))
            totals, counts = library_and_markers(f, n_obs, n_var, marker_idx)

        keep = rng.choice(n_obs, size=min(MAX_CELLS_PLOTTED, n_obs), replace=False)
        pd.DataFrame({"umap1": umap[keep, 0], "umap2": umap[keep, 1], "cell_type": cell_type[keep],
                      "time": time[keep]}).to_csv(out_dir / f"{sid}_cells.tsv", sep="\t", index=False)

        lognorm = np.log1p(counts / np.maximum(totals, 1)[:, None] * 1e4)
        rows = []
        present = [label for label, gene in used.items() if gene is not None]
        for ct in pd.unique(cell_type):
            mask = cell_type == ct
            row = {"cell_type": ct, "n_cells": int(mask.sum())}
            for k, label in enumerate(present):
                row[f"mean|{label}"] = float(lognorm[mask, k].mean())
                row[f"frac|{label}"] = float((counts[mask, k] > 0).mean())
            rows.append(row)
        table = pd.DataFrame(rows)
        table.to_csv(out_dir / f"{sid}_markers.tsv", sep="\t", index=False)
        pd.Series(used, name="gene").rename_axis("marker").to_csv(out_dir / f"{sid}_marker_genes.tsv", sep="\t")
        times = pd.Series(time).value_counts().sort_index()
        times.rename_axis("time").rename("n_cells").to_csv(out_dir / f"{sid}_time_counts.tsv", sep="\t")
        print(f"  {n_obs:,} cells, {table.shape[0]} cell types; markers used: "
              + ", ".join(f"{k}={v}" for k, v in used.items()), flush=True)


# --------------------------------------------------------------------------------------------------- plotting
def stage_of(sid, cell_type):
    return STAGES[sid].get(cell_type, ["Other"])[-1]


def ordered_types(sid, types):
    return sorted(types, key=lambda t: (STAGE_ORDER.index(stage_of(sid, t)), t))


def type_colors(sid, types):
    colors = {}
    for stage in STAGE_ORDER:
        members = [t for t in types if stage_of(sid, t) == stage]
        ramp = plt.get_cmap(STAGE_RAMP[stage])
        low, high = (0.3, 0.65) if stage == "Other" else (0.45, 0.9)
        for i, t in enumerate(members):
            colors[t] = ramp(low + (high - low) * i / (len(members) - 1) if len(members) > 1 else (low + high) / 2)
    return colors


def time_value(label):
    """Numeric value of a time label (e.g. 'PCW6.5', 'E10.5', '24'); mouse postnatal 'P0' is placed after E19.5."""
    text = str(label).strip()
    match = re.search(r"\d*\.?\d+", text)
    if not match:
        return np.nan
    value = float(match.group())
    return value + 19.5 if re.match(r"^P\d", text) else value


TIME_CMAP = LinearSegmentedColormap.from_list("time", ["#d6e6f8", "#257de0", "#0b2a5b"])


def plot(summary, out):
    fig = plt.figure(figsize=(7.2, 9.4), layout="constrained")
    grid = fig.add_gridspec(4, 3, height_ratios=[1, 1, 1, 1.2], width_ratios=[1.1, 1.15, 1.05])
    letters = iter("abcdefghij")
    marker_tables, marker_genes = {}, {}

    for row, sid in enumerate(SPECIES_ORDER):
        cells = pd.read_csv(summary / f"{sid}_cells.tsv", sep="\t", dtype={"time": str}, keep_default_na=False)
        table = pd.read_csv(summary / f"{sid}_markers.tsv", sep="\t")
        marker_tables[sid] = table
        marker_genes[sid] = pd.read_csv(summary / f"{sid}_marker_genes.tsv", sep="\t", index_col=0)["gene"]
        types = ordered_types(sid, table["cell_type"].tolist())
        colors = type_colors(sid, types)
        order = np.random.default_rng(1).permutation(len(cells))
        cells = cells.iloc[order]

        ax = fig.add_subplot(grid[row, 0])
        ax.scatter(cells["umap1"], cells["umap2"], s=0.4, linewidths=0, rasterized=True,
                   c=[colors.get(t, "#cccccc") for t in cells["cell_type"]])
        ax.set_xticks([]), ax.set_yticks([])
        ax.set_xlabel("UMAP1", fontsize=6.5, color=MUTED), ax.set_ylabel("UMAP2", fontsize=6.5, color=MUTED)
        ax.set_title(f"{SPECIES_NAME[sid]}: cell types", loc="left", color=SPECIES_COLOR[sid])
        ax.text(-0.04, 1.06, next(letters), transform=ax.transAxes, fontsize=11, fontweight="bold", ha="right")

        ax = fig.add_subplot(grid[row, 1])
        values = cells["time"].map(time_value)
        known = values.notna()
        ax.scatter(cells.loc[~known, "umap1"], cells.loc[~known, "umap2"], s=0.4, c="#dddddd", linewidths=0,
                   rasterized=True)
        image = ax.scatter(cells.loc[known, "umap1"], cells.loc[known, "umap2"], s=0.4, linewidths=0,
                           c=values[known], cmap=TIME_CMAP, rasterized=True)
        ax.set_xticks([]), ax.set_yticks([])
        ax.set_xlabel("UMAP1", fontsize=6.5, color=MUTED)
        ax.set_title("Developmental time", loc="left")
        if known.any():
            bar = fig.colorbar(image, ax=ax, shrink=0.7, pad=0.02)
            bar.set_label(TIME_UNITS[sid] + (" (P0 = 19.5)" if sid == "mm" else ""), fontsize=6.5)
            bar.ax.tick_params(labelsize=6)
        ax.text(-0.04, 1.06, next(letters), transform=ax.transAxes, fontsize=11, fontweight="bold", ha="right")

        ax = fig.add_subplot(grid[row, 2])
        counts = table.set_index("cell_type").loc[types, "n_cells"]
        y = np.arange(len(types))
        ax.barh(y, counts, color=[colors[t] for t in types], edgecolor="white", height=0.75)
        for yi, n in zip(y, counts):
            ax.text(n * 1.15, yi, f"{n:,}", va="center", fontsize=6, color=INK)
        ax.set_xscale("log")
        ax.set_xlim(max(counts.min() / 2, 1), counts.max() * 12)
        ax.set_yticks(y, types, fontsize=6.5)
        ax.invert_yaxis()
        ax.grid(axis="x", color="#e6e6e6", linewidth=0.5)
        ax.set_axisbelow(True)
        ax.set_xlabel("cells (log scale)", fontsize=6.5)
        ax.set_title(f"{counts.sum():,} cells", loc="left")
        ax.text(-0.04, 1.06, next(letters), transform=ax.transAxes, fontsize=11, fontweight="bold", ha="right")

    # Stage legend for the colour families
    handles = [Line2D([], [], marker="s", linestyle="none", markersize=7, color=plt.get_cmap(STAGE_RAMP[s])(0.7),
                      label=s) for s in STAGE_ORDER]
    fig.legend(handles=handles, loc="outside upper center", ncol=4, frameon=False, title="Colour family = stage",
               title_fontsize=7)

    # Marker dot plot across species: columns = cell types, rows = marker groups
    ax = fig.add_subplot(grid[3, :])
    labels = [m[0] for m in MARKERS]
    columns = []
    for sid in SPECIES_ORDER:
        types = ordered_types(sid, marker_tables[sid]["cell_type"].tolist())
        columns += [(sid, t) for t in types]
    blue = LinearSegmentedColormap.from_list("expr", ["#e8f1fc", "#257de0", "#0b2a5b"])
    for x, (sid, t) in enumerate(columns):
        row = marker_tables[sid].set_index("cell_type").loc[t]
        for yi, label in enumerate(labels):
            mean_col, frac_col = f"mean|{label}", f"frac|{label}"
            if mean_col not in row.index:
                ax.scatter(x, yi, marker="x", s=8, color="#bbbbbb", linewidths=0.6)
                continue
            top = marker_tables[sid][mean_col].max()
            scaled = row[mean_col] / top if top > 0 else 0
            ax.scatter(x, yi, s=4 + 70 * row[frac_col], color=blue(scaled), edgecolor="#555555", linewidths=0.2)
    ax.set_yticks(range(len(labels)), labels, fontsize=6.8)
    ax.set_xticks(range(len(columns)), [t for _, t in columns], rotation=60, ha="right", fontsize=6.3)
    ax.set_ylim(len(labels) - 0.4, -1.6)
    ax.set_xlim(-0.6, len(columns) - 0.4)
    ax.grid(False)
    start = 0
    for sid in SPECIES_ORDER:
        n = sum(1 for s, _ in columns if s == sid)
        ax.plot([start - 0.3, start + n - 0.7], [-1.1, -1.1], color=SPECIES_COLOR[sid], linewidth=3,
                solid_capstyle="butt")
        ax.text(start + (n - 1) / 2, -1.35, SPECIES_NAME[sid], ha="center", va="bottom", fontsize=7.5,
                fontweight="bold", color=SPECIES_COLOR[sid])
        if start:
            ax.axvline(start - 0.5, color="#dddddd", linewidth=0.6)
        start += n
    ax.set_title("Marker genes (colour: mean expression scaled within species; size: % of cells expressing)",
                 loc="left", pad=16)
    ax.text(-0.02, 1.02, next(letters), transform=ax.transAxes, fontsize=11, fontweight="bold", ha="right")
    for pct in (25, 50, 100):
        ax.scatter([], [], s=4 + 70 * pct / 100, color="#9dbfe8", edgecolor="#555555", linewidths=0.2,
                   label=f"{pct}%")
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False, fontsize=6.5, title="expressing",
              title_fontsize=6.5)

    fig.savefig(out / "wp2_fig_datasets.png")
    plt.close(fig)
    print("written", out / "wp2_fig_datasets.png")
    for sid in SPECIES_ORDER:
        print(SPECIES_NAME[sid], "marker genes:", dict(marker_genes[sid].dropna()))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=Path("."))
    parser.add_argument("--extract", action="store_true", help="only read the H5AD files and write the summaries")
    parser.add_argument("--plot", action="store_true", help="only draw the figure from existing summaries")
    args = parser.parse_args()
    summary = args.out / "dataset_summary"
    if args.extract or not args.plot:
        extract(summary)
    if args.plot or not args.extract:
        plot(summary, args.out)


if __name__ == "__main__":
    main()
