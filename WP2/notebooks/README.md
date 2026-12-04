# Notebooks – data preparation, SAMap integrations and comparison

Kernel: conda environment `SAMapv3` (Python 3.12, `sc-samap==3.0.1`).
Before running, set `PROJECT_DIR` (absolute path of `WP2/`) in the configuration cell of each notebook, and
`RAW_DIR` (folder with the original H5AD files) in notebook 1.

| Notebook | Gene map | Output tag |
|---|---|---|
| `SAMap_v3.0_Dre_Hsa_Mmu_annot2.ipynb` | preparation of the three datasets + **map1** (BLAST, `maps_blast_fixed/`) | `3spec_map1` (`3spec_map1_rep2` for the repeat) |
| `SAMap_v3.0_Dre_Hsa_Mmu_annot2_map2.ipynb` | **map2** (MMseqs2, `maps_mmseqs/`) | `3spec_map2` |
| `Orthofinder_SAMap.ipynb` | **map3** (`maps_orthofinder/`) or **map3b** (`maps_orthofinder_gar_rescued/`), set with `MAP_VARIANT` | `3spec_map3`, `3spec_map3b` |
| `SAMap_3species_compare_gene_maps.ipynb` | comparison of all runs | `data/samap/comparison_3maps/` |
| `SAMap_v3.0_Dre_Hsa_Mmu_annot2_params.ipynb` | side study: number of SAMap iterations (mouse–zebrafish, map1, CPU) | `data/samap/params_map1/` |

Each SAMap notebook uses the same three H5AD files, cell-type keys (`hs: celltype`, `mm: cell_type`,
`dr: cell_type`), SAMap defaults and backend. `scripts/05_run_samap_3species.py` runs the same SAMap steps from a
terminal (recommended for long GPU runs); the comparison notebook only needs the files written by either.

## Quick start for the benchmark

You do **not** need to rerun the data preparation to benchmark gene maps.

1. Download the SAMap-ready H5AD files (*link to be added*) into `data/processed_h5ad/`:

   | File | Content |
   |---|---|
   | `human_SKM_samap_ready.h5ad` | human skeletal muscle lineage, raw counts in `.X`, author cell types (`celltype`) |
   | `mouse_annot_SKM_samap_ready.h5ad` | mouse, raw counts in `.X`, **re-annotated** (`cell_type` = manual labels, original labels in `cell_type_origin`) |
   | `zebrafish_SKM_samap_ready.h5ad` | zebrafish myogenic compartment, unperturbed embryos, raw counts in `.X` |

   The annotations are frozen in these files: use them rather than re-clustering, so that every gene map is compared
   on exactly the same labels.

2. Build a gene map with the scripts (see `scripts/README.md`), or use your own folder with the SAMap layout
   (`hsmm/`, `hsdr/`, `mmdr/`, each with `<a>_to_<b>.txt` and `<b>_to_<a>.txt`).

3. Run SAMap: open the map2 notebook (it only reads the three ready H5AD files), set `MAPS_DIR` to your map folder and
   `TAG` to a new suffix, or run `scripts/05_run_samap_3species.py --maps <folder> --tag <suffix>`.

4. Add the run to `RUNS` in the comparison notebook and run it.

## 1. `SAMap_v3.0_Dre_Hsa_Mmu_annot2.ipynb` – preparation + map1 (BLAST)

1. **Dataset selection and FAIR considerations** – why the human dataset, obtained from the authors, is the weak point
   for FAIRness, and why it is now included.
2. **GPU fixes** for sc-samap 3.0.1 (same code as `scripts/00_patch_samap_gpu.py`).
3. **Gene identifier harmonization** – symbols as SAMap names, `Symbol__EnsemblGeneID` for ambiguous symbols.
4. **Construction of gene maps** – terminal commands (not executed by *Run All*): scripts 01–02, SAMap
   `map_genes.sh` for hs↔mm, hs↔dr and mm↔dr, identifier repair with script 03b (→ `maps_blast_fixed/`).
5. **Zebrafish myogenic compartment** – unperturbed embryos (`perturbation_strategy == "na"`) from slow and fast
   muscle, somite, presomitic mesoderm, myotome, craniocervical muscle and hypaxial musculature (101,871 cells).
6. **Raw count matrices** – diagnostics of `.X`, `.raw.X` and layers; mouse raw counts moved to `.X`, normalized
   values kept in `layers["X_normalized_original"]`.
7. **Mouse reanalysis and manual annotation** – normalization, HVG, PCA, Leiden (resolutions 0.3–1.0), UMAP,
   markers, myogenesis gene-set scores, manual labels on `leiden_re_0.4` (`MANUAL_ANNOTATIONS`).
   `REBUILD_MOUSE_ANNOTATION = False` (default) reloads the saved annotated H5AD; `True` recomputes everything and
   rewrites it.
8. **Three-species SAMap integration** with `f_maps = maps_blast_fixed/` – mapping scores, Sankey plots,
   `GenePairFinder` gene pairs, joint UMAP. The outputs shown are those of the repeat run (`3spec_map1_rep2`).

Outputs: `data/processed_h5ad/*_samap_ready.h5ad`, `data/processed_h5ad/mouse_annot_SKM_samap_ready.h5ad`,
`Marker_annot_df.csv`, and in `data/samap/`: `MappingD_mm_dr_hs_annot_<tag>.csv`, `MappingT_mm_dr_hs_annot_<tag>.csv`,
`GenePair_mm_dr_hs_annot_<tag>.tsv`, `sankey_<tag>.html`, `samap_mm_dr_hs_annot_<tag>.h5ad`.

## 2. `SAMap_v3.0_Dre_Hsa_Mmu_annot2_map2.ipynb` – map2 (MMseqs2)

Same SAMap steps as notebook 1 on the same H5AD files, with `f_maps = maps_mmseqs/` (built by
`scripts/03_build_mmseqs_maps.py`). All outputs carry the suffix `3spec_map2`.

## 3. `Orthofinder_SAMap.ipynb` – map3 and map3b (BLAST + OrthoFinder)

First version by Marion (mouse–zebrafish OrthoFinder ortholog pairs with constant scores, in the git history),
rewritten for the family-constraint maps of the report. Commands to build the maps with
`scripts/04_build_orthofinder_maps.py` (OrthoFinder environment), a summary of what the family constraint keeps from
the BLAST map (records, bit score, best hits), then the same SAMap steps. Also saves
the alignment score after each SAMap iteration (`alignment_per_iteration_<tag>.tsv`) and the joint UMAP. Choose the
variant with `MAP_VARIANT = "map3"` or `"map3b"`; the outputs shown are those of map3b.

## 4. `SAMap_3species_compare_gene_maps.ipynb` – comparison of the gene maps

Reads the saved files of every run listed in `RUNS` (map1, its repeat, map2, map3, map3b); it does not rerun SAMap,
except optionally the map1 repeat (section 1). Each comparison changes one factor: map2 vs map1 (search engine), map3
vs map1 (family constraint), map3b vs map3 (corrected families), map1 repeat vs map1 (run-to-run noise).

| Section | Question |
|---|---|
| 4 | What changes in the input maps (genes covered, gene pairs, overlap)? |
| 5 | Are the differences larger than the run-to-run noise? Which best partners change? |
| 6 | Are the three species pairs consistent (direct mapping vs. through the third species)? |
| 7 | Do linked cell types share a developmental stage (progenitor / myoblast / myocyte), compared with chance? |
| 8 | Which cell types are linked: mutual best partners, three-species triads (`TRIAD_THR = 0.2`)? |
| 9 | Why do gene pairs change: is a lost gene pair absent from the run's input map? |
| 10 | Homology links of myogenic families: MRFs, PAX3/PAX7, myosin heavy chains |
| 11–12 | Alignment scores and summary table |

The stage of each cell type (`STAGES`) was set before looking at the results; a sensitivity variant counts zebrafish
`mesodermal cell` as progenitors. Outputs (tables and figures) go to `data/samap/comparison_3maps/`.

## 5. `SAMap_v3.0_Dre_Hsa_Mmu_annot2_params.ipynb` – number of SAMap iterations (side study)

Run on the two-species set-up (mouse–zebrafish, map1, CPU), before the three-species runs. Repeats the SAMap steps
for several parameter settings, one sub-folder per run in `data/samap/params_map1/<run_id>/`, then compares each run
with `baseline` (defaults): alignment scores per iteration, score concordance, best partners, gene-pair overlap, run
time and peak memory. Runs analysed: `baseline` (3 iterations), `iter1`, `iter4`, `iter5`. The grid also lists
other parameters (`cross_species_k`, `neighborhood_sizes`, `resolutions`, ...) that were not run.

## Other notebooks in this folder

* `compare_gene_mapping_methods.ipynb` (Nada Orsulics, see `GENE_MAPPING_COMPARISON.md`) – preliminary comparison of
  the first mouse–zebrafish MappingT tables of map1, map2 and of the first OrthoFinder map (ortholog pairs with
  constant scores, first version of `Orthofinder_SAMap.ipynb`). Superseded by `SAMap_3species_compare_gene_maps.ipynb`.
