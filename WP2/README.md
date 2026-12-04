# WP2 – Benchmarking gene homology maps for SAMap

**Project 23 · BioHackathon Europe 2026 · ELIXIR Single-Cell Omics**
*Single-cell dataset integration across repositories and species for cell-type homology analyses*

This work package corresponds to **Axis 2 (preprocessing benchmark)**. It asks how the choice of the initial gene
homology graph ("gene map") changes a SAMap cross-species integration, using developmental skeletal myogenesis in
**human**, **mouse** and **zebrafish** as the biological use case. A second tissue, adult liver of human and mouse,
is analysed in [`liver_human_mouse/`](liver_human_mouse/).

Everything else is kept fixed: same cells, same SAMap-ready count matrices, frozen cell-type annotations, SAMap
default parameters and the same compute backend (GPU) for every run. Only the gene map changes.

| Run | Gene map | Built by | Maps folder | SAMap run | Output tag |
|---|---|---|---|---|---|
| **map1** (reference) | BLAST: SAMap `map_genes.sh` (tblastx) on one cDNA per gene, gene identifiers repaired | `map_genes.sh` + `scripts/03b_repair_blast_map_ids.py` | `maps_blast_fixed/` | `notebooks/SAMap_v3.0_Dre_Hsa_Mmu_annot2.ipynb` or `scripts/05_run_samap_3species.py` | `3spec_map1` |
| map1 repeat | same as map1, SAMap run a second time (run-to-run noise) | – | `maps_blast_fixed/` | notebook 1 with `TAG = "3spec_map1_rep2"`, or script 05 | `3spec_map1_rep2` |
| **map2** | MMseqs2 translated search on the same cDNAs | `scripts/03_build_mmseqs_maps.py` | `maps_mmseqs/` | `notebooks/SAMap_v3.0_Dre_Hsa_Mmu_annot2_map2.ipynb` | `3spec_map2` |
| **map3** | map1 records kept only when both genes share an OrthoFinder root gene family (OrthoFinder on human, mouse, zebrafish) | `scripts/04_build_orthofinder_maps.py` | `maps_orthofinder/` | `notebooks/Orthofinder_SAMap.ipynb` | `3spec_map3` |
| **map3b** | as map3, OrthoFinder run with spotted gar as helper species, and genes left out by OrthoFinder added to the family of their best DIAMOND hit | `scripts/04_build_orthofinder_maps.py --variant gar --rescue` | `maps_orthofinder_gar_rescued/` | same notebook, `MAP_VARIANT = "map3b"` | `3spec_map3b` |

The runs are compared in `notebooks/SAMap_3species_compare_gene_maps.ipynb`: input maps (genes covered, gene
pairs), differences against the run-to-run noise level, stage concordance (progenitor / myoblast / myocyte),
consistency of the three species pairs (direct vs. through the third species), cell-type links and three-species
triads, gene pairs gained or lost and whether the input map explains them, and homology links of myogenic gene
families (MRFs, PAX3/PAX7, myosin heavy chains).

Side study: the number of SAMap iterations (1, 3, 4, 5) on the mouse–zebrafish integration with map1, in
`notebooks/SAMap_v3.0_Dre_Hsa_Mmu_annot2_params.ipynb`.

---

## Repository layout

The layout mirrors the working project directory used by the scripts and notebooks (`ROOT` in the scripts,
`PROJECT_DIR` in the notebooks). **`WP2/` is that directory.** Folders marked *not versioned* are created by the
scripts or are too large for GitHub.

```
WP2/
├── README.md                         ← this file
├── scripts/                          ← references, gene maps, SAMap runs (see scripts/README.md)
│   ├── 00_patch_samap_gpu.py         GPU fixes for sc-samap 3.0.1 (once per environment)
│   ├── 01_download_transcriptomes.sh
│   ├── 02_build_samap_fastas.py
│   ├── 03_build_mmseqs_maps.py       map2
│   ├── 03b_repair_blast_map_ids.py   map1 (identifier repair of the map_genes.sh output)
│   ├── 04_build_orthofinder_maps.py  map3, map3b
│   ├── 04c_check_family_assignment.py
│   ├── 05_run_samap_3species.py      SAMap run from a terminal, any map
│   └── figures/                      figures of the WP2 report
├── notebooks/                        ← data preparation, SAMap runs, comparison (see notebooks/README.md)
├── liver_human_mouse/                ← second tissue: human–mouse liver (own README)
├── refs/                             (not versioned)
│   ├── raw/                          downloaded transcriptomes (script 01)
│   ├── samap/                        one-sequence-per-gene FASTAs (script 02)
│   ├── mappings/                     gene-name and selected-transcript tables (script 02)
│   ├── orthofinder/                  proteomes and OrthoFinder run, map3 (script 04)
│   └── orthofinder_gar/              same with spotted gar, map3b (script 04 --variant gar)
├── maps/                             (not versioned) raw BLAST maps of map_genes.sh
├── maps_blast_fixed/                 (not versioned) map1
├── maps_mmseqs/                      (not versioned) map2
├── maps_orthofinder/                 (not versioned) map3
├── maps_orthofinder_gar_rescued/     (not versioned) map3b
└── data/
    ├── processed_h5ad/               (not versioned) SAMap-ready H5AD files (notebook 1)
    └── samap/                        mapping tables, gene pairs, SAMap H5AD (per tag); comparison_3maps/
```

Each `maps*/` folder is passed to SAMap as `f_maps`; SAMap expects one folder per species pair (`hsmm`, `hsdr`,
`mmdr`) containing `<a>_to_<b>.txt` and `<b>_to_<a>.txt` in 12-column BLAST tabular format.

---

## Data

| Species | Source | Cells | Cell-type key | Time key |
|---|---|---|---|---|
| Human (*Homo sapiens*) | Skeletal muscle lineage of the human embryonic limb atlas (Zhang *et al.* 2024; [CZ CELLxGENE](https://cellxgene.cziscience.com/e/f7c1c579-2dc0-47e2-ba19-8165c5a0e353.cxg/)). SAMap uses a raw-count object provided by the authors, `221024LimbCellranger3annotated_filtered_adjusted_skm_lineage_raw_counts_20260817.h5ad` (*public accession of this exact object to be added*) | 12,376 | `celltype` (8 types) | `adj_stage` |
| Mouse (*Mus musculus*) | CZ CELLxGENE collection `45d5d2c3-bc28-4814-aed6-0bb6f0e11c82`, muscle cells (Qiu *et al.* 2024), re-annotated in notebook 1 | 305,003 | `cell_type` (10 types) | `author_day` |
| Zebrafish (*Danio rerio*) | CZ CELLxGENE collection `4ea9a90e-1dad-4c67-b1e3-8488ab7dc269`, myogenic compartment of unperturbed embryos (ZSCAPE, Saunders *et al.* 2023; *to be confirmed*) | 101,871 | `cell_type` (10 types) | `timepoint` |

Raw H5AD files are not stored in this repository. Download them from the sources above and set their folder in
`scripts/02_build_samap_fastas.py` (`RAW_H5AD_DIR`) and in notebook 1 (`RAW_DIR`).

**Transcriptome / proteome references**, matched to the annotation used to build each count matrix:

| Species | cDNA (scripts 01–02) | Proteins (script 04) |
|---|---|---|
| Human | GENCODE v32 transcripts (annotation of the 10x reference GRCh38-2020-A used for the count matrix) | GENCODE v32 `pc_translations` |
| Mouse | GENCODE vM12 transcripts, GRCm38 | GENCODE vM12 `pc_translations` |
| Zebrafish | Ensembl 116 cDNA, GRCz11 | Ensembl 116 peptides |
| Spotted gar (*Lepisosteus oculatus*), map3b only | – | Ensembl 116 peptides (LepOcu1); used only to infer gene families |

---

## Requirements

* Conda environment `SAMapv3`: Python 3.12, `sc-samap==3.0.1`, Scanpy ≥ 1.10 (with `igraph`/`leidenalg`),
  `anndata`, `pandas`, `numpy`, `scipy`, `matplotlib`, `holoviews` + `bokeh` (Sankey plots).
  GPU runs use the CUDA backend of sc-samap (CuPy) and need the fixes of `scripts/00_patch_samap_gpu.py`.
* BLAST+ and the SAMap repository (`map_genes.sh`) for map1.
* MMseqs2 for map2: `conda install -c conda-forge -c bioconda mmseqs2`.
* OrthoFinder 3.2 (with DIAMOND) for map3/map3b, in its own environment:
  `conda create -n orthofinder -c conda-forge -c bioconda --strict-channel-priority orthofinder`.
* `wget`, `gzip`.

---

## Configuring paths

The scripts find the project folder themselves (`ROOT` = the folder that contains `scripts/`). Edit only:

| File | Variable | Set to |
|---|---|---|
| `scripts/02_build_samap_fastas.py` | `RAW_H5AD_DIR` | folder with the original (unmodified) H5AD files |
| every notebook (configuration cell) | `PROJECT_DIR` | absolute path of this `WP2/` folder |
| notebook 1 (configuration cell) | `RAW_DIR` | folder with the original H5AD files |

`THREADS` (scripts 03, 04 and the `map_genes.sh` snippet of notebook 1) should be adapted to your machine.

---

## Running the workflow

Run from the `WP2/` folder.

```bash
# 0. GPU only, once per SAMapv3 environment: fixes for sc-samap 3.0.1
python scripts/00_patch_samap_gpu.py

# 1. cDNA references, then one sequence per gene with FASTA IDs = SAMap gene names
bash scripts/01_download_transcriptomes.sh                 # -> refs/raw/
python scripts/02_build_samap_fastas.py                    # -> refs/samap/, refs/mappings/

# 2. map1 – BLAST with SAMap's map_genes.sh for hs-mm, hs-dr and mm-dr (commands in notebook 1), then repair IDs
git clone https://github.com/atarashansky/SAMap.git SAMap_git
./SAMap_git/map_genes.sh --tr1 refs/samap/human.GRCh38.GENCODEv32.samap.fa --t1 nucl --n1 hs \
                         --tr2 refs/samap/mouse.GRCm38.GENCODEvM12.samap.fa --t2 nucl --n2 mm --threads 24
#    (same for hs-dr and mm-dr)                            -> maps/
python scripts/03b_repair_blast_map_ids.py                 # -> maps_blast_fixed/

# 3. map2 – MMseqs2                                         -> maps_mmseqs/
python scripts/03_build_mmseqs_maps.py

# 4. map3 and map3b – OrthoFinder family constraint on map1
conda run -n orthofinder python scripts/04_build_orthofinder_maps.py                         # -> maps_orthofinder/
conda run -n orthofinder python scripts/04_build_orthofinder_maps.py --variant gar           # OrthoFinder with gar
conda run -n orthofinder python scripts/04_build_orthofinder_maps.py --variant gar --rescue  # -> maps_orthofinder_gar_rescued/

# 5. SAMap-ready H5AD files: notebook 1, sections before the SAMap integration -> data/processed_h5ad/

# 6. SAMap runs (about 1.5 h each on GPU), from a terminal or from the notebooks
mkdir -p logs
nohup python -u scripts/05_run_samap_3species.py --maps maps_blast_fixed --tag 3spec_map1 > logs/samap_3spec_map1.log 2>&1 &
#    --maps maps_blast_fixed --tag 3spec_map1_rep2 | --maps maps_mmseqs --tag 3spec_map2
#    --maps maps_orthofinder --tag 3spec_map3      | --maps maps_orthofinder_gar_rescued --tag 3spec_map3b

# 7. Comparison of all runs: notebooks/SAMap_3species_compare_gene_maps.ipynb -> data/samap/comparison_3maps/
```

> Scripts 03, 03b and 04 skip a species pair whose output folder already exists. To rebuild a map, delete or rename
> its pair folder. Script 04 stops if an existing pair folder was not written by it (no `filter_summary.json`).

---

## SAMap gene naming

Mouse and zebrafish CELLxGENE objects use Ensembl gene IDs as `var_names`; the human object uses gene symbols. SAMap
features are gene symbols, and symbols shared by several Ensembl genes are disambiguated:

* unique symbol → `GeneSymbol`
* ambiguous symbol → `GeneSymbol__EnsemblGeneID` (e.g. `rimbp2__ENSDARG…`)

The same names are used in the H5AD files, the FASTA headers and every gene map. The correspondence is stored in
`refs/mappings/<species>.gene_names.tsv` (`hu`, `mm`, `zf`).

---

## Outputs

| Path | Content |
|---|---|
| `refs/mappings/*.gene_names.tsv` | Ensembl ID ↔ symbol ↔ SAMap name, ambiguity flag |
| `refs/mappings/*.selected_transcripts.tsv`, `*.missing_from_transcriptome.tsv` | transcript selected per gene, genes without a transcript |
| `maps_blast_fixed/<pair>/repair_report.json` | records repaired or dropped by script 03b |
| `maps_mmseqs/<pair>/mmseqs_version.txt` | MMseqs2 version used |
| `maps_orthofinder_*/<pair>/filter_summary.json` | records kept / removed per direction, genes with a family |
| `maps_orthofinder_*/family_check.json` | OrthoFinder families of control genes (pax3b, pax7b, fast myosins...) |
| `maps_orthofinder_gar_rescued/rescued_genes.tsv` | genes added to a family by the rescue (map3b) |
| `data/samap/MappingD_mm_dr_hs_annot_<tag>.csv`, `MappingT_mm_dr_hs_annot_<tag>.csv` | SAMap cell-type mapping scores (tab-separated) |
| `data/samap/GenePair_mm_dr_hs_annot_<tag>.tsv` | gene pairs supporting each cell-type link (`GenePairFinder`, `align_thr=0.1`) |
| `data/samap/samap_mm_dr_hs_annot_<tag>.h5ad`, `sankey_<tag>.html` | joint SAMap object (cells × genes), Sankey plot |
| `data/samap/comparison_3maps/` | tables and figures of the comparison notebook |

Files larger than GitHub's 100 MB limit (H5AD files, SAMap objects, gene maps) are not versioned; they are deposited
separately (see *Data availability*).

---

## Contributions in this folder

| Path | Content | Author |
|---|---|---|
| `notebooks/compare_gene_mapping_methods.ipynb`, `notebooks/GENE_MAPPING_COMPARISON.md` | Preliminary comparison of the first mouse–zebrafish runs of map1, map2 and of the first OrthoFinder map (MappingT matrices); superseded by `SAMap_3species_compare_gene_maps.ipynb` | Nada Orsulics |
| `notebooks/Orthofinder_SAMap.ipynb` | First version: OrthoFinder-based map for mouse–zebrafish (ortholog pairs with constant scores, subsampled datasets). Rewritten for the family-constraint maps map3 and map3b used in the report; the first version is in the git history | Marion; Sabrina Jagot |
| `liver_human_mouse/` | Human–mouse liver: HLiCA × re-processed Guilliams *et al.* 2022 mouse atlas, MMseqs2 map, SAMap | George Gavriilidis |

---

## Data availability

*To be completed: Zenodo DOI for the SAMap-ready H5AD files, the annotated mouse dataset and the gene maps.*

---

## References

* Tarashansky A.J. *et al.* Mapping single-cell atlases throughout Metazoa unravels cell type evolution. *eLife* 10 (2021). doi:10.7554/eLife.66747
* Steinegger M. & Söding J. MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. *Nat Biotechnol* 35 (2017). doi:10.1038/nbt.3988
* Emms D.M. & Kelly S. OrthoFinder: phylogenetic orthology inference for comparative genomics. *Genome Biol* 20 (2019). doi:10.1186/s13059-019-1832-y
* Buchfink B., Reuter K. & Drost H.-G. Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nat Methods* 18 (2021). doi:10.1038/s41592-021-01101-x
* Braasch I. *et al.* The spotted gar genome illuminates vertebrate evolution and facilitates human-teleost comparisons. *Nat Genet* 48 (2016). doi:10.1038/ng.3526
* Zhang B. *et al.* A human embryonic limb cell atlas resolved in space and time. *Nature* 635 (2024). doi:10.1038/s41586-023-06806-x
* Qiu C. *et al.* A single-cell time-lapse of mouse prenatal development from gastrula to birth. *Nature* 626 (2024). doi:10.1038/s41586-024-07069-w
* Saunders L.M. *et al.* Embryo-scale reverse genetics at single-cell resolution. *Nature* 623 (2023). doi:10.1038/s41586-023-06720-2
