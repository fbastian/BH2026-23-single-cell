# Scripts – references, gene maps and SAMap runs

Run every script from the `WP2/` folder. The scripts find the project folder themselves (`ROOT` = the folder that
contains `scripts/`); only `RAW_H5AD_DIR` in script 02 must be set. Numbering gives the execution order. The BLAST
maps of map1 are produced between scripts 02 and 03b by SAMap's own `map_genes.sh` (commands in the main README and
in notebook 1).

| Script | Purpose | Inputs | Outputs |
|---|---|---|---|
| `00_patch_samap_gpu.py` | Three fixes to sc-samap 3.0.1 for the CUDA backend (once per environment) | installed `samap` package | patched package files (+ `.orig` backups) |
| `01_download_transcriptomes.sh` | Download cDNA references matching each dataset's annotation; check gzip integrity | – (internet) | `refs/raw/*.fa.gz` |
| `02_build_samap_fastas.py` | One sequence per gene (longest cDNA transcript), FASTA IDs = SAMap gene names | original H5AD files, `refs/raw/` | `refs/samap/*.samap.fa`, `refs/mappings/*.tsv` |
| `03b_repair_blast_map_ids.py` | **map1** – repair gene identifiers in the `map_genes.sh` output | `maps/`, `refs/samap/` | `maps_blast_fixed/` |
| `03_build_mmseqs_maps.py` | **map2** – bidirectional MMseqs2 translated search, every species pair | `refs/samap/` | `maps_mmseqs/` |
| `04_build_orthofinder_maps.py` | **map3 / map3b** – keep map1 records only when both genes share an OrthoFinder root family | `maps_blast_fixed/`, `refs/mappings/`, proteomes (downloaded) | `maps_orthofinder*/`, `refs/orthofinder*/` |
| `04c_check_family_assignment.py` | Diagnostic: where a gene is kept or lost between the gene table and the OrthoFinder families | `refs/mappings/`, `refs/orthofinder*/` | printed report |
| `05_run_samap_3species.py` | SAMap with default parameters on the three species, for any map folder | `data/processed_h5ad/`, a `maps*/` folder | `data/samap/*_<tag>.*`, `run_summary_<tag>.json` |

Species pairs are always `hsmm`, `hsdr` and `mmdr` (human `hs`, mouse `mm`, zebrafish `dr`).

## 00_patch_samap_gpu.py

* With `backend="cuda"`, sc-samap 3.0.1 passes GPU arrays to host code in `core/projection.py`, `core/knn.py`
  (faiss) and `core/coarsening.py`. The script edits these three files of the installed package.
* Checks that the code is the 3.0.1 code before editing; safe to run several times. Not needed on CPU.
* Same code as the patch cell of notebook 1.

## 01_download_transcriptomes.sh

* Human: GENCODE v32 transcripts (the annotation of the 10x reference GRCh38-2020-A used for the human count matrix)
  · Mouse: GENCODE vM12 transcripts · Zebrafish: Ensembl 116 GRCz11 cDNA.
* Skips files that already exist; always re-checks gzip integrity.

## 02_build_samap_fastas.py

* Reads only `.var` of each H5AD (backed mode).
* Gene IDs: human `var["Accession"]` (symbols in `var_names`); mouse and zebrafish `var_names` (Ensembl), symbols
  from `var["gene_short_name"]`.
* Ambiguous symbols become `Symbol__EnsemblGeneID`; the script stops if names are not unique or contain whitespace.
* GENCODE headers (human, mouse) and Ensembl headers (zebrafish) are parsed separately; PAR_Y copies are ignored.
* Representative transcript: longest cDNA; ties broken by transcript ID (deterministic).
* FASTA header: `>samap_gene gene_id=… transcript_id=… length=…` (first token = SAMap name).
* Writes, per species (`hu`, `mm`, `zf`): `gene_names.tsv`, `selected_transcripts.tsv`,
  `missing_from_transcriptome.tsv`; prints coverage.

## 03b_repair_blast_map_ids.py

* `map_genes.sh` builds BLAST databases without `-parse_seqids`; with the headers of script 02, BLAST can report a
  subject as `gene_id=ENS…` instead of the SAMap name, and SAMap cannot match it with the H5AD genes.
* Replaces `gene_id=ENS…` (or a bare Ensembl gene ID) by the SAMap name read from the same FASTA headers; drops rows
  that cannot be resolved. Scores and E-values are unchanged.
* `maps/` is not modified; the repaired copy and a `repair_report.json` per pair go to `maps_blast_fixed/`.
* Standard library only.

## 03_build_mmseqs_maps.py

* `mmseqs search --search-type 2` (translated nucleotide vs nucleotide), both directions for every pair.
* Parameters: E-value ≤ 1e-6, sensitivity `-s 7.5`, minimum ORF length 30 aa, `--max-seqs 10000`,
  translation table 1.
* Full FASTA headers are exported and their first token kept, so that names such as `ucp3` are not truncated by
  MMseqs2 accession parsing.
* Collapses ORF/frame hits to the best alignment per directed gene pair (highest bit score, then lowest E-value);
  several targets per query are kept – SAMap handles reciprocity.
* Working files go to `tmp/` and are kept on failure.

## 04_build_orthofinder_maps.py

| Option | OrthoFinder species | Species tree | Maps folder |
|---|---|---|---|
| (default) `--variant 3species` | human, mouse, zebrafish | `((hs,mm),dr);` | `maps_orthofinder/` (map3) |
| `--variant gar` | + spotted gar (Ensembl 116, LepOcu1) | `((hs,mm),(dr,lo));` | `maps_orthofinder_gar/` |
| `--variant gar --rescue` | same OrthoFinder run (not rerun) | – | `maps_orthofinder_gar_rescued/` (map3b) |

* Downloads the proteomes (human GENCODE v32, mouse GENCODE vM12, zebrafish and gar Ensembl 116) and keeps the
  longest protein per gene.
* Runs OrthoFinder with `-M msa -S diamond_ultra_sens` and the species tree above, or reuses a finished run of the
  same variant. Gar genes are used only to infer families: the maps contain human, mouse and zebrafish genes only.
* Uses the root partition: `Phylogenetic_Hierarchical_Orthogroups/N0.tsv`, or `Orthogroups/Orthogroups.tsv` for
  OrthoFinder ≥ 3.1.4.
* Filters `maps_blast_fixed/`: a record is kept only when both genes are in the same root family; identifiers, scores
  and E-values are unchanged. Genes without a protein or a family are dropped and counted in `filter_summary.json`.
* `--rescue`: a gene left out of every orthogroup joins the family of its best DIAMOND hit (from OrthoFinder's own
  working directory) if that hit scores at least `RESCUE_MIN_RATIO` (0.5) of the gene's self-hit; every rescued gene
  is listed in `rescued_genes.tsv`.
* `family_check.json`: families of control genes (`CHECK_GENES`: pax3b, pax7b, myhz1.x, myhz2, myhc4, myh11b, myh14).
* If the OrthoFinder version cannot be detected, write it in `refs/orthofinder*/orthofinder_version.txt`
  (e.g. `OrthoFinder version 3.2`).
* Run in its own environment: `conda run -n orthofinder python scripts/04_build_orthofinder_maps.py [options]`.
  Standard library only.

## 04c_check_family_assignment.py

* For each gene in `GENES` (myogenesis genes lost in map3, with controls): Ensembl ID in the gene table, presence and
  length in the proteome given to OrthoFinder, every OrthoFinder result file that contains it, and the size of its
  root family per species.
* `python scripts/04c_check_family_assignment.py --variant gar` (or `--variant 3species`).

## 05_run_samap_3species.py

* Same steps as the SAMap section of notebook 1, outside Jupyter (long GPU runs are more robust from a terminal):
  checks that every gene of the maps exists in the H5AD files, runs `SAMAP(...)` and `sm.run()` with default
  parameters, writes the mapping tables, the gene pairs (`GenePairFinder.find_all(align_thr=0.1)`) and the joint
  H5AD, and records timings, peak RAM and the maps folder used in `run_summary_<tag>.json`.
* Options: `--maps <folder>` (required), `--tag <suffix>` (required), `--backend cuda|cpu` (default `cuda`),
  `--save-object` (also pickle the SAMAP object, several GB).
* `nohup python -u scripts/05_run_samap_3species.py --maps maps_mmseqs --tag 3spec_map2 > logs/samap_3spec_map2.log 2>&1 &`

## figures/ – figures of the WP2 report

| Script | Figure | Inputs |
|---|---|---|
| `make_wp2_design_figure.py` | study design (datasets, gene maps, SAMap, evaluation, side studies) | none (schematic) |
| `make_wp2_dataset_figure.py` | the three muscle datasets: UMAPs by cell type and by time, composition, marker dot plot | `data/processed_h5ad/` (SAMap input files) |
| `make_wp2_figures.py` | Figure 1 gene-map benchmark, Figure 2 OrthoFinder case study, Figure 3 number of iterations | `data/samap/comparison_3maps/`, optionally `data/samap/` and OrthoFinder `Statistics_PerSpecies.tsv` |

Run from `WP2/` with `--out paper/` (see each script's docstring). `make_wp2_figures.py` lists the values that are not
stored in these files (iteration runs) with their source.

## Parameters to adapt

| Script | Variable | Default |
|---|---|---|
| 02 | `RAW_H5AD_DIR` | `path/to/raw_h5ad` |
| 03 | `THREADS`, `EVALUE`, `SENSITIVITY`, `MAX_SEQS` | 24, 1e-6, 7.5, 10000 |
| 04 | `THREADS`, `ANALYSIS_THREADS`, `RESCUE_MIN_RATIO` | 24, 4, 0.5 |

Scripts 03, 03b and 04 skip a species pair whose output folder already exists: delete or rename it to rebuild.
Script 04 stops if an existing pair folder has no `filter_summary.json` (a folder it did not write).
