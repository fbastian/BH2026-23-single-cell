#!/usr/bin/env python
"""Run SAMap with default parameters on mouse, zebrafish and human (WP2 3-species runs).

Same steps as the SAMap section of notebooks/SAMap_v3.0_Dre_Hsa_Mmu_annot2.ipynb, run outside Jupyter
so that a long run does not depend on VS Code. Plots (Sankey, UMAP) are made afterwards
in the notebook from the saved files.

GPU backend: apply the sc-samap 3.0.1 fixes once per environment first (scripts/00_patch_samap_gpu.py).

Usage (from WP2/, in the SAMapv3 environment):
    nohup python -u scripts/05_run_samap_3species.py --maps maps_blast_fixed --tag 3spec_map1 \
        > logs/samap_3spec_map1.log 2>&1 &

    --maps maps_mmseqs      --tag 3spec_map2
    --maps maps_orthofinder --tag 3spec_map3
    --maps maps_orthofinder_gar_rescued --tag 3spec_map3b
"""
import argparse
import json
import resource
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

from samap import SAMAP
from samap.analysis import GenePairFinder, get_mapping_scores
from samap.core._backend import Backend
from samap.utils import save_samap

# ---- Paths -------------------------------------------------------------------------------
PROJECT_DIR = Path(__file__).resolve().parents[1]  # the WP2 folder (this script is in WP2/scripts/)
PROCESSED_DIR = PROJECT_DIR / "data" / "processed_h5ad"
SAMAP_OUTPUT_DIR = PROJECT_DIR / "data" / "samap"

FILENAMES = {
    "mm": PROCESSED_DIR / "mouse_annot_SKM_samap_ready.h5ad",
    "dr": PROCESSED_DIR / "zebrafish_SKM_samap_ready.h5ad",
    "hs": PROCESSED_DIR / "human_SKM_samap_ready.h5ad",
}
KEYS = {"mm": "cell_type", "dr": "cell_type", "hs": "celltype"}
ALIGN_THR = 0.1


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def peak_rss_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024**2  # KB -> GB on Linux


def check_maps(maps_dir):
    """Every gene name in the maps must exist in the H5AD files (stops otherwise)."""
    names = {}
    for sid, path in FILENAMES.items():
        a = sc.read_h5ad(path, backed="r")
        names[sid] = set(a.var_names)
        a.file.close()
    problems = []
    for f in sorted(maps_dir.glob("*/*_to_*.txt")):
        q, s = f.stem.split("_to_")
        m = pd.read_csv(f, sep="\t", header=None, usecols=[0, 1])
        fq = m[0].drop_duplicates().isin(names[q]).mean()
        fs = m[1].drop_duplicates().isin(names[s]).mean()
        log(f"{f.parent.name}/{f.name}: {q} {fq:.2%} | {s} {fs:.2%}")
        if fq < 1 or fs < 1:
            problems.append(f.name)
    if problems:
        raise SystemExit(f"Gene names missing from the H5AD files in: {problems}")


def prepare_for_saving(sm):
    """Drop GPU-only state so the SAMAP object can be pickled and reloaded on any machine."""
    cpu = Backend("cpu")
    smap = getattr(sm, "smap", None)
    holders = [sm, smap, getattr(sm, "samap", None), *getattr(sm, "sams", {}).values()]
    if smap is not None:
        smap._proj_cache = None
        holders += [getattr(smap, "samap", None), getattr(smap, "final_sam", None),
                    *getattr(smap, "sams", {}).values()]
    for obj in holders:
        if obj is not None and isinstance(getattr(obj, "_bk", None), Backend):
            obj._bk = cpu


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--maps", required=True, help="maps folder in PROJECT_DIR, e.g. maps_blast_fixed")
    p.add_argument("--tag", required=True, help="output suffix, e.g. 3spec_map1")
    p.add_argument("--backend", default="cuda", help="cuda or cpu (same for all compared runs)")
    p.add_argument("--save-object", action="store_true", help="also pickle the SAMAP object (large)")
    args = p.parse_args()

    maps_dir = PROJECT_DIR / args.maps
    out = SAMAP_OUTPUT_DIR
    out.mkdir(parents=True, exist_ok=True)
    tag = args.tag
    timings = {}

    log(f"maps={maps_dir} | tag={tag} | backend={args.backend}")
    check_maps(maps_dir)

    t = time.perf_counter()
    sm = SAMAP({k: str(v) for k, v in FILENAMES.items()}, f_maps=str(maps_dir) + "/",
               backend=args.backend)
    timings["init_min"] = (time.perf_counter() - t) / 60
    log(f"SAMAP init done ({timings['init_min']:.1f} min, peak RAM {peak_rss_gb():.0f} GB)")

    t = time.perf_counter()
    sm.run()  # default parameters = baseline
    timings["run_min"] = (time.perf_counter() - t) / 60
    log(f"sm.run() done ({timings['run_min']:.1f} min, peak RAM {peak_rss_gb():.0f} GB)")

    D, MappingTable = get_mapping_scores(sm, KEYS, n_top=0)
    pd.DataFrame(D).to_csv(out / f"MappingD_mm_dr_hs_annot_{tag}.csv", sep="\t", index=False)
    pd.DataFrame(MappingTable).to_csv(out / f"MappingT_mm_dr_hs_annot_{tag}.csv", sep="\t", index=False)
    log("Mapping tables saved")

    # 64-bit sparse indices before GenePairFinder (same as notebook 1)
    for sam in sm.sams.values():
        X = sam.adata.X
        if sparse.issparse(X):
            X = X.tocsr(copy=False)
            X.indices = X.indices.astype(np.int64, copy=False)
            X.indptr = X.indptr.astype(np.int64, copy=False)
            sam.adata.X = X

    t = time.perf_counter()
    gene_pairs = GenePairFinder(sm, keys=KEYS).find_all(align_thr=ALIGN_THR)
    pd.DataFrame(gene_pairs).to_csv(out / f"GenePair_mm_dr_hs_annot_{tag}.tsv", sep="\t", index=False)
    timings["gene_pairs_min"] = (time.perf_counter() - t) / 60
    log(f"Gene pairs saved ({timings['gene_pairs_min']:.1f} min)")

    sm.samap.adata.write(out / f"samap_mm_dr_hs_annot_{tag}.h5ad")
    log("Combined H5AD saved")

    if args.save_object:
        prepare_for_saving(sm)
        save_samap(sm, str(out / f"SamapObject_mm_dr_hs_annot_{tag}"))
        log("SAMAP object saved")

    summary = {"maps": args.maps, "tag": tag, "backend": args.backend,
               "run_parameters": "SAMAP.run() defaults", "align_thr": ALIGN_THR,
               "timings_min": timings, "peak_rss_gb": round(peak_rss_gb(), 1)}
    (out / f"run_summary_{tag}.json").write_text(json.dumps(summary, indent=2) + "\n")
    log(f"Done. Peak RAM {peak_rss_gb():.0f} GB")


if __name__ == "__main__":
    main()
