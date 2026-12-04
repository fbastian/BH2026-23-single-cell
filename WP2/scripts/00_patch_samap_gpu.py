#!/usr/bin/env python3
"""Apply three GPU fixes to sc-samap 3.0.1 (needed only for backend="cuda").

With the CUDA backend, sc-samap 3.0.1 passes GPU (CuPy) arrays to code that expects host (NumPy/SciPy)
arrays in three places:
  core/projection.py   tanh scaling of the gene graph is done on the host, then uploaded;
  core/knn.py          the faiss Python API needs NumPy arrays, not CuPy arrays;
  core/coarsening.py   the rest of _mapper works on host SciPy matrices.

The installed package files are edited in place (a .orig backup is kept). Safe to run several times.
Run once per conda environment, before importing samap (or restart the Jupyter kernel afterwards):
    python scripts/00_patch_samap_gpu.py
Same code as the patch cell of notebooks/SAMap_v3.0_Dre_Hsa_Mmu_annot2.ipynb.
"""
import importlib.util
import pathlib
import shutil

core = pathlib.Path(importlib.util.find_spec("samap").submodule_search_locations[0]) / "core"
PATCHES = {
    "projection.py": (
        """    gnnm_corr = bk.to_device(gnnm.copy())
    gnnm_corr.data[:] = _tanh_scale(bk.to_host(gnnm_corr.data))  # tanh is cheap; stay on host np
""",
        """    gnnm_corr = bk.to_host(gnnm).copy()  # GPU fix: tanh-scale on host, then upload
    gnnm_corr.data[:] = _tanh_scale(gnnm_corr.data)
""",
    ),
    "knn.py": (
        """    index.add(db_dev)

    sims, idx = index.search(q_dev, k)
""",
        """    index.add(bk.to_host(db_dev))  # GPU fix: faiss Python API needs numpy, not cupy

    sims, idx = index.search(bk.to_host(q_dev), k)
""",
    ),
    "coarsening.py": (
        """        wPCA=mdata["wPCA"] if scale_edges_by_corr else None,
        bk=bk,
    )

    del nnms_in
""",
        """        wPCA=mdata["wPCA"] if scale_edges_by_corr else None,
        bk=bk,
    )
    if bk is not None:
        Dk = bk.to_host(Dk)  # GPU fix: the rest of _mapper works on host scipy matrices

    del nnms_in
""",
    ),
}

for name, (old, new) in PATCHES.items():
    path = core / name
    source = path.read_text()
    if new in source:
        print(f"{name}: already patched")
        continue
    assert source.count(old) == 1, f"{name}: code differs from sc-samap 3.0.1, not patched"
    backup = path.with_name(name + ".orig")
    if not backup.exists():
        shutil.copy(path, backup)
    path.write_text(source.replace(old, new))
    print(f"{name}: patched (backup {backup.name})")
