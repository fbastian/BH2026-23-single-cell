#!/usr/bin/env python3
"""Check the BLAST maps of SAMap's map_genes.sh and repair gene identifiers.

map_genes.sh builds BLAST databases without -parse_seqids. With FASTA headers such as
    >Ptprf gene_id=ENSMUSG00000033295 transcript_id=... length=...
BLAST can report the subject as 'gene_id=ENSMUSG...' instead of the SAMap gene name.
SAMap then cannot match these genes with the AnnData var_names.

For every pair folder of BASE_MAPS (hsmm, hsdr, mmdr) and both directions, this script:
- keeps identifiers that are already SAMap gene names (first token of the FASTA headers);
- replaces 'gene_id=ENS...' (or a bare Ensembl gene ID) by the SAMap name of that gene,
  read from the same FASTA headers written by script 02 (one sequence per gene);
- drops rows whose identifiers cannot be resolved, and counts them.

Original maps are not modified: repaired maps are written to OUT_ROOT with a report.
Run in any Python 3 environment (standard library only):
    python scripts/03b_repair_blast_map_ids.py
"""

from pathlib import Path
import csv
import json
import re
import shutil

ROOT = Path(__file__).resolve().parents[1]  # the WP2 folder (this script is in WP2/scripts/)
BASE_MAPS = ROOT / "maps"               # BLAST maps from map_genes.sh
OUT_ROOT = ROOT / "maps_blast_fixed"    # repaired copy, used by SAMap and by script 04
FASTAS = {
    "hs": ROOT / "refs/samap/human.GRCh38.GENCODEv32.samap.fa",
    "mm": ROOT / "refs/samap/mouse.GRCm38.GENCODEvM12.samap.fa",
    "dr": ROOT / "refs/samap/zebrafish.GRCz11.Ensembl116.samap.fa",
}
ENSEMBL_ID = re.compile(r"^(?:gene_id=)?(ENS[A-Z]*G\d+)(?:\.\d+)?$")


def read_fasta_names(path):
    """SAMap names (first header token) and Ensembl gene ID -> SAMap name, from script 02 headers."""
    names, by_gene = set(), {}
    with path.open() as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            tokens = line[1:].split()
            name = tokens[0]
            names.add(name)
            for token in tokens[1:]:
                if token.startswith("gene_id="):
                    gene = re.sub(r"\.\d+$", "", token.split("=", 1)[1])
                    if gene in by_gene and by_gene[gene] != name:
                        raise ValueError(f"{path}: gene {gene} has two names ({by_gene[gene]}, {name})")
                    by_gene[gene] = name
    if not names:
        raise ValueError(f"No FASTA headers in {path}")
    return names, by_gene


def resolve(value, names, by_gene):
    """Return (SAMap name or None, status)."""
    if value in names:
        return value, "ok"
    match = ENSEMBL_ID.match(value)
    if match and match.group(1) in by_gene:
        return by_gene[match.group(1)], "repaired"
    return None, "unresolved"


def repair_file(source, target, query_ref, subject_ref):
    counts = {"rows": 0, "kept_rows": 0, "dropped_rows": 0,
              "query_repaired": 0, "subject_repaired": 0,
              "query_unresolved": 0, "subject_unresolved": 0}
    examples = {"query_unresolved": [], "subject_unresolved": [], "subject_repaired": [], "query_repaired": []}
    with source.open() as inp, target.open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        for row in csv.reader(inp, delimiter="\t"):
            if not row:
                continue
            if len(row) != 12:
                raise ValueError(f"Expected 12 BLAST columns in {source}: {row[:3]}")
            counts["rows"] += 1
            ok = True
            for column, (names, by_gene), label in ((0, query_ref, "query"), (1, subject_ref, "subject")):
                name, status = resolve(row[column], names, by_gene)
                if status == "repaired":
                    counts[f"{label}_repaired"] += 1
                    if len(examples[f"{label}_repaired"]) < 5:
                        examples[f"{label}_repaired"].append(f"{row[column]} -> {name}")
                    row[column] = name
                elif status == "unresolved":
                    counts[f"{label}_unresolved"] += 1
                    if len(examples[f"{label}_unresolved"]) < 5:
                        examples[f"{label}_unresolved"].append(row[column])
                    ok = False
            if ok:
                writer.writerow(row)
                counts["kept_rows"] += 1
            else:
                counts["dropped_rows"] += 1
    return counts, examples


def main():
    reference = {sid: read_fasta_names(path) for sid, path in FASTAS.items()}
    report = {}
    for pair_dir in sorted(p for p in BASE_MAPS.iterdir() if p.is_dir()):
        files = sorted(pair_dir.glob("*_to_*.txt"))
        if not files:
            continue
        out_dir = OUT_ROOT / pair_dir.name
        if out_dir.exists():
            print(f"{out_dir} already exists, skipped (delete it to rebuild)")
            continue
        stage = OUT_ROOT / (pair_dir.name + ".partial")
        if stage.exists():
            shutil.rmtree(stage)
        stage.mkdir(parents=True)
        for path in files:
            query, subject = path.stem.split("_to_")
            counts, examples = repair_file(path, stage / path.name, reference[query], reference[subject])
            report[f"{pair_dir.name}/{path.name}"] = {"counts": counts, "examples": examples}
            print(f"{pair_dir.name}/{path.name}: {counts['rows']:,} rows | "
                  f"repaired query {counts['query_repaired']:,}, subject {counts['subject_repaired']:,} | "
                  f"dropped {counts['dropped_rows']:,}", flush=True)
            for key, values in examples.items():
                if values:
                    print(f"    {key}: {values}")
        stage.rename(out_dir)
        (out_dir / "repair_report.json").write_text(json.dumps(
            {k: v for k, v in report.items() if k.startswith(pair_dir.name + "/")}, indent=2) + "\n")
    print(f"Finished. Repaired BLAST maps (SAMap f_maps): {OUT_ROOT}/")


if __name__ == "__main__":
    main()
