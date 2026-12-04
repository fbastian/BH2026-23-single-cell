#!/usr/bin/env python3
"""Find where genes are lost between the SAMap gene table and the OrthoFinder families of script 04.

For each gene in GENES (SAMap names) it reports:
  1. its Ensembl gene ID in the gene table of script 02;
  2. whether this ID is in the proteome given to OrthoFinder (and the protein length);
  3. every OrthoFinder result file (.tsv/.txt) that contains the ID, with the group ID on that line;
  4. for the root family file used by script 04: the family and how many genes of each species it holds.

Run from WP2/ (standard library only, any environment):
    python scripts/04c_check_family_assignment.py --variant gar
"""
import argparse
import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]  # the WP2 folder (this script is in WP2/scripts/)
WORK = {"3species": ROOT / "refs" / "orthofinder", "gar": ROOT / "refs" / "orthofinder_gar"}
TABLES = {"hs": "hu", "mm": "mm", "dr": "zf"}

# Genes lost in map3, plus controls that do have families (same gene families, other paralogues).
GENES = {
    "dr": ["myhz2", "myhz1.1", "myhz1.2", "myhz1.3", "myhc4", "pax3b", "pax7b", "myh11b", "myh14",
           "myha", "myhb", "pax7a", "pax3a", "myh11a"],
    "hs": ["MYH1", "MYH3", "PAX7"],
    "mm": ["Myh1", "Myh3", "Pax7"],
}
MAX_FILE_MB = 300


def gene_ids(sid):
    table = ROOT / "refs" / "mappings" / f"{TABLES[sid]}.gene_names.tsv"
    found = {}
    with table.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name = row["samap_gene"]
            for symbol in GENES[sid]:
                if name == symbol or name.startswith(symbol + "__"):
                    found[name] = re.sub(r"\.\d+$", "", row["ensembl_gene_id"])
    return found


def proteome_lengths(path, wanted):
    lengths, current = {}, None
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                current = line[1:].strip().split()[0]
                current = current if current in wanted else None
                if current:
                    lengths[current] = 0
            elif current:
                lengths[current] += len(line.strip())
    return lengths


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--variant", choices=sorted(WORK), default="gar")
    work = WORK[parser.parse_args().variant]
    results = sorted((work / "results").glob("Results_*"))
    if not results:
        raise SystemExit(f"No OrthoFinder results in {work / 'results'}")
    run = results[-1]
    print(f"OrthoFinder run: {run}\n")

    ids = {sid: gene_ids(sid) for sid in GENES}
    wanted = {gene for found in ids.values() for gene in found.values()}

    lengths = {}
    for sid in GENES:
        lengths.update(proteome_lengths(work / "proteomes" / f"{sid}.fa", wanted))

    hits = {gene: [] for gene in wanted}
    files = [p for p in run.rglob("*") if p.is_file() and p.suffix in (".tsv", ".txt", ".csv")
             and "Gene_Trees" not in p.parts and p.stat().st_size < MAX_FILE_MB * 2**20]
    for path in files:
        with path.open(errors="replace") as handle:
            for line in handle:
                for gene in wanted:
                    if gene in line:
                        hits[gene].append(f"{path.relative_to(run)}  [{line.split(chr(9))[0][:40]}]")

    family_file = run / "Orthogroups" / "Orthogroups.tsv"
    families, sizes = {}, {}
    if family_file.exists():
        with family_file.open() as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            key = next(k for k in ("HOG", "Orthogroup") if k in reader.fieldnames)
            species = [c for c in reader.fieldnames if c not in (key, "OG", "Gene Tree Parent Clade")]
            for row in reader:
                members = {c: [g.strip() for g in (row[c] or "").split(",") if g.strip()] for c in species}
                for genes in members.values():
                    for gene in genes:
                        if gene in wanted:
                            families[gene] = row[key]
                            sizes[row[key]] = {c: len(g) for c, g in members.items()}

    for sid, found in ids.items():
        for name, gene in sorted(found.items()):
            family = families.get(gene)
            print(f"== {sid} {name} ({gene})")
            print(f"   protein given to OrthoFinder: {'yes, ' + str(lengths[gene]) + ' aa' if gene in lengths else 'NO'}")
            print(f"   family in Orthogroups.tsv: {family} {sizes.get(family, '')}")
            unique = list(dict.fromkeys(hits[gene]))
            print(f"   found in {len(unique)} result line(s):")
            for item in unique[:8]:
                print(f"     {item}")
        missing = sorted(set(GENES[sid]) - {n.split('__')[0] for n in found})
        if missing:
            print(f"-- {sid}: not in the gene table: {missing}")
    print("\nFiles searched:", len(files))


if __name__ == "__main__":
    main()
