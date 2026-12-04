#!/usr/bin/env python3
"""Build map3: OrthoFinder FAMILY CONSTRAINT on the existing gene maps, for every species pair.

1. Download protein references matching the cDNA references of script 02
   (human GENCODE v32, mouse GENCODE vM12, zebrafish Ensembl 116), plus the proteomes of
   any helper species of the chosen variant.
2. Infer gene families with OrthoFinder from full proteomes (one longest protein per gene),
   or reuse a finished OrthoFinder run found in RESULTS.
3. For each species pair (hsmm, hsdr, mmdr), keep a record of the base map only when both
   genes belong to the same root hierarchical orthogroup (HOG, N0).

Rescue (--rescue): OrthoFinder leaves some genes out of every orthogroup even when DIAMOND
aligns them closely to genes that are in one (11 % of zebrafish genes, including pax3b, pax7b and
the fast myosins myhz1.x, myhz2, myhc4). With --rescue, each such gene of hs/mm/dr joins the
family of its best DIAMOND hit (from OrthoFinder's own WorkingDirectory) among genes that have a
family, if that hit scores at least RESCUE_MIN_RATIO of the gene's self-hit. Every rescued gene is
listed in rescued_genes.tsv. Maps go to <maps folder>_rescued/; OrthoFinder is not rerun.

Variants (--variant):
    3species  human, mouse, zebrafish only -> maps_orthofinder/      (map3, default)
    gar       + spotted gar (Lepisosteus oculatus, Ensembl 116) -> maps_orthofinder_gar/ (map3_gar)

Why the gar: with three species only, zebrafish is the only fish, so teleost-specific
paralogues (pax3b, pax7b, the fast myosin cluster myhz/myhc4, ...) can be placed outside the
root family of their mammalian orthologues and lose every cross-species link. The spotted gar
diverged from teleosts before the teleost genome duplication: it breaks the long zebrafish
branch and gives each teleost paralogue pair a single pre-duplication orthologue. The species
tree is ((hs,mm),(dr,lo)); its root is the same ancestor as in the 3-species run (bony
vertebrates), so N0 families are defined at the same level. Gar genes are used only to infer
families; the maps contain human, mouse and zebrafish genes only.

This is a family-constrained map, not an ortholog-only map: root HOGs also contain
paralogues and teleost ohnologues. SAMap gene names, selected transcripts, identifiers,
scores and E-values of the base map are kept unchanged. Genes without a protein or a
family assignment are excluded; every removal is counted in filter_summary.json.

Run OrthoFinder in its OWN conda environment (do not install it into SAMapv3):
    conda create -n orthofinder -c conda-forge -c bioconda --strict-channel-priority orthofinder
    conda run -n orthofinder python scripts/04_build_orthofinder_maps.py                  # map3
    conda run -n orthofinder python scripts/04_build_orthofinder_maps.py --variant gar    # map3_gar
    conda run -n orthofinder python scripts/04_build_orthofinder_maps.py --variant gar --rescue   # map3_gar_rescued
This script only uses the Python standard library.

Docs: https://orthofinder.github.io/OrthoFinder/tutorials/guide-to-results/
"""

from itertools import combinations
from pathlib import Path
import csv
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.request


# Same ROOT as the notebooks and scripts 02/03.
ROOT = Path(__file__).resolve().parents[1]  # the WP2 folder (this script is in WP2/scripts/)
# Base map filtered by the family constraint: BLAST (map1), as in the WP2 design, after the
# identifier repair of script 03b (maps_blast_fixed). Use ROOT / "maps" only if 03b reports no repair.
BASE_MAPS = ROOT / "maps_blast_fixed"
THREADS = 24
ANALYSIS_THREADS = 4

# SAMap species IDs. Order sets the pair folder names: hsmm, hsdr, mmdr (as for BLAST and MMseqs2).
SPECIES = ["hs", "mm", "dr"]
# Gene-name tables written by script 02 (it uses 'hu' for human and 'zf' for zebrafish).
GENE_TABLES = {
    "hs": ROOT / "refs/mappings/hu.gene_names.tsv",
    "mm": ROOT / "refs/mappings/mm.gene_names.tsv",
    "dr": ROOT / "refs/mappings/zf.gene_names.tsv",
}
# Full reference proteomes, matched to the cDNA releases of script 02
# (human GENCODE v32 = 10x GRCh38-2020-A, mouse GENCODE vM12, zebrafish Ensembl 116).
PROTEIN_URLS = {
    "hs": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/gencode.v32.pc_translations.fa.gz",
    "mm": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M12/gencode.vM12.pc_translations.fa.gz",
    "dr": "https://ftp.ensembl.org/pub/release-116/fasta/danio_rerio/pep/Danio_rerio.GRCz11.pep.all.fa.gz",
}
GENE_PATTERNS = {
    "hs": r"\b(ENSG\d+)(?:\.\d+)?\b",
    "mm": r"\b(ENSMUSG\d+)(?:\.\d+)?\b",
    "dr": r"\bgene:(ENSDARG\d+)(?:\.\d+)?\b",
    "lo": r"\bgene:(ENSLOCG\d+)(?:\.\d+)?\b",
}

# One OrthoFinder run per variant, in its own folders, so the runs never mix.
# "helpers": species used only to infer families (their genes never enter the maps).
VARIANTS = {
    "3species": {
        "work": ROOT / "refs" / "orthofinder",
        "out": ROOT / "maps_orthofinder",
        "helpers": {},
        "tree": "((hs,mm),dr);\n",
    },
    "gar": {
        "work": ROOT / "refs" / "orthofinder_gar",
        "out": ROOT / "maps_orthofinder_gar",
        "helpers": {
            # Spotted gar, assembly LepOcu1, same Ensembl release as zebrafish. If the download fails,
            # check the file name in https://ftp.ensembl.org/pub/release-116/fasta/lepisosteus_oculatus/pep/
            "lo": "https://ftp.ensembl.org/pub/release-116/fasta/lepisosteus_oculatus/pep/"
                  "Lepisosteus_oculatus.LepOcu1.pep.all.fa.gz",
        },
        "tree": "((hs,mm),(dr,lo));\n",
    },
}

# Zebrafish genes that lost every human/mouse partner in the 3-species run: their families are
# printed after OrthoFinder to check the effect of the gar. Names as in the SAMap gene table
# (a name also matches "<name>__ENSDARG..." when the symbol was made unique).
CHECK_GENES = ["pax3b", "pax7b", "myhz1.1", "myhz1.2", "myhz1.3", "myhz2", "myhc4", "myh11b", "myh14"]

# Rescue: minimum (best hit bit score) / (self-hit bit score) to join the family of the best hit.
RESCUE_MIN_RATIO = 0.5

# Set by configure() from the chosen variant.
WORK = PROTEOMES = RESULTS = OUT_ROOT = None
ALL_PROTEIN_URLS = {}
SPECIES_TREE = ""
RESCUE = False


def configure(variant, rescue=False):
    global WORK, PROTEOMES, RESULTS, OUT_ROOT, ALL_PROTEIN_URLS, SPECIES_TREE, RESCUE
    config = VARIANTS[variant]
    WORK = config["work"]
    PROTEOMES = WORK / "proteomes"
    RESULTS = WORK / "results"
    RESCUE = rescue
    OUT_ROOT = config["out"].with_name(config["out"].name + "_rescued") if rescue else config["out"]
    ALL_PROTEIN_URLS = {**PROTEIN_URLS, **config["helpers"]}
    SPECIES_TREE = config["tree"]


def read_gene_names(path):
    """Use the existing table; do not reconstruct or modify SAMap names."""
    names = {}
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"samap_gene", "ensembl_gene_id"}.issubset(reader.fieldnames or []):
            raise ValueError(f"Missing gene-name columns in {path}")
        for row in reader:
            name = row["samap_gene"]
            gene = re.sub(r"\.\d+$", "", row["ensembl_gene_id"])
            if not name or not gene or name in names:
                raise ValueError(f"Missing or repeated SAMap gene name in {path}: {name!r}")
            names[name] = gene
    if not names:
        raise ValueError(f"Empty gene-name table: {path}")
    return names


def fasta_records(path):
    header, sequence = None, []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(sequence)
                header, sequence = line[1:].strip(), []
            else:
                sequence.append(line.strip())
        if header is not None:
            yield header, "".join(sequence)


def prepare_proteome(sid, url):
    archive = WORK / "raw" / url.rsplit("/", 1)[1]
    archive.parent.mkdir(parents=True, exist_ok=True)
    if not archive.exists():
        print(f"Downloading {sid} proteins", flush=True)
        partial = archive.with_name(archive.name + ".part")
        try:
            with urllib.request.urlopen(url, timeout=60) as source, partial.open("wb") as target:
                shutil.copyfileobj(source, target)
        except OSError as error:
            raise RuntimeError(f"Download failed for {sid}: {url}\n{error}\n"
                               "Check the file name on the FTP site and edit the URL in VARIANTS/PROTEIN_URLS.")
        partial.replace(archive)

    best = {}
    for header, sequence in fasta_records(archive):
        match = re.search(GENE_PATTERNS[sid], header)
        if match is None:
            raise ValueError(f"Cannot extract {sid} gene ID from header: {header}")
        gene, protein = match.group(1), header.split()[0]
        sequence = sequence.upper().rstrip("*")
        if not sequence:
            continue
        previous = best.get(gene)
        if (previous is None or len(sequence) > len(previous[1]) or
                (len(sequence) == len(previous[1]) and protein < previous[0])):
            best[gene] = (protein, sequence)
    if not best:
        raise ValueError(f"No proteins read from {archive}")
    PROTEOMES.mkdir(parents=True, exist_ok=True)
    # The file name (hs.fa, mm.fa, dr.fa, lo.fa) becomes the species column name in OrthoFinder's output.
    with (PROTEOMES / f"{sid}.fa").open("w") as handle:
        for gene, (_, sequence) in sorted(best.items()):
            # Stable IDs avoid OrthoFinder sanitizing symbols such as 'zgc:...'.
            handle.write(f">{gene}\n{sequence}\n")
    with (WORK / f"{sid}.representative_proteins.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["ensembl_gene_id", "protein_id", "length"])
        writer.writerows((gene, protein, len(seq)) for gene, (protein, seq) in sorted(best.items()))
    print(f"{sid}: {len(best):,} genes in the full reference proteome", flush=True)


ANSI_CODES = re.compile(r"\x1b\[[0-9;?]*[A-Za-z]|\x1b\][^\x07\x1b]*(?:\x07|\x1b\\)")


def parse_version(text):
    """Version tuple from OrthoFinder output, e.g. 'OrthoFinder version 3.2' -> (3, 2, 0).

    OrthoFinder 3 colours its terminal output: remove the colour codes first.
    """
    match = re.search(r"(?i)orthofinder(?:\s+version)?\s+v?(\d+)\.(\d+)(?:\.(\d+))?",
                      ANSI_CODES.sub("", text))
    return tuple(int(x or 0) for x in match.groups()) if match else None


def detect_version(run_dir=None):
    """OrthoFinder version from, in order: the saved version file, text files of the results
    directory, the help text, and the conda package record of the environment running this script."""
    texts = []
    version_file = WORK / "orthofinder_version.txt"
    if version_file.exists():
        texts.append(version_file.read_text(errors="replace"))
    if run_dir is not None:
        texts += [path.read_text(errors="replace") for path in sorted(run_dir.glob("*.txt"))[:20]]
    for text in texts:
        version = parse_version(text)
        if version:
            return version
    if shutil.which("orthofinder"):
        environment = {**os.environ, "NO_COLOR": "1", "TERM": "dumb"}
        result = subprocess.run(["orthofinder", "-h"], capture_output=True, text=True, env=environment)
        version = parse_version((result.stdout or "") + (result.stderr or ""))
        if version:
            return version
    for record in Path(sys.prefix, "conda-meta").glob("orthofinder-*.json"):
        version = parse_version("OrthoFinder version " + json.loads(record.read_text()).get("version", ""))
        if version:
            return version
    return None


def orthofinder_version(run_dir=None):
    """Detect the OrthoFinder version and save it as plain text in orthofinder_version.txt."""
    version = detect_version(run_dir)
    if version:
        (WORK / "orthofinder_version.txt").write_text("OrthoFinder version " + ".".join(map(str, version)) + "\n")
    return version


def find_root_groups():
    # OrthoFinder 2.4 to 3.1.3: Phylogenetic_Hierarchical_Orthogroups/N0.tsv.
    # OrthoFinder >= 3.1.4: N0.tsv is removed and Orthogroups/Orthogroups.tsv holds the N0 orthogroups.
    for pattern in ("Phylogenetic_Hierarchical_Orthogroups/N0.tsv",
                    "Orthogroups/Orthogroups.tsv"):
        candidates = list(RESULTS.glob("**/" + pattern))
        if len(candidates) > 1:
            raise ValueError(f"Several root partitions found under {RESULTS}: {candidates}")
        if candidates:
            candidate = candidates[0]
            run_dir = candidate.parent.parent
            if candidate.name == "Orthogroups.tsv":
                version = orthofinder_version(run_dir)
                if version is None:
                    raise RuntimeError("Cannot find the OrthoFinder version; write e.g. 'OrthoFinder version 3.2' "
                                       f"in {WORK / 'orthofinder_version.txt'} and rerun")
                if version < (3, 1, 4):
                    raise RuntimeError(f"OrthoFinder {version} has no N0.tsv here and its Orthogroups.tsv "
                                       "is the MCL partition, not phylogenetic HOGs")
            # Do not accept an MCL-only or incomplete run as phylogenetic HOGs.
            if not (list(run_dir.glob("Species_Tree/SpeciesTree_rooted*.txt"))
                    or (run_dir / "Gene_Trees").is_dir() or (run_dir / "Resolved_Gene_Trees").is_dir()):
                raise RuntimeError(f"OrthoFinder phylogenetic analysis looks incomplete in {run_dir}")
            return candidate
    return None


def read_families(path):
    families = {sid: {} for sid in SPECIES}
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = reader.fieldnames or []
        key = next((name for name in ("HOG", "Orthogroup") if name in header), None)
        missing = [sid for sid in SPECIES if sid not in header]
        if key is None or missing:
            raise ValueError(f"Expected columns {SPECIES} and a HOG/Orthogroup column in {path}; "
                             f"missing {missing}. Header: {header}. The proteome file names "
                             f"(hs.fa, mm.fa, dr.fa) must match the SAMap species IDs.")
        for row in reader:
            for sid, members in families.items():
                for gene in filter(None, (item.strip() for item in (row[sid] or "").split(","))):
                    gene = re.sub(r"\.\d+$", "", gene)
                    if gene in members:
                        raise ValueError(f"Gene repeated across family rows: {gene}")
                    members[gene] = row[key]
    empty = [sid for sid, members in families.items() if not members]
    if empty:
        raise ValueError(f"No family memberships for: {empty}")
    return families


def base_pair_folder(a, b):
    for folder in (BASE_MAPS / f"{a}{b}", BASE_MAPS / f"{b}{a}"):
        if (folder / f"{a}_to_{b}.txt").is_file() and (folder / f"{b}_to_{a}.txt").is_file():
            return folder
    raise FileNotFoundError(f"No base map for {a}-{b} in {BASE_MAPS} ({a}{b}/ or {b}{a}/)")


def filter_map(source, target, query_names, target_names, query_groups, target_groups):
    counts = {"input_rows": 0, "kept_rows": 0, "unassigned_rows": 0, "different_family_rows": 0}
    with source.open() as inp, target.open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        for row in csv.reader(inp, delimiter="\t"):
            if len(row) != 12:
                raise ValueError(f"Expected 12 BLAST columns in {source}")
            query, hit = row[:2]
            if query not in query_names or hit not in target_names:
                raise ValueError(f"Map names do not match the gene tables of script 02: {query}, {hit}")
            first = query_groups.get(query_names[query])
            second = target_groups.get(target_names[hit])
            counts["input_rows"] += 1
            if first is None or second is None:
                counts["unassigned_rows"] += 1
            elif first != second:
                counts["different_family_rows"] += 1
            else:
                writer.writerow(row)  # Original identifiers, scores and E-values.
                counts["kept_rows"] += 1
    if not counts["kept_rows"]:
        raise ValueError(f"No retained rows in {source}; check the family partition and gene IDs")
    return counts


def all_memberships(path):
    """{gene ID: family} for every species column of the family file (helper species included)."""
    membership = {}
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        key = next(name for name in ("HOG", "Orthogroup") if name in reader.fieldnames)
        columns = [c for c in reader.fieldnames if c in ALL_PROTEIN_URLS]
        for row in reader:
            for column in columns:
                for gene in filter(None, (g.strip() for g in (row[column] or "").split(","))):
                    membership[re.sub(r"\.\d+$", "", gene)] = row[key]
    return membership


def rescue_unassigned(groups, families):
    """Add to `families` the hs/mm/dr genes left out by OrthoFinder, using its DIAMOND results."""
    work_dir = groups.parent.parent / "WorkingDirectory"
    species_index = {}
    for line in (work_dir / "SpeciesIDs.txt").read_text().splitlines():
        if ":" in line:
            index, filename = line.split(":", 1)
            species_index[index.strip()] = Path(filename.strip().lstrip("#").strip()).stem
    sequence_ids = {}
    with (work_dir / "SequenceIDs.txt").open() as handle:
        for line in handle:
            if ":" in line:
                internal, gene = line.split(":", 1)
                sequence_ids[internal.strip()] = re.sub(r"\.\d+$", "", gene.strip().split()[0])
    membership = all_memberships(groups)
    todo = {internal for internal, gene in sequence_ids.items()
            if species_index.get(internal.split("_")[0]) in SPECIES and gene not in membership}
    print(f"Rescue: {len(todo):,} hs/mm/dr genes without a family; reading OrthoFinder's DIAMOND results", flush=True)

    best, self_score = {}, {}
    indexes = [i for i, sid in species_index.items() if sid in SPECIES]
    for path in sorted(p for i in indexes for p in work_dir.glob(f"Blast{i}_*.txt.gz")):
        print(f"  {path.name}", flush=True)
        with gzip.open(path, "rt") as handle:
            for line in handle:
                query = line[:line.find("\t")]
                if query not in todo:
                    continue
                fields = line.rstrip("\n").split("\t")
                target, bits = fields[1], float(fields[11])
                if target == query:
                    self_score[query] = max(bits, self_score.get(query, 0.0))
                    continue
                family = membership.get(sequence_ids.get(target))
                if family is not None and bits > best.get(query, (0.0,))[0]:
                    best[query] = (bits, target, family)

    rows, counts = [], {sid: {"without_family": 0, "rescued": 0} for sid in SPECIES}
    for internal in sorted(todo):
        sid, gene = species_index[internal.split("_")[0]], sequence_ids[internal]
        counts[sid]["without_family"] += 1
        if internal not in best:
            continue
        bits, target, family = best[internal]
        ratio = bits / self_score[internal] if self_score.get(internal) else None
        accepted = ratio is not None and ratio >= RESCUE_MIN_RATIO
        rows.append([sid, gene, family, sequence_ids[target], species_index[target.split("_")[0]],
                     bits, self_score.get(internal, ""), f"{ratio:.3f}" if ratio is not None else "", accepted])
        if accepted:
            families[sid][gene] = family
            counts[sid]["rescued"] += 1
    with (OUT_ROOT / "rescued_genes.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["species", "gene", "family", "best_hit_gene", "best_hit_species", "best_hit_bits",
                         "self_bits", "ratio", "rescued"])
        writer.writerows(rows)
    for sid, c in counts.items():
        print(f"Rescue {sid}: {c['rescued']:,}/{c['without_family']:,} genes without a family joined the "
              f"family of their best DIAMOND hit (ratio >= {RESCUE_MIN_RATIO})", flush=True)
    return {"min_ratio": RESCUE_MIN_RATIO, "per_species": counts}


def check_families(path, names, families):
    """Print, for CHECK_GENES, the family and how many genes of each species it contains."""
    targets = {}
    for symbol in CHECK_GENES:
        for name, gene in names["dr"].items():
            if name == symbol or name.startswith(symbol + "__"):
                targets[name] = families["dr"].get(gene)
    wanted = {family for family in targets.values() if family}
    sizes = {}
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        key = next(name for name in ("HOG", "Orthogroup") if name in reader.fieldnames)
        columns = [c for c in reader.fieldnames if c in ALL_PROTEIN_URLS]
        for row in reader:
            if row[key] in wanted:
                sizes[row[key]] = {c: len([g for g in (row[c] or "").split(",") if g.strip()]) for c in columns}
    report = {}
    print("Check of zebrafish genes that had no human/mouse partner in the 3-species run"
          f"{' (after rescue)' if RESCUE else ''}:", flush=True)
    for name, family in sorted(targets.items()):
        if family is None:
            report[name] = None
            print(f"  {name}: no family", flush=True)
        else:
            report[name] = {"family": family, "genes_per_species": sizes.get(family, {})}
            counts = ", ".join(f"{c} {n}" for c, n in sizes.get(family, {}).items())
            print(f"  {name}: {family} ({counts})", flush=True)
    (OUT_ROOT / "family_check.json").write_text(json.dumps(report, indent=2) + "\n")


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--variant", choices=sorted(VARIANTS), default="3species",
                        help="3species (map3, default) or gar (map3_gar, with spotted gar as helper species)")
    parser.add_argument("--rescue", action="store_true",
                        help="add genes left out by OrthoFinder to the family of their best DIAMOND hit; "
                             "maps go to <maps folder>_rescued/ (needs a finished OrthoFinder run)")
    args = parser.parse_args()
    configure(args.variant, args.rescue)
    print(f"Variant: OrthoFinder species {list(ALL_PROTEIN_URLS)}; tree {SPECIES_TREE.strip()}; maps -> {OUT_ROOT}",
          flush=True)
    pairs = list(combinations(SPECIES, 2))  # [('hs', 'mm'), ('hs', 'dr'), ('mm', 'dr')]
    todo = []
    for a, b in pairs:
        done = [p for p in (OUT_ROOT / f"{a}{b}", OUT_ROOT / f"{b}{a}") if p.exists()]
        if done:
            if not (done[0] / "filter_summary.json").exists():
                # A folder not written by this script (e.g. another map saved under the same name) would be
                # used by SAMap in place of the family-constrained map: stop instead of skipping it silently.
                raise SystemExit(f"{done[0]} exists but has no filter_summary.json: it was not built by this "
                                 "script. Move or rename it, then rerun.")
            print(f"{a}-{b}: {done[0]} already exists, skipped (delete it to rebuild this pair)", flush=True)
        else:
            todo.append((a, b, base_pair_folder(a, b)))
    if not todo:
        print("All species pairs already have OrthoFinder-constrained maps; nothing to do.")
        return

    names = {sid: read_gene_names(GENE_TABLES[sid]) for sid in SPECIES}
    WORK.mkdir(parents=True, exist_ok=True)
    sources_file = WORK / "proteome_sources.json"
    groups = find_root_groups()
    if groups is not None:
        # Never reuse an OrthoFinder run built from other proteomes (e.g. an older human release).
        used = json.loads(sources_file.read_text()) if sources_file.exists() else None
        if used != ALL_PROTEIN_URLS:
            raise RuntimeError(f"The OrthoFinder run in {RESULTS} was not built from the proteomes in "
                               f"this variant (recorded: {used}). Delete {RESULTS} and {PROTEOMES}, then rerun.")
    if groups is None:
        if RESULTS.exists():
            raise RuntimeError(f"Incomplete results in {RESULTS}; resume OrthoFinder or choose a new RESULTS path")
        if shutil.which("orthofinder") is None:
            raise RuntimeError("orthofinder not found: run this script in the 'orthofinder' conda environment")
        for sid, url in ALL_PROTEIN_URLS.items():
            prepare_proteome(sid, url)
        sources_file.write_text(json.dumps(ALL_PROTEIN_URLS, indent=2) + "\n")
        tree = WORK / "species_tree.nwk"
        tree.write_text(SPECIES_TREE)
        print("OrthoFinder version:", orthofinder_version(), flush=True)
        subprocess.run(["orthofinder", "-f", str(PROTEOMES), "-o", str(RESULTS),
                        "-M", "msa", "-S", "diamond_ultra_sens", "-s", str(tree),
                        "-t", str(THREADS), "-a", str(ANALYSIS_THREADS)], check=True)
        groups = find_root_groups()
        if groups is None:
            raise RuntimeError("No completed root HOG partition found after OrthoFinder")
    print(f"Using root family partition: {groups}", flush=True)
    families = read_families(groups)
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    rescue_summary = rescue_unassigned(groups, families) if RESCUE else None

    coverage = {}
    for sid in SPECIES:
        matched = sum(gene in families[sid] for gene in names[sid].values())
        coverage[sid] = {"genes_with_family": matched, "genes_in_table": len(names[sid])}
        if not matched:
            raise ValueError(f"No {sid} gene IDs match the OrthoFinder partition")
        print(f"{sid}: {matched:,}/{len(names[sid]):,} genes of the SAMap table have a family", flush=True)

    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    check_families(groups, names, families)
    for a, b, base in todo:
        summary = {"pair": f"{a}{b}", "base_map": str(base), "family_partition": str(groups),
                   "protein_references": {sid: PROTEIN_URLS[sid] for sid in (a, b)},
                   "orthofinder_species": ALL_PROTEIN_URLS, "species_tree": SPECIES_TREE.strip(),
                   "rescue": rescue_summary,
                   "genes_with_family": {sid: coverage[sid] for sid in (a, b)}, "directions": {}}
        with tempfile.TemporaryDirectory(prefix="orthofinder_maps_", dir=OUT_ROOT) as directory:
            stage = Path(directory)
            for query, target in ((a, b), (b, a)):
                filename = f"{query}_to_{target}.txt"
                stats = filter_map(base / filename, stage / filename,
                                   names[query], names[target], families[query], families[target])
                summary["directions"][filename] = stats
                print(f"{a}{b} {filename}: {stats['kept_rows']:,}/{stats['input_rows']:,} rows kept", flush=True)
            (stage / "filter_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
            out = OUT_ROOT / f"{a}{b}"
            out.mkdir()
            for path in stage.iterdir():
                shutil.copyfile(path, out / path.name)
    print(f"Finished. SAMap f_maps: {OUT_ROOT}/")


if __name__ == "__main__":
    main()
