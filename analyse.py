"""Count RNA detections in Ludwig et al. GSE166648. Python 3.10+, no packages."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from statistics import mean

META = "GSE166648_snRNA_metadata.csv.gz"
MATRIX = "GSE166648_snRNA_normdata.csv.gz"
HASHES = {
    META: "d3d4175e43d56587fac0c2f06ab636657bc32425501405b55d9416a423ceb676",
    MATRIX: "5dc464fcbb068947c5511ea6bfae4eae21634e13f8d431a44335ddbed0e651f1",
}
CONDITION = {"V": "Saline", "S": "Semaglutide", "W": "Weight-matched"}
EXAMPLES = ["Sstr5", "Sstr2", "Glp1r", "Chat"]


def verify(folder):
    for name, expected in HASHES.items():
        digest = hashlib.sha256()
        with (folder / name).open("rb") as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(block)
        if digest.hexdigest() != expected:
            raise ValueError(f"Unexpected file contents. Download {name} again from GEO.")


def metadata(path):
    """Keep one ID per matrix column. Use None to skip non-neuronal nuclei."""
    ids, samples = [], []
    with gzip.open(path, "rt", newline="") as stream:
        for row in csv.DictReader(stream):
            ids.append(row[""])
            sample = row["sample"]
            if not sample or sample[-1] not in CONDITION:
                raise ValueError("Unknown sample code")
            samples.append(sample if row["cell.type"] == "Neurons" else None)
    if len(ids) != len(set(ids)) or not all(ids):
        raise ValueError("Missing or duplicate nucleus IDs")
    return ids, samples


def extract(matrix, genes, ids):
    """Stream the gene-by-nucleus file, keeping only requested rows."""
    wanted = set(genes)
    with gzip.open(matrix, "rt", newline="") as stream:
        header = next(csv.reader([stream.readline()]))
        if header[1:] != ids:
            raise ValueError("Nucleus IDs or order differ between the two files")
        for line in stream:
            name = line.partition(",")[0].strip('"')
            if name in wanted:
                values = list(map(float, next(csv.reader([line]))[1:]))
                if len(values) != len(ids) or not all(math.isfinite(x) and x >= 0 for x in values):
                    raise ValueError(f"Invalid expression row for {name}")
                yield name, values
                wanted.remove(name)
                if not wanted:
                    return
    if wanted:
        raise ValueError("Check spelling and case for " + ", ".join(sorted(wanted)))


def summarize(gene, samples, values):
    """Count detections per mouse before averaging. Keep zero measurements."""
    mice = defaultdict(list)
    for sample, value in zip(samples, values, strict=True):
        if sample is not None:
            mice[sample].append(value)
    rows = []
    for suffix, label in [("", "All mice"), *CONDITION.items()]:
        groups = [v for s, v in mice.items() if s.endswith(suffix)]
        if not groups:
            continue
        sizes = [len(v) for v in groups]
        hits = [sum(x > 0 for x in v) for v in groups]
        percentages = [100 * h / n for h, n in zip(hits, sizes)]
        rows.append(dict(dataset="GSE166648", population="Neurons", gene=gene,
                         condition=label, mice=len(groups), nuclei=sum(sizes),
                         detected=sum(hits), pooled_pct=100 * sum(hits) / sum(sizes),
                         mean_mouse_pct=mean(percentages),
                         mean_normalized=sum(map(sum, groups)) / sum(sizes)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Folder with both original .csv.gz files")
    parser.add_argument("--genes", nargs="+", default=EXAMPLES, help="Exact mouse gene symbols")
    parser.add_argument("--out", type=Path, default=Path("results.csv"))
    parser.add_argument("--examples", action="store_true", help="Rebuild examples.js in --out")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Choose a new output filename with --out")
    if args.examples and args.genes != EXAMPLES:
        parser.error("Use the default genes to rebuild the examples")
    if any(not re.fullmatch(r"[A-Za-z][A-Za-z0-9._-]*", g) for g in args.genes):
        parser.error("Enter a gene symbol such as Sstr5")
    verify(args.folder)
    ids, samples = metadata(args.folder / META)
    results = {g: summarize(g, samples, values)
               for g, values in extract(args.folder / MATRIX, args.genes, ids)}
    with args.out.open("x", newline="", encoding="utf-8") as out:
        if args.examples:
            data = {g: results[g] for g in EXAMPLES}
            out.write("const examples = " + json.dumps(data, indent=2) + ";\n")
        else:
            writer = csv.DictWriter(out, fieldnames=results[args.genes[0]][0].keys())
            writer.writeheader()
            for gene in dict.fromkeys(args.genes):
                writer.writerows(results[gene])
    print(f"Saved {args.out}")


if __name__ == "__main__":
    main()
