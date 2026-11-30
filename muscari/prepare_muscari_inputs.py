#!/usr/bin/env python3
"""Prepare Muscari's expression-stage inputs from an scMTNI dataset."""

import argparse
import csv
import math
import re
from pathlib import Path


SCMTNI_ROOT = Path(__file__).resolve().parents[1]


def read_config(config):
    matrices = {}
    with config.open() as handle:
        for line, row in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if not row:
                continue
            if len(row) < 2:
                raise ValueError(f"{config}:{line}: expected a cell type and expression path")
            cell_type, filename = row[:2]
            if not re.fullmatch(r"[A-Za-z0-9_.-]+", cell_type) or any(
                name in cell_type for name in ("Anc", "Internal")
            ):
                raise ValueError(f"{config}:{line}: invalid Muscari leaf name {cell_type!r}")
            if cell_type in matrices:
                raise ValueError(f"{config}:{line}: duplicate cell type {cell_type!r}")
            if not filename.strip():
                raise ValueError(f"{config}:{line}: empty expression path")
            path = Path(filename)
            for base in (Path.cwd(), config.parent, SCMTNI_ROOT):
                candidate = base / path
                if candidate.is_file():
                    matrices[cell_type] = candidate.resolve()
                    break
            else:
                raise ValueError(f"{config}:{line}: expression file {filename!r} not found")
    if len(matrices) < 2:
        raise ValueError("Muscari requires at least two measured cell types")
    return matrices


def read_genes(path):
    genes = set()
    with path.open() as handle:
        reader = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(reader, [])
        if len(header) < 3:
            raise ValueError(f"{path}: expected a gene column and at least two sample columns")
        for line, row in enumerate(reader, 2):
            if len(row) != len(header):
                raise ValueError(f"{path}:{line}: expected {len(header)} columns")
            gene = row[0]
            if not gene or gene == "NONE" or "," in gene or gene in genes:
                raise ValueError(f"{path}:{line}: invalid or duplicate gene ID {gene!r}")
            if not all(math.isfinite(float(value)) for value in row[1:]):
                raise ValueError(f"{path}:{line}: expected finite expression values")
            genes.add(gene)
    if len(genes) < 2:
        raise ValueError(f"{path}: expected at least two genes")
    return genes


def build_tree(path, measured):
    children = {}
    parents = {}
    with path.open() as handle:
        for line, row in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if not row:
                continue
            if len(row) != 4 or not all(row[:2]):
                raise ValueError(f"{path}:{line}: expected child, parent, gain and loss")
            child, parent = row[:2]
            if child in parents:
                raise ValueError(f"{path}:{line}: repeated child {child!r}")
            parents[child] = parent
            children.setdefault(parent, []).append(child)
    nodes = set(children) | set(parents)
    roots = nodes - parents.keys()
    if len(roots) != 1:
        raise ValueError(f"{path}: expected one lineage root")
    if missing := measured - nodes:
        raise ValueError(f"{path}: cell types absent from lineage: {', '.join(sorted(missing))}")

    visited = set()

    def observed_tree(node):
        visited.add(node)
        descendants = [observed_tree(child) for child in children.get(node, [])]
        if node in measured:
            descendants.insert(0, node)
        if not descendants:
            raise ValueError(f"{path}: lineage leaf {node!r} has no expression file")
        return binarize(descendants)

    def binarize(branches):
        if len(branches) == 1:
            return branches[0]
        return branches[0], binarize(branches[1:])

    tree = observed_tree(roots.pop())
    if visited != nodes:
        raise ValueError(f"{path}: disconnected or cyclic lineage")

    rows = []
    ancestor_count = 0

    def emit(branch):
        nonlocal ancestor_count
        if isinstance(branch, str):
            return branch
        ancestor_count += 1
        name = f"Anc{ancestor_count}"
        for side, child in zip(("left", "right"), branch):
            index = len(rows)
            rows.append(None)
            rows[index] = (emit(child), side, name)
        return name

    emit(tree)
    return rows


def write_rows(path, rows):
    with path.open("x") as handle:
        for row in rows:
            handle.write("\t".join(row) + "\n")


def prepare(config, lineage, output):
    matrices = read_config(config)
    tree = build_tree(lineage, set(matrices))
    genes = {cell_type: read_genes(path) for cell_type, path in matrices.items()}
    all_genes = sorted(set().union(*genes.values()))
    orthogroups = []
    gene_ids = {cell_type: {} for cell_type in matrices}
    for index, gene in enumerate(all_genes, 1):
        members = []
        for cell_index, (cell_type, present) in enumerate(genes.items(), 1):
            if gene in present:
                gene_id = f"c{cell_index}_{gene.encode('utf-8').hex()}"
                gene_ids[cell_type][gene] = gene_id
                members.append(gene_id)
            else:
                members.append("NONE")
        orthogroups.append((f"OG{index}_0", ",".join(members)))
    expression_files = {
        cell_type: output / f"{cell_type}_sample_matrix.txt" for cell_type in matrices
    }
    metadata = {
        "SpeciesTree.txt": tree,
        "SpeciesOrder.txt": [(cell_type,) for cell_type in matrices],
        "sample_OGID.txt": orthogroups,
        "config.txt": [
            (cell_type, str(output / f"{cell_type}.eigvecs.matrix.txt"))
            for cell_type in matrices
        ],
    }
    for path in [*expression_files.values(), *(output / name for name in metadata)]:
        if path.exists() or path.is_symlink():
            raise FileExistsError(f"output file already exists: {path}")
    output.mkdir(parents=True, exist_ok=True)
    for cell_type, path in matrices.items():
        with path.open() as source, expression_files[cell_type].open("x") as destination:
            destination.write(next(source))
            for row in source:
                gene, values = row.split("\t", 1)
                destination.write(f"{gene_ids[cell_type][gene]}\t{values}")
    for name, rows in metadata.items():
        write_rows(output / name, rows)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="config.txt points to eigenvector files to be generated in the output directory.",
    )
    parser.add_argument("config", type=Path, help="scMTNI config passed to -f")
    parser.add_argument("lineage", type=Path, help="scMTNI lineage tree passed to -d")
    parser.add_argument("output", type=Path, help="directory for the Muscari input files")
    args = parser.parse_args()
    try:
        prepare(args.config.resolve(), args.lineage, args.output.resolve())
    except (OSError, ValueError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
