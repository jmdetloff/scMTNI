#!/usr/bin/env python3
"""Convert Muscari's LCA assignment table to a gene-by-cell-type TSV."""

import argparse
import csv
from pathlib import Path


OUT_DIR = Path(__file__).resolve().parent / "out_dir"


def read_tsv(path):
    with path.open(newline="") as handle:
        yield from csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)


def tree_columns(path):
    children = {}
    child_nodes = set()
    for child, side, parent in read_tsv(path):
        children.setdefault(parent, {})[side] = child
        child_nodes.add(child)
    roots = set(children) - child_nodes
    if len(roots) != 1:
        raise ValueError(f"{path}: expected one tree root")

    # Muscari writes the left subtree, right subtree, then the parent.
    def postorder(node):
        if node in children:
            yield from postorder(children[node]["left"])
            yield from postorder(children[node]["right"])
        yield node

    return list(postorder(roots.pop()))


def gene_labels(path):
    labels = {}
    for group, members in read_tsv(path):
        ids = [member for member in members.split(",") if member != "NONE"]
        symbols = {bytes.fromhex(member.split("_", 1)[1]).decode("utf-8") for member in ids}
        if len(symbols) != 1:
            raise ValueError(f"{path}: expected one original gene for {group}")
        symbol = symbols.pop()
        # The converter writes one copy (_0) per group. Muscari labels that copy _1.
        labels[f"{group.rsplit('_', 1)[0]}_1"] = symbol
        labels.update(dict.fromkeys(ids, symbol))
    return labels


def process(assignments, inputs, output):
    cell_types = (inputs / "SpeciesOrder.txt").read_text().splitlines()
    nodes = tree_columns(inputs / "SpeciesTree.txt")
    indexes = [nodes.index(cell_type) + 1 for cell_type in cell_types]
    labels = gene_labels(inputs / "sample_OGID.txt")
    rows = {}
    for line, row in enumerate(read_tsv(assignments), 1):
        if len(row) != len(nodes) + 1:
            raise ValueError(f"{assignments}:{line}: expected {len(nodes) + 1} columns")
        label = row[0]
        if label.startswith("Dummy") and all(value == "-100" for value in row[1:]):
            continue
        if label not in labels:
            raise ValueError(f"{assignments}:{line}: unknown gene label {label!r}")
        gene = labels[label]
        if gene in rows:
            raise ValueError(f"{assignments}:{line}: repeated gene {gene!r}")
        modules = [int(row[index]) for index in indexes]
        if any(module < -2 for module in modules):
            raise ValueError(f"{assignments}:{line}: invalid module value")
        rows[gene] = modules

    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene", *cell_types])
        for gene, modules in rows.items():
            writer.writerow([gene, *modules])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assignments", type=Path, help="Muscari allspecies_clusterassign_lca_brk.txt")
    parser.add_argument("--inputs", type=Path, default=OUT_DIR, help="prepared Muscari input directory")
    args = parser.parse_args()
    try:
        process(args.assignments, args.inputs, args.inputs / "modules.tsv")
    except (OSError, ValueError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
