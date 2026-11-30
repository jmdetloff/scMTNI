#!/usr/bin/env python3
"""Restore original gene symbols in Muscari's final cell-type assignments."""

import csv
import sys
from pathlib import Path


def export_assignments(inputs, results):
    cell_types = (inputs / "SpeciesOrder.txt").read_text().splitlines()
    assignments = []
    for index, cell_type in enumerate(cell_types, 1):
        matrix = inputs / f"{cell_type}_sample_matrix.txt"
        prefix = f"c{index}_"
        ids = {}
        with matrix.open(newline="") as handle:
            reader = csv.reader(handle, delimiter="\t")
            next(reader)
            for gene_id, *_ in reader:
                if not gene_id.startswith(prefix):
                    raise ValueError(f"{matrix}: regenerate inputs with prepare_inputs.py")
                ids[gene_id] = bytes.fromhex(gene_id[len(prefix):]).decode("utf-8")

        path = results / f"{cell_type}_speciesspecnames_clusterassign.txt"
        seen = set()
        with path.open(newline="") as handle:
            for gene_id, module_id in csv.reader(handle, delimiter="\t"):
                if gene_id not in ids or gene_id in seen or int(module_id) < 0:
                    raise ValueError(f"{path}: invalid assignment for {gene_id!r}")
                seen.add(gene_id)
                assignments.append((cell_type, ids[gene_id], module_id))
        if len(seen) != len(ids):
            raise ValueError(f"{path}: {len(ids) - len(seen)} observed genes lack modules")

    with (results / "scmtni_module_assignments.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("cell_type", "gene", "module_id"))
        writer.writerows(assignments)


if __name__ == "__main__":
    try:
        export_assignments(Path(sys.argv[1]), Path(sys.argv[2]))
    except (OSError, ValueError) as error:
        sys.exit(str(error))
