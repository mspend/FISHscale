# run in bioinformatics environment

import pandas as pd
import argparse
from pathlib import Path
from typing import Dict

def parse_args():
    parser = argparse.ArgumentParser(
        description="Format data for FISHscale package"
    )
    parser.add_argument(
        "root_path",
        type=Path,
    )
    parser.add_argument(
        "codebook_path",
        type=Path,
    )
    return parser.parse_args()


def load_codebook(codebook_path: Path) -> Dict[str, int]:
    codebook = pd.read_csv(codebook_path, index_col=0)
    if not codebook.index.is_unique:
        raise ValueError("The codebook contains duplicate gene names.")

    bit_columns = {}
    for column in codebook.columns:
        column_name = str(column)
        if not column_name.startswith("bit"):
            continue
        try:
            bit_number = int(column_name[3:])
        except ValueError as error:
            raise ValueError(
                f"Invalid codebook bit column: {column_name}"
            ) from error
        bit_columns[bit_number] = column

    if set(bit_columns) != set(range(1, 17)):
        raise ValueError("The codebook must contain bit01 through bit16.")

    gene_to_bit = {}
    for gene, row in codebook.iterrows():
        values = pd.to_numeric(row[list(bit_columns.values())], errors="raise")
        if not values.isin([0, 1]).all():
            raise ValueError(f"Codebook values for {gene} must be 0 or 1.")

        active_bits = [
            bit for bit, column in bit_columns.items() if values[column] == 1
        ]
        if len(active_bits) != 1:
            raise ValueError(
                f"Gene {gene} must have exactly one active bit; "
                f"found {len(active_bits)}."
            )
        gene_to_bit[str(gene)] = active_bits[0]

    if len(set(gene_to_bit.values())) != len(gene_to_bit):
        raise ValueError("Each codebook bit must identify only one gene.")

    return gene_to_bit


def main(root_path: Path, codebook_path: Path):
    root_path = Path(root_path).expanduser().resolve()
    codebook_path = Path(codebook_path).expanduser().resolve()
    gene_to_bit = load_codebook(codebook_path)
    bit_to_gene = {bit: gene for gene, bit in gene_to_bit.items()}

    results_dir = (
        root_path
        / "big_fish"
        / "results"
        / "all_tiles_2D"
        / "cells"
    )

    # -------------------------------------------------------------------------
    # Load spots from all 16 bits
    # -------------------------------------------------------------------------
    all_spots = []

    for bit in range(1, 17):

        spots_path = results_dir / f"spots_bit_{bit}.csv"

        if not spots_path.exists():
            print(f"WARNING: {spots_path.name} not found. Skipping.")
            continue

        spots = pd.read_csv(spots_path)

        # required_columns = {"spot_id", "x", "y", "bit", "cell_id"}
        # missing_columns = required_columns - set(spots.columns)
        # if missing_columns:
        #     raise ValueError(
        #         f"{spots_path.name} is missing required columns: "
        #         f"{', '.join(sorted(missing_columns))}."
        #     )

        spots["bit"] = pd.to_numeric(spots["bit"], errors="raise")
        spots["gene_label"] = spots["bit"].map(bit_to_gene)
        if spots["gene_label"].isna().any():
            raise ValueError(
                f"{spots_path.name} contains a bit with no gene in the codebook."
            )
        all_spots.append(
            spots[["x", "y", "gene_label", "cell_id", 
                #    "spot_id",
                   ]]
        )

    if not all_spots:
        raise FileNotFoundError(f"No spots_bit_*.csv files found in {results_dir}.")

    output_path = results_dir / "fishscale_format.csv"
    pd.concat(all_spots, ignore_index=True).to_csv(output_path, index=False)
    print(f"Wrote FishScale-formatted spots to {output_path}")


if __name__ == "__main__":
    args = parse_args()
    main(args.root_path, args.codebook_path)