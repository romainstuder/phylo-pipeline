#!/usr/bin/env -S uv run --script
# /// script
# dependencies = ["biopython"]
# ///

"""Reformat an alignment: change letter case and/or replace gap characters."""

import argparse

from Bio import SeqIO
from Bio.Seq import Seq

NUCLEOTIDE_CHARS = set("ACGTUN")


def detect_sequence_type(sequence):
    residues = [char for char in str(sequence).upper() if char not in "-."]
    if not residues:
        return "nucleotide"
    nucleotide_count = sum(1 for char in residues if char in NUCLEOTIDE_CHARS)
    return "nucleotide" if nucleotide_count / len(residues) >= 0.9 else "protein"


def change_letter_case(sequence, mode):
    if mode == "upper":
        return sequence.upper()
    if mode == "lower":
        return sequence.lower()
    return sequence


def replace_gaps(sequence, mode):
    if mode == "none":
        return sequence

    replacement = "N" if detect_sequence_type(sequence) == "nucleotide" else "X"

    if mode == "all":
        return sequence.replace("-", replacement)

    chars = list(str(sequence))
    length = len(chars)

    if mode in ("left", "both"):
        i = 0
        while i < length and chars[i] == "-":
            chars[i] = replacement
            i += 1

    if mode in ("right", "both"):
        i = length - 1
        while i >= 0 and chars[i] == "-":
            chars[i] = replacement
            i -= 1

    return Seq("".join(chars))


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Reformat an alignment based on various criteria."
    )
    parser.add_argument(
        "--input-fasta", required=True, help="Input FASTA file containing alignment"
    )
    parser.add_argument(
        "--output-fasta", required=True, help="Output FASTA file for reformatted alignment"
    )
    parser.add_argument(
        "--change-letter-case",
        default="none",
        choices=["upper", "lower", "none"],
        help="Change case for nucleotides / amino acids (default: none)",
    )
    parser.add_argument(
        "--replace-gaps",
        default="none",
        choices=["left", "right", "both", "all", "none"],
        help="Replace gaps '-' with N or X, depending on the type: "
        "'left'/'right' replace only leading/trailing gaps, 'both' replaces "
        "both ends, 'all' replaces every gap, 'none' leaves gaps untouched "
        "(default: none)",
    )
    return parser.parse_args()


def main():
    args = parse_arguments()

    records = list(SeqIO.parse(args.input_fasta, "fasta"))

    for record in records:
        sequence = change_letter_case(record.seq, args.change_letter_case)
        record.seq = replace_gaps(sequence, args.replace_gaps)

    with open(args.output_fasta, "w") as out_handle:
        SeqIO.write(records, out_handle, "fasta")


if __name__ == "__main__":
    main()
