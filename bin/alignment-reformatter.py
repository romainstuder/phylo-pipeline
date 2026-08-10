#!/usr/bin/env python3

"""Reformat an alignment: change letter case and/or replace gap characters."""

import argparse

from Bio import SeqIO

NUCLEOTIDE_CHARS = set("ACGTUN")


def change_letter_case(sequence, mode):
    if mode == "upper":
        return sequence.upper()
    if mode == "lower":
        return sequence.lower()
    return sequence


def detect_sequence_type(sequence):
    residues = [char for char in sequence.upper() if char not in "-."]
    if not residues:
        return "nucleotide"
    nucleotide_count = sum(1 for char in residues if char in NUCLEOTIDE_CHARS)
    return "nucleotide" if nucleotide_count / len(residues) >= 0.9 else "protein"


def replace_gaps(sequence, mode, replacement):
    if mode == "none":
        return sequence

    chars = list(sequence)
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

    if mode == "all":
        chars = [replacement if char == "-" else char for char in chars]

    return "".join(chars)


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Reformat an alignment based on various criteria."
    )
    parser.add_argument("input_fasta", help="Input FASTA file containing alignment")
    parser.add_argument("output_fasta", help="Output FASTA file for reformatted alignment")
    parser.add_argument(
        "change_letter_case",
        nargs="?",
        default="none",
        choices=["upper", "lower", "none"],
        help="Change case for nucleotides / amino acids (default: none)",
    )
    parser.add_argument(
        "replace_gaps",
        nargs="?",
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

    with open(args.output_fasta, "w") as out_handle:
        for record in records:
            sequence = change_letter_case(str(record.seq), args.change_letter_case)
            replacement = "N" if detect_sequence_type(sequence) == "nucleotide" else "X"
            sequence = replace_gaps(sequence, args.replace_gaps, replacement)
            out_handle.write(f">{record.id}\n{sequence}\n")


if __name__ == "__main__":
    main()
