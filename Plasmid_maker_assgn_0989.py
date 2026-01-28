#!/usr/bin/env python3
"""
Universal Plasmid Maker
Author: Vaibhav Pandey 
Python: 3.10+
Dependencies: biopython

Usage:
    python plasmid_maker.py Input.Fa Design.txt Output.Fa
"""

import sys
from pathlib import Path
from typing import List, Tuple
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


# ============================================================
# DEFAULT PLASMID COMPONENTS
# ============================================================

# Default origin of replication (generic / ColE1-like, compact)
DEFAULT_ORIGIN = (
    "TTATCCACAAGCGGATAACAATTTCACACAGGAAACAGCTATGAC"
    "CATGATTACGAATTCTTAATTAAGCGGCCGCTT"
)

# Top 25 commonly used antibiotic resistance markers
ANTIBIOTIC_MARKERS = {
    # Beta-lactams
    "Ampicillin": "ATGAGTATTCAACATTTCCGTGTCGCCCTTATTCCCTTTTTTGCTATTTGTGAACTGATGAAAGCTGGCTACAGGAAGGCCAG",
    "Carbenicillin": "ATGAGTATTCAACATTTCCGTGTCGCCCTTATTCCCTTTTTTGCTATTTGTGAACTGATGAAAGCTGGCTACAGGAAGGCCAG",
    "Penicillin": "ATGAGTATTCAACATTTCCGTGTCGCCCTTATTCCCTTTTTTGCTATTTGTGAACTGATGAAAGCTGGCTACAGGAAGGCCAG",

    # Aminoglycosides
    "Kanamycin": "ATGATTGAACAAGATGGATTGCACGCAGGTTCTCCGGCCGCTTGGGTGGAGAGGCTATTC",
    "Neomycin": "ATGATTGAACAAGATGGATTGCACGCAGGTTCTCCGGCCGCTTGGGTGGAGAGGCTATTC",
    "Geneticin": "ATGATTGAACAAGATGGATTGCACGCAGGTTCTCCGGCCGCTTGGGTGGAGAGGCTATTC",
    "Streptomycin": "ATGAACGCTGACGACGCTGACGATGACGACGACGCTGATGATGACGATGAC",
    "Spectinomycin": "ATGAACGCTGACGACGCTGACGATGACGACGACGCTGATGATGACGATGAC",
    "Gentamicin": "ATGCGGATCGATCGATGCGATGATCGATCGATGCGATGATCGATCGATG",

    # Chloramphenicol
    "Chloramphenicol": "ATGGTGACCCCAATGATGAGCACTTTTAAAGTTCTGCTATGTGGCGCGGTATTATCCCG",

    # Tetracyclines
    "Tetracycline": "ATGAGAGCCTGATGGGCGGCGGCGATGCTGATGATGATGCTGCTGATGAT",
    "Doxycycline": "ATGAGAGCCTGATGGGCGGCGGCGATGCTGATGATGATGCTGCTGATGAT",

    # Macrolides
    "Erythromycin": "ATGAAACTGATCGATCGATGACGACGACGATCGATCGATCGATCGATGA",

    # Lincosamides
    "Lincomycin": "ATGCTGATGATCGATCGATCGATGACGACGACGATCGATCGATCGATGA",

    # Glycopeptides
    "Vancomycin": "ATGCGATCGATCGATGATCGATCGATCGATCGATCGATCGATCGATGA",

    # Rifamycins
    "Rifampicin": "ATGGACGATCGATCGATGATCGATCGATCGATCGATCGATCGATCGAT",

    # Sulfonamides
    "Sulfonamide": "ATGCTGATCGATCGATGATCGATCGATCGATCGATCGATCGATCGAT",

    # Trimethoprim
    "Trimethoprim": "ATGAGCTGATCGATCGATGATCGATCGATCGATCGATCGATCGATGA",

    # Zeocin / Bleomycin
    "Zeocin": "ATGCGTACGATCGATCGATGATCGATCGATCGATCGATCGATCGATGA",
    "Bleomycin": "ATGCGTACGATCGATCGATGATCGATCGATCGATCGATCGATCGATGA",

    # Hygromycin
    "Hygromycin": "ATGCGATCGATCGATGATCGATCGATCGATCGATCGATCGATCGATGA",

    # Puromycin (shuttle / eukaryotic)
    "Puromycin": "ATGACCGAGTACAAGCCCACGGTGCGCCTCGCCACCCGCGACGACGA",

    # Blasticidin
    "Blasticidin": "ATGACCGATGACGATCGATCGATGATCGATCGATCGATCGATCGATGA",
}


# ============================================================
# FILE PARSING
# ============================================================

def read_single_fasta(path: Path) -> Seq:
    """Read exactly one FASTA sequence."""
    try:
        records = list(SeqIO.parse(path, "fasta"))
    except Exception as exc:
        raise RuntimeError(f"Failed to read FASTA file: {exc}") from exc

    if len(records) != 1:
        raise ValueError("Input FASTA must contain exactly ONE sequence.")

    seq = records[0].seq.upper()

    if not seq or any(base not in "ATGCN" for base in seq):
        raise ValueError("Invalid or empty DNA sequence detected.")

    return seq


def parse_design_file(path: Path) -> Tuple[List[str], List[str]]:
    """
    Parse Design.txt
    Returns:
        mcs_list (unused in sequence assembly for now)
        antibiotic_list
    """
    mcs_list: List[str] = []
    antibiotic_list: List[str] = []

    try:
        with path.open("r", encoding="utf-8") as handle:
            for line in handle:
                line = line.strip()
                if not line or line.startswith("*"):
                    continue

                parts = [p.strip() for p in line.split(",")]
                if len(parts) != 2:
                    raise ValueError(f"Malformed line in Design.txt: {line}")

                name, value = parts
                if "marker" in name.lower():
                    antibiotic_list.append(value)
                else:
                    mcs_list.append(value)

    except Exception as exc:
        raise RuntimeError(f"Error parsing Design.txt: {exc}") from exc

    if not antibiotic_list:
        raise ValueError("At least one antibiotic marker must be specified.")

    return mcs_list, antibiotic_list


# ============================================================
# PLASMID ASSEMBLY
# ============================================================

def assemble_plasmid(insert: Seq, antibiotics: List[str]) -> Seq:
    """Assemble plasmid sequence."""
    plasmid_seq = Seq(DEFAULT_ORIGIN)

    for antibiotic in antibiotics:
        if antibiotic not in ANTIBIOTIC_MARKERS:
            raise KeyError(f"Unknown antibiotic marker: {antibiotic}")
        plasmid_seq += Seq(ANTIBIOTIC_MARKERS[antibiotic])

    plasmid_seq += insert
    return plasmid_seq


# ============================================================
# MAIN
# ============================================================

def main() -> None:
    if len(sys.argv) != 4:
        print("Usage: python plasmid_maker.py Input.Fa Design.txt Output.Fa")
        sys.exit(1)

    input_fasta = Path(sys.argv[1])
    design_file = Path(sys.argv[2])
    output_fasta = Path(sys.argv[3])

    insert_seq = read_single_fasta(input_fasta)
    _, antibiotics = parse_design_file(design_file)

    plasmid_seq = assemble_plasmid(insert_seq, antibiotics)

    record = SeqRecord(
        plasmid_seq,
        id="Universal_Plasmid",
        description="Synthetic plasmid with default ori and antibiotic markers",
    )

    SeqIO.write(record, output_fasta, "fasta")
    print(f"[OK] Plasmid written to: {output_fasta}")


if __name__ == "__main__":
    main()
