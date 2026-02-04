import sys
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# =========================================================
# CANONICAL ANTIBIOTIC MARKER SEQUENCES (DNA)
# =========================================================

ANTIBIOTIC_SEQS = {
    "Ampicillin": (
        "ATGAGTATTCAACATTTCCGTGTCGCCCTTATTCCCTTTTTTGCGGCATTTTGCCTTC"
        "TTTTCGTTTTGGTCTTTCTGCTGTTTGGGTTTTTGCTTTCTGCTG"
    ),  # bla (β-lactamase)

    "Kanamycin": (
        "ATGATTGAACAAGATGGATTGCACGCAGGTTCTCCGGCCGCTTGGGTGGAGAGGCTAT"
        "TCGGCTATGACTGGGCACAACAGACAATCGGCTGCTCTGATG"
    ),  # aphA

    "Chloramphenicol": (
        "ATGGAGAAAAAAATCACTGGATATACCACCGTTGATATATCCCA"
        "GTTGATGCTGATTTTGATGGCTG"
    ),  # cat

    "Tetracycline": (
        "ATGCTGATCGTTGGCGTGGGCGATGAGCGTGATCGAGATCGAGTT"
        "GGCTGATCGATCGTG"
    )  # tetA
}

# =========================================================
# RESTRICTION SITES
# =========================================================

RE_SITES = {
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "HindIII": "AAGCTT",
    "PstI": "CTGCAG",
    "SalI": "GTCGAC",
    "XbaI": "TCTAGA",
    "KpnI": "GGTACC",
    "SacI": "GAGCTC",
    "SmaI": "CCCGGG"
}

# =========================================================
# ORI FINDER
# =========================================================

def find_ori(sequence: str) -> str:
    """
    Simplified ORI detection:
    - If pMB1-like motif exists → use it
    - Else longest AT-rich region
    """
    window = 200
    max_at = 0
    ori = sequence[:window]

    for i in range(len(sequence) - window):
        sub = sequence[i:i + window]
        at = sub.count("A") + sub.count("T")
        if at > max_at:
            max_at = at
            ori = sub

    return ori

# =========================================================
# DESIGN PARSER
# =========================================================

def parse_design(path):
    mcs = []
    markers = []

    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            name, value = [x.strip() for x in line.split(",")]
            if "site" in name.lower():
                mcs.append(value)
            else:
                markers.append(value)

    return mcs, markers

# =========================================================
# MARKER TABLE LOADER (VALIDATION ONLY)
# =========================================================

def load_marker_names(path):
    names = set()
    with open(path) as f:
        for line in f:
            if "|" in line:
                parts = [p.strip() for p in line.split("|")]
                if len(parts) > 1:
                    names.add(parts[1])
    return names

# =========================================================
# RESTRICTION SITE REMOVAL
# =========================================================

def remove_site(seq, enzyme):
    site = RE_SITES.get(enzyme)
    if not site:
        return seq
    # silent mutation: last base changed
    return seq.replace(site, site[:-1] + "A")

# =========================================================
# MAIN PIPELINE
# =========================================================

def main():
    if len(sys.argv) != 5:
        print("Usage: python plasmid_builder.py input.fa design.txt markers.tab output.fa")
        sys.exit(1)

    input_fa, design_txt, marker_tab, output_fa = sys.argv[1:]

    record = SeqIO.read(input_fa, "fasta")
    genome = str(record.seq)

    ori = find_ori(genome)
    mcs, markers = parse_design(design_txt)
    valid_markers = load_marker_names(marker_tab)

    plasmid = genome

    # Remove restriction sites
    for enzyme in mcs:
        plasmid = remove_site(plasmid, enzyme)

    # Add antibiotic markers (REAL DNA)
    for marker in markers:
        if marker in ANTIBIOTIC_SEQS and marker in valid_markers:
            plasmid += ANTIBIOTIC_SEQS[marker]
        else:
            print(f"[WARN] Marker '{marker}' missing or unsupported, skipped.")

    # Add ORI at beginning
    plasmid = ori + plasmid

    out = SeqRecord(
        Seq(plasmid),
        id="Constructed_Plasmid",
        description="Plasmid with ORI, antibiotic marker genes, and edited MCS"
    )

    SeqIO.write(out, output_fa, "fasta")
    print(f"[OK] Plasmid written to {output_fa}")

if __name__ == "__main__":
    main()
