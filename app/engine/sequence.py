"""DNA -> mRNA -> peptide conversion and peptide properties."""

from __future__ import annotations

import math
from collections import Counter

MAX_DNA_LENGTH = 30_000

# IUPAC nucleotide codes accepted in DNA input.  U is deliberately excluded:
# the input is DNA, and transcription introduces U in the mRNA.
DNA_ALLOWED = set("ACGTRYSWKMBDHVN")
_COMPLEMENT = str.maketrans(
    "ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN"
)

STOP_CODONS = {"TAA", "TAG", "TGA"}

# Standard genetic code, keyed by DNA codons.
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

AA_MASSES = {
    "A": 89.09, "R": 174.20, "N": 132.12, "D": 133.10, "C": 121.15,
    "E": 147.13, "Q": 146.15, "G": 75.07, "H": 155.16, "I": 131.17,
    "L": 131.17, "K": 146.19, "M": 149.21, "F": 165.19, "P": 115.13,
    "S": 105.09, "T": 119.12, "W": 204.23, "Y": 181.19, "V": 117.15,
    # Ambiguous residue: mean free-amino-acid mass of the 20 standard residues.
    "X": 136.90,
}
WATER_MASS = 18.01528

KYTE_DOOLITTLE = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

PKA_SIDECHAIN = {
    "K": 10.5, "R": 12.4, "H": 6.0,
    "D": 3.9, "E": 4.3, "C": 8.3, "Y": 10.1,
}
PKA_N_TERM = 9.69
PKA_C_TERM = 2.34


class SequenceError(ValueError):
    """Raised for invalid DNA input or conversion settings."""


def clean_sequence(text: str) -> str:
    """Strip FASTA headers and all whitespace from a sequence."""
    lines = text.splitlines()
    if any(line.startswith(">") for line in lines):
        lines = [line for line in lines if not line.startswith(">")]
    return "".join("".join(lines).split()).upper()


def normalize_dna(text: str) -> str:
    sequence = clean_sequence(text)
    if not sequence:
        raise SequenceError("Enter a DNA sequence (A, C, G, T).")
    if "U" in sequence:
        raise SequenceError(
            "This looks like RNA (it contains U). Enter DNA; transcription "
            "adds U to the mRNA."
        )
    invalid = sorted(set(sequence) - DNA_ALLOWED)
    if invalid:
        raise SequenceError(
            "Invalid DNA character(s): "
            + ", ".join(repr(char) for char in invalid)
            + ". Use A, C, G, T or an IUPAC ambiguity code."
        )
    if len(sequence) > MAX_DNA_LENGTH:
        raise SequenceError(
            f"That sequence is {len(sequence):,} bases; the limit is "
            f"{MAX_DNA_LENGTH:,}."
        )
    return sequence


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def transcribe(sequence: str, strand: str = "coding") -> tuple[str, str]:
    """Return (coding DNA, mRNA) for a coding or template-strand input."""
    if strand not in ("coding", "template"):
        raise SequenceError("Strand must be 'coding' or 'template'.")
    coding = sequence if strand == "coding" else reverse_complement(sequence)
    return coding, coding.replace("T", "U")


def translate(
    mrna: str, frame: int = 1, stop_at_stop: bool = True
) -> dict:
    if frame not in (1, 2, 3):
        raise SequenceError("Frame must be 1, 2 or 3.")

    offset = frame - 1
    codons: list[dict] = []
    protein: list[str] = []
    warnings: list[str] = []
    ambiguous = 0
    stop_codon = None
    has_stop = False

    for index, start in enumerate(range(offset, len(mrna) - 2, 3), start=1):
        rna_codon = mrna[start : start + 3]
        dna_codon = rna_codon.replace("U", "T")
        amino_acid = CODON_TABLE.get(dna_codon)
        if amino_acid is None:
            amino_acid = "X"
            ambiguous += 1

        is_start = index == 1 and dna_codon == "ATG"
        is_stop = dna_codon in STOP_CODONS
        if is_stop:
            has_stop = True
            stop_codon = rna_codon

        codons.append(
            {
                "position": index,
                "offset": start + 1,
                "dna": dna_codon,
                "rna": rna_codon,
                "aa": amino_acid,
                "is_start": is_start,
                "is_stop": is_stop,
            }
        )

        if is_stop and stop_at_stop:
            break
        protein.append(amino_acid)

    trailing = (len(mrna) - offset) % 3
    if trailing:
        warnings.append(
            f"{trailing} trailing base{'s' if trailing != 1 else ''} "
            "were ignored because they do not form a complete codon."
        )
    if not codons:
        warnings.append("The sequence is shorter than one complete codon.")
    if codons and not has_stop:
        warnings.append("No stop codon was found in this frame.")
    if codons and not codons[0]["is_start"]:
        warnings.append(
            "This reading frame does not begin with an ATG start codon."
        )
    if ambiguous:
        warnings.append(
            f"{ambiguous} codon{'s' if ambiguous != 1 else ''} contained "
            "ambiguous bases and translated to X."
        )

    return {
        "sequence": "".join(protein),
        "length": sum(1 for aa in protein if aa != "*"),
        "codons": codons,
        "stop_codon": stop_codon,
        "has_stop": has_stop,
        "frame": frame,
        "stop_at_stop": stop_at_stop,
        "trailing_bases": trailing,
        "ambiguous_codons": ambiguous,
        "warnings": warnings,
    }


def net_charge(sequence: str, ph: float) -> float:
    """Approximate net charge at a given pH (Henderson-Hasselbalch)."""
    charge = 0.0
    for aa in sequence:
        if aa in ("K", "R", "H"):
            charge += 1.0 / (1.0 + 10 ** (ph - PKA_SIDECHAIN[aa]))
        elif aa in ("D", "E", "C", "Y"):
            charge -= 1.0 / (1.0 + 10 ** (PKA_SIDECHAIN[aa] - ph))
    charge += 1.0 / (1.0 + 10 ** (ph - PKA_N_TERM))
    charge -= 1.0 / (1.0 + 10 ** (PKA_C_TERM - ph))
    return charge


def isoelectric_point(sequence: str) -> float | None:
    if not sequence:
        return None
    low, high = 0.0, 14.0
    for _ in range(60):
        middle = (low + high) / 2
        if net_charge(sequence, middle) > 0:
            low = middle
        else:
            high = middle
    return round((low + high) / 2, 2)


def peptide_properties(sequence: str) -> dict:
    peptide = sequence.replace("*", "")
    length = len(peptide)
    if length == 0:
        return {
            "length": 0,
            "molecular_weight_da": 0.0,
            "net_charge_ph7": 0.0,
            "isoelectric_point": None,
            "gravy": 0.0,
            "aromaticity": 0.0,
        }

    molecular_weight = (
        sum(AA_MASSES.get(aa, 0.0) for aa in peptide)
        - (length - 1) * WATER_MASS
    )
    gravy = sum(KYTE_DOOLITTLE.get(aa, 0.0) for aa in peptide) / length
    aromaticity = sum(1 for aa in peptide if aa in "FWY") / length

    return {
        "length": length,
        "molecular_weight_da": round(molecular_weight, 2),
        "net_charge_ph7": round(net_charge(peptide, 7.4), 2),
        "isoelectric_point": isoelectric_point(peptide),
        "gravy": round(gravy, 2),
        "aromaticity": round(aromaticity, 4),
    }


def analyze_sequence(
    dna: str,
    strand: str = "coding",
    frame: int = 1,
    stop_at_stop: bool = True,
) -> dict:
    sequence = normalize_dna(dna)
    coding, mrna = transcribe(sequence, strand)
    translation = translate(mrna, frame=frame, stop_at_stop=stop_at_stop)
    properties = peptide_properties(translation["sequence"])

    composition = dict(Counter(sequence))
    return {
        "input": {
            "sequence": sequence,
            "strand": strand,
            "length": len(sequence),
        },
        "dna": {
            "coding": coding,
            "length": len(coding),
            "composition": composition,
        },
        "mrna": {
            "sequence": mrna,
            "length": len(mrna),
        },
        "protein": translation,
        "properties": properties,
        "warnings": translation["warnings"],
    }
