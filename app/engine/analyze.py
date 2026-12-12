"""Chain detection and structural alphabet encoding for nucleic acids and proteins."""

from __future__ import annotations

from collections import Counter, OrderedDict
from statistics import mean

from .alphabet import ALPHABET, MISSING, bend_angles, encode, legend, token_counts
from .parser import Residue, Structure, parse_cif, parse_pdb

WATER = {"HOH", "WAT", "DOD"}
DNA_NAMES = {"DA", "DC", "DG", "DT", "DU", "DI"}
RNA_NAMES = {"A", "C", "G", "U", "I"}

# Preferred representative atom, in order.  C1' follows the base, so it is a
# good single point per nucleotide; P is the fallback for 5' termini.
REPRESENTATIVE_ATOMS = ("C1'", "P", "C4'", "C2'", "O4'", "C5'")
O2_PRIME = "O2'"

# Three-letter amino acid codes, including common PDB modified residues.
# Values are one-letter codes; B/Z are retained for Asx/Glx ambiguity.
AMINO_ACID_CODES = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "ASX": "B", "GLX": "Z", "SEC": "U", "PYL": "O", "UNK": "X",
    # Common modified amino acids seen in deposited structures.
    "MSE": "M", "SEP": "S", "TPO": "T", "PTR": "Y", "CSO": "C",
    "CSD": "C", "CME": "C", "OCS": "C", "CAS": "C", "CSX": "C",
    "CSW": "C", "KCX": "K", "LLP": "K", "MLY": "K", "M3L": "K",
    "ALY": "K", "HYP": "P", "PCA": "E", "FME": "M", "NEP": "H",
    "HIC": "H",
}
PROTEIN_BACKBONE = {"N", "CA", "C"}
KIND_ORDER = {"DNA": 0, "RNA": 1, "Protein": 2}


def detect_format(text: str) -> str:
    """Guess whether text is mmCIF or PDB."""
    stripped = text.lstrip("\ufeff \t\r\n")
    if stripped.startswith("data_") or "_atom_site." in text:
        return "cif"
    return "pdb"


def is_nucleic(residue: Residue) -> bool:
    if residue.name in DNA_NAMES or residue.name in RNA_NAMES:
        return True
    # Modified nucleotides still carry a sugar; amino acids do not have C1'.
    return "C1'" in residue.atoms and ("P" in residue.atoms or "C2'" in residue.atoms)


def base_letter(name: str) -> str:
    """One-letter base code, with a gentle fallback for modified residues."""
    upper = name.upper()
    if upper in DNA_NAMES:
        return upper[1]
    if upper in RNA_NAMES or upper == "T":
        return upper
    stripped = upper.lstrip("0123456789")
    if stripped and stripped[-1] in "ACGTUI":
        return stripped[-1]
    return "N"


def is_amino_acid(residue: Residue) -> bool:
    """Recognise standard/modified amino acids or a protein backbone."""
    if residue.name.upper() in AMINO_ACID_CODES:
        return True
    return PROTEIN_BACKBONE.issubset(residue.atoms)


def amino_acid_letter(name: str) -> str:
    return AMINO_ACID_CODES.get(name.upper(), "X")


def _trace_atom(residues: list[Residue]) -> str | None:
    """Pick one representative atom for the whole chain.

    Using a single atom type keeps every pseudo-dihedral on the same
    trace; mixing C1' and P points in one window would compare different
    parts of neighbouring nucleotides.  The atom with the highest
    coverage wins, with C1' preferred on ties.
    """
    best_name = None
    best_count = 0
    for atom_name in REPRESENTATIVE_ATOMS:
        count = sum(1 for residue in residues if atom_name in residue.atoms)
        if count > best_count:
            best_name = atom_name
            best_count = count
    return best_name


def _chain_kind(residues: list[Residue]) -> str:
    dna_like = 0
    rna_like = 0
    for residue in residues:
        if residue.name in DNA_NAMES:
            dna_like += 1
        else:
            if O2_PRIME in residue.atoms:
                rna_like += 1
            else:
                dna_like += 1
    return "RNA" if rna_like > dna_like else "DNA"


def _nucleic_chain(chain_id: str, residues: list[Residue]) -> dict | None:
    residues = sorted(residues, key=lambda r: (r.seq, r.insertion))

    atom_name = _trace_atom(residues)
    if atom_name is None:
        return None

    points = []
    used: list[Residue] = []
    for residue in residues:
        atom = residue.atoms.get(atom_name)
        if atom is None:
            continue
        points.append((atom.x, atom.y, atom.z))
        used.append(residue)

    if not used:
        return None

    tokens = encode(points)
    sequence = "".join(base_letter(residue.name) for residue in used)
    counts = token_counts(tokens)
    dominant = max(counts, key=counts.get) if counts else MISSING
    bends = bend_angles(points)

    return {
        "chain_id": chain_id,
        "kind": _chain_kind(used),
        "length": len(points),
        "sequence": sequence,
        "three_di": "".join(tokens),
        "dominant_type": dominant,
        "type_counts": counts,
        "legend": legend(tokens),
        "atoms_used": atom_name,
        "trace": atom_name,
        "composition": dict(Counter(sequence)),
        "mean_bend_deg": round(mean(bends), 1) if bends else None,
    }


def _protein_chain(chain_id: str, residues: list[Residue]) -> dict | None:
    residues = sorted(residues, key=lambda r: (r.seq, r.insertion))

    points = []
    used: list[Residue] = []
    for residue in residues:
        atom = residue.atoms.get("CA")
        if atom is None:
            continue
        points.append((atom.x, atom.y, atom.z))
        used.append(residue)

    if not used:
        return None

    tokens = encode(points)
    sequence = "".join(amino_acid_letter(residue.name) for residue in used)
    counts = token_counts(tokens)
    dominant = max(counts, key=counts.get) if counts else MISSING
    bends = bend_angles(points)

    return {
        "chain_id": chain_id,
        "kind": "Protein",
        "length": len(points),
        "sequence": sequence,
        "three_di": "".join(tokens),
        "dominant_type": dominant,
        "type_counts": counts,
        "legend": legend(tokens),
        "atoms_used": "CA",
        "trace": "Cα",
        "composition": dict(Counter(sequence)),
        "mean_bend_deg": round(mean(bends), 1) if bends else None,
    }


def _analyze_chains(structure: Structure) -> list[dict]:
    nucleic: dict[str, list[Residue]] = OrderedDict()
    protein: dict[str, list[Residue]] = OrderedDict()

    for residue in structure.residues:
        if residue.name in WATER:
            continue
        chain_id = residue.chain_id or "?"
        if is_nucleic(residue):
            nucleic.setdefault(chain_id, []).append(residue)
        elif is_amino_acid(residue):
            protein.setdefault(chain_id, []).append(residue)

    chains: list[dict] = []
    for chain_id, residues in nucleic.items():
        chain = _nucleic_chain(chain_id, residues)
        if chain:
            chains.append(chain)
    for chain_id, residues in protein.items():
        chain = _protein_chain(chain_id, residues)
        if chain:
            chains.append(chain)

    chains.sort(key=lambda c: (KIND_ORDER.get(c["kind"], 9), c["chain_id"]))
    return chains


def analyze_structure(
    structure: Structure, source_label: str | None = None
) -> dict:
    chains = _analyze_chains(structure)
    structure_id = (structure.pdb_id or source_label or "structure").strip()
    source = source_label.strip() if source_label else structure_id

    for chain in chains:
        chain["source"] = f"{structure_id} \u00b7 chain {chain['chain_id']}"

    types_used = sorted(
        {token for chain in chains for token in chain["three_di"] if token in ALPHABET},
        key=ALPHABET.index,
    )

    dna_chains = sum(1 for chain in chains if chain["kind"] == "DNA")
    rna_chains = sum(1 for chain in chains if chain["kind"] == "RNA")
    protein_chains = sum(1 for chain in chains if chain["kind"] == "Protein")
    nucleic_residues = sum(
        chain["length"] for chain in chains if chain["kind"] in ("DNA", "RNA")
    )
    protein_residues = sum(
        chain["length"] for chain in chains if chain["kind"] == "Protein"
    )
    ligands = sum(
        1
        for residue in structure.residues
        if residue.name not in WATER
        and not is_nucleic(residue)
        and not is_amino_acid(residue)
    )

    return {
        "structure": {
            "id": structure_id,
            "title": structure.title or "Untitled structure",
            "format": structure.fmt,
        },
        "source": source,
        "summary": {
            "chains": len(chains),
            "dna_chains": dna_chains,
            "rna_chains": rna_chains,
            "protein_chains": protein_chains,
            "nucleic_chains": dna_chains + rna_chains,
            "residues": nucleic_residues + protein_residues,
            "nucleic_residues": nucleic_residues,
            "protein_residues": protein_residues,
            "ligands": ligands,
            "types_used": len(types_used),
            "types_used_list": types_used,
        },
        "chains": chains,
    }


def analyze_structure_text(
    text: str,
    fmt: str | None = None,
    source_label: str | None = None,
    pdb_id_hint: str = "",
) -> dict:
    if not text or not text.strip():
        raise ValueError("The structure file is empty.")

    fmt = fmt or detect_format(text)
    if fmt == "cif":
        structure = parse_cif(text, pdb_id_hint)
    else:
        structure = parse_pdb(text, pdb_id_hint)

    result = analyze_structure(structure, source_label=source_label)
    if not result["chains"]:
        if any(is_amino_acid(residue) for residue in structure.residues):
            raise ValueError(
                "Protein residues were found, but none has a CA atom to trace."
            )
        raise ValueError(
            "No DNA, RNA or protein chains were found. HelixTrace looks for "
            "nucleotide C1'/P atoms or amino-acid N-CA-C backbones; "
            "ligand-only files are skipped."
        )
    return result
