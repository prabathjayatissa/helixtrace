"""Chain detection and 3DI-style encoding for nucleic acid structures."""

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


def _representative_point(residue: Residue):
    for atom_name in REPRESENTATIVE_ATOMS:
        atom = residue.atoms.get(atom_name)
        if atom is not None:
            return (atom.x, atom.y, atom.z), atom_name
    return None, None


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


def _analyze_chains(structure: Structure) -> list[dict]:
    grouped: dict[str, list[Residue]] = OrderedDict()
    for residue in structure.residues:
        if residue.name in WATER or not is_nucleic(residue):
            continue
        grouped.setdefault(residue.chain_id or "?", []).append(residue)

    chains: list[dict] = []
    for chain_id, residues in grouped.items():
        residues = sorted(residues, key=lambda r: (r.seq, r.insertion))

        points = []
        used: list[Residue] = []
        atom_names: list[str] = []
        for residue in residues:
            point, atom_name = _representative_point(residue)
            if point is None:
                continue
            points.append(point)
            used.append(residue)
            atom_names.append(atom_name)

        if not used:
            continue

        tokens = encode(points)
        sequence = "".join(base_letter(residue.name) for residue in used)
        counts = token_counts(tokens)
        dominant = max(counts, key=counts.get) if counts else MISSING
        bends = bend_angles(points)

        chains.append(
            {
                "chain_id": chain_id,
                "kind": _chain_kind(used),
                "length": len(points),
                "sequence": sequence,
                "three_di": "".join(tokens),
                "dominant_type": dominant,
                "type_counts": counts,
                "legend": legend(tokens),
                "atoms_used": Counter(atom_names).most_common(1)[0][0],
                "composition": dict(Counter(sequence)),
                "mean_bend_deg": round(mean(bends), 1) if bends else None,
            }
        )

    chains.sort(key=lambda c: (0 if c["kind"] == "DNA" else 1, c["chain_id"]))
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

    return {
        "structure": {
            "id": structure_id,
            "title": structure.title or "Untitled structure",
            "format": structure.fmt,
        },
        "source": source,
        "summary": {
            "chains": len(chains),
            "dna_chains": sum(1 for chain in chains if chain["kind"] == "DNA"),
            "rna_chains": sum(1 for chain in chains if chain["kind"] == "RNA"),
            "residues": sum(chain["length"] for chain in chains),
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
        raise ValueError(
            "No nucleic acid chains were found. HelixTrace looks for DNA/RNA "
            "residues with C1' or P atoms."
        )
    return result
