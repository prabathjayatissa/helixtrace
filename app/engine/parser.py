"""Minimal, dependency-free PDB and mmCIF readers.

Only what the 3DI explorer needs: atoms of the first model, grouped into
residues while preserving file order.  The parsers tolerate the usual
quirks of deposited structures (altlocs, insertion codes, missing values,
single-quoted CIF strings and semicolon text fields).
"""

from __future__ import annotations

from dataclasses import dataclass, field

WATER = {"HOH", "WAT", "DOD"}


@dataclass
class Atom:
    name: str
    x: float
    y: float
    z: float


@dataclass
class Residue:
    chain_id: str
    seq: int
    insertion: str
    name: str
    atoms: dict[str, Atom] = field(default_factory=dict)
    hetatm: bool = False

    def coord(self, *names: str) -> tuple[float, float, float] | None:
        """Return the coordinates of the first present atom in ``names``."""
        for name in names:
            atom = self.atoms.get(name)
            if atom is not None:
                return (atom.x, atom.y, atom.z)
        return None


@dataclass
class Structure:
    pdb_id: str
    title: str
    residues: list[Residue]
    fmt: str = "pdb"


# ---------------------------------------------------------------------------
# PDB
# ---------------------------------------------------------------------------


def parse_pdb(text: str, pdb_id_hint: str = "") -> Structure:
    """Parse the first model of a PDB file."""
    residues: dict[tuple[str, int, str], Residue] = {}
    title_parts: list[str] = []
    pdb_id = ""
    model = 0

    for line in text.splitlines():
        record = line[:6].strip()

        if record == "HEADER":
            pdb_id = line[62:66].strip() or pdb_id_hint
            continue
        if record == "TITLE":
            title_parts.append(line[10:80].strip())
            continue
        if record == "MODEL":
            model += 1
            continue
        if record == "ENDMDL":
            if model:
                break
            continue
        if model > 1:
            continue
        if record not in ("ATOM", "HETATM"):
            continue

        res_name = line[17:20].strip()
        if res_name in WATER:
            continue

        # Keep the primary altloc only (blank or A); fall back to B if alone.
        altloc = line[16].strip()
        if altloc not in ("", "A", "B"):
            continue
        if altloc == "B":
            # Only accept B when no blank/A atom for this residue exists yet.
            key_probe = (line[21], _safe_int(line[22:26]), line[26].strip())
            if key_probe in residues:
                continue

        atom_name = line[12:16].strip()
        if not atom_name:
            continue

        chain = line[21]
        seq = _safe_int(line[22:26])
        insertion = line[26].strip()
        key = (chain, seq, insertion)

        residue = residues.get(key)
        if residue is None:
            residue = Residue(
                chain_id=chain,
                seq=seq,
                insertion=insertion,
                name=res_name,
                hetatm=record == "HETATM",
            )
            residues[key] = residue

        try:
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except ValueError:
            continue

        residue.atoms.setdefault(atom_name, Atom(atom_name, x, y, z))

    if not residues:
        raise ValueError("No ATOM/HETATM records found in this PDB file.")

    title = _collapse(" ".join(title_parts))
    return Structure(
        pdb_id=(pdb_id or pdb_id_hint).upper(),
        title=title,
        residues=list(residues.values()),
        fmt="pdb",
    )


def _safe_int(value: str) -> int:
    try:
        return int(value.strip())
    except (TypeError, ValueError):
        return 0


# ---------------------------------------------------------------------------
# mmCIF
# ---------------------------------------------------------------------------


def _split_cif_line(line: str) -> list[str]:
    """Split one CIF line into tokens, honouring single/double quotes."""
    out: list[str] = []
    i, n = 0, len(line)
    while i < n:
        char = line[i]
        if char in " \t":
            i += 1
            continue
        if char == "#":
            break
        if char in ("'", '"'):
            quote = char
            i += 1
            buf: list[str] = []
            while i < n:
                if line[i] == quote and (i + 1 == n or line[i + 1] in " \t"):
                    break
                buf.append(line[i])
                i += 1
            out.append("".join(buf))
            i += 1
            continue
        start = i
        while i < n and line[i] not in " \t":
            i += 1
        out.append(line[start:i])
    return out


def _tokenize_cif(text: str) -> list[str]:
    """Tokenize CIF text, including ``;`` delimited multi-line values."""
    tokens: list[str] = []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith(";"):
            buf = [line[1:]]
            i += 1
            while i < len(lines) and not lines[i].startswith(";"):
                buf.append(lines[i])
                i += 1
            i += 1  # skip closing semicolon line
            tokens.append("\n".join(buf).strip())
            continue
        tokens.extend(_split_cif_line(line))
        i += 1
    return tokens


def _cif_get(row: list[str], tags: list[str], tag: str, default: str = "") -> str:
    try:
        value = row[tags.index(tag)]
    except (ValueError, IndexError):
        return default
    if value in (".", "?"):
        return default
    return value


def parse_cif(text: str, pdb_id_hint: str = "") -> Structure:
    """Parse the first model of an mmCIF file."""
    tokens = _tokenize_cif(text)
    items: dict[str, str] = {}
    loops: list[tuple[list[str], list[list[str]]]] = []
    block_id = ""

    i = 0
    while i < len(tokens):
        token = tokens[i]
        lowered = token.lower()

        if lowered.startswith("data_"):
            block_id = token[5:]
            i += 1
            continue
        if lowered in ("stop_", "global_"):
            i += 1
            continue
        if lowered == "loop_":
            i += 1
            tags: list[str] = []
            while i < len(tokens) and tokens[i].startswith("_"):
                tags.append(tokens[i].lower())
                i += 1
            rows: list[list[str]] = []
            if tags:
                while i < len(tokens):
                    nxt = tokens[i]
                    nxt_lower = nxt.lower()
                    if (
                        nxt.startswith("_")
                        or nxt_lower in ("loop_", "stop_")
                        or nxt_lower.startswith("data_")
                        or nxt_lower.startswith("save_")
                    ):
                        break
                    if i + len(tags) > len(tokens):
                        break
                    rows.append(tokens[i : i + len(tags)])
                    i += len(tags)
            loops.append((tags, rows))
            continue
        if token.startswith("_"):
            if (
                i + 1 < len(tokens)
                and not tokens[i + 1].startswith("_")
                and tokens[i + 1].lower() not in ("loop_", "stop_")
                and not tokens[i + 1].lower().startswith("data_")
            ):
                items[lowered] = tokens[i + 1]
                i += 2
            else:
                items[lowered] = "?"
                i += 1
            continue
        i += 1

    atom_tags: list[str] | None = None
    atom_rows: list[list[str]] = []
    for tags, rows in loops:
        if "_atom_site.cartn_x" in tags and "_atom_site.cartn_y" in tags:
            atom_tags, atom_rows = tags, rows
            break
    if atom_tags is None:
        raise ValueError("No _atom_site loop found in this mmCIF file.")

    model_tag = "_atom_site.pdbx_pdb_model_num"
    first_model = ""
    residues: dict[tuple[str, str, str, str], Residue] = {}

    for row in atom_rows:
        model = _cif_get(row, atom_tags, model_tag) if model_tag in atom_tags else ""
        if model:
            if not first_model:
                first_model = model
            elif model != first_model:
                continue

        res_name = _cif_get(row, atom_tags, "_atom_site.label_comp_id")
        if not res_name:
            res_name = _cif_get(row, atom_tags, "_atom_site.auth_comp_id")
        if not res_name or res_name in WATER:
            continue

        atom_name = _cif_get(row, atom_tags, "_atom_site.label_atom_id")
        if not atom_name:
            atom_name = _cif_get(row, atom_tags, "_atom_site.auth_atom_id")
        if not atom_name:
            continue

        altloc = _cif_get(row, atom_tags, "_atom_site.label_alt_id")
        if altloc not in ("", "A", "B"):
            continue

        asym = _cif_get(row, atom_tags, "_atom_site.label_asym_id")
        auth_asym = _cif_get(row, atom_tags, "_atom_site.auth_asym_id")
        chain = auth_asym or asym
        seq_raw = _cif_get(row, atom_tags, "_atom_site.label_seq_id")
        if not seq_raw:
            seq_raw = _cif_get(row, atom_tags, "_atom_site.auth_seq_id")
        insertion = _cif_get(row, atom_tags, "_atom_site.pdbx_pdb_ins_code")

        key = (asym or chain, seq_raw, insertion, res_name)
        if altloc == "B" and key in residues:
            continue

        residue = residues.get(key)
        if residue is None:
            residue = Residue(
                chain_id=chain,
                seq=_safe_int(seq_raw),
                insertion=insertion,
                name=res_name,
                hetatm=_cif_get(row, atom_tags, "_atom_site.group_pdb") == "HETATM",
            )
            residues[key] = residue

        try:
            x = float(_cif_get(row, atom_tags, "_atom_site.cartn_x"))
            y = float(_cif_get(row, atom_tags, "_atom_site.cartn_y"))
            z = float(_cif_get(row, atom_tags, "_atom_site.cartn_z"))
        except ValueError:
            continue

        residue.atoms.setdefault(atom_name, Atom(atom_name, x, y, z))

    if not residues:
        raise ValueError("This mmCIF file contains no usable atom records.")

    pdb_id = items.get("_entry.id", "") or block_id or pdb_id_hint
    title = _collapse(items.get("_struct.title", ""))
    return Structure(
        pdb_id=pdb_id.upper(),
        title=title,
        residues=list(residues.values()),
        fmt="cif",
    )


def _collapse(text: str) -> str:
    return " ".join(text.split())
