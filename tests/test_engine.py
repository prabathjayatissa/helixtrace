"""Tests for the parsing, encoding and API layers."""

from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from app.engine.alphabet import ALPHABET, dihedral, encode, token_for
from app.engine.analyze import (
    amino_acid_letter,
    analyze_structure_text,
    base_letter,
    detect_format,
    is_amino_acid,
)
from app.engine.fetch import FetchError, _normalize
from app.engine.parser import Atom, Residue, parse_cif, parse_pdb
from app.engine.predict import (
    PredictionError,
    mean_plddt,
    normalize_protein,
    predict_structure,
)
from app.engine.sequence import (
    CODON_TABLE,
    SequenceError,
    analyze_sequence,
    isoelectric_point,
    normalize_dna,
    peptide_properties,
    reverse_complement,
    transcribe,
    translate,
)
import app.engine.predict as predict_module
from app.main import app

ROOT = Path(__file__).resolve().parents[1]
PDB_PATH = ROOT / "sample_data" / "1bna.pdb"
CIF_PATH = ROOT / "sample_data" / "1bna.cif"


@pytest.fixture(scope="module")
def pdb_text() -> str:
    return PDB_PATH.read_text()


@pytest.fixture(scope="module")
def cif_text() -> str:
    return CIF_PATH.read_text()


# ------------------------------------------------------------------ parsing


def test_pdb_parsing(pdb_text):
    structure = parse_pdb(pdb_text, "1BNA")
    assert structure.pdb_id == "1BNA"
    assert structure.fmt == "pdb"
    assert "B-DNA DODECAMER" in structure.title
    chains = {residue.chain_id for residue in structure.residues}
    assert chains == {"A", "B"}


def test_cif_matches_pdb(pdb_text, cif_text):
    pdb_structure = parse_pdb(pdb_text)
    cif_structure = parse_cif(cif_text)
    assert cif_structure.pdb_id == "1BNA"
    assert len(cif_structure.residues) == len(pdb_structure.residues)
    assert [r.name for r in cif_structure.residues] == [
        r.name for r in pdb_structure.residues
    ]


def test_detect_format(pdb_text, cif_text):
    assert detect_format(pdb_text) == "pdb"
    assert detect_format(cif_text) == "cif"


# ----------------------------------------------------------------- encoding


def test_dihedral_known_value():
    assert round(dihedral((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)), 1) == 90.0


def test_token_alphabet_is_twenty_states():
    assert len(ALPHABET) == 20
    assert token_for(0, 0) in ALPHABET
    assert token_for(-170, 170) in ALPHABET


def test_encode_shape_and_terminals():
    points = [(float(i), 0.0, 0.0) for i in range(10)]
    tokens = encode(points)
    assert len(tokens) == len(points)
    assert tokens[:2] == ["-", "-"]
    assert tokens[-2:] == ["-", "-"]
    assert all(token in ALPHABET or token == "-" for token in tokens)


def test_base_letter_handles_dna_and_modified():
    assert base_letter("DA") == "A"
    assert base_letter("DT") == "T"
    assert base_letter("5MC") == "C"
    assert base_letter("8OG") == "G"


# --------------------------------------------------------------- analysis


def test_analyze_pdb(pdb_text):
    result = analyze_structure_text(
        pdb_text, source_label="1BNA (bundled sample)", pdb_id_hint="1BNA"
    )
    assert result["structure"]["id"] == "1BNA"
    assert result["summary"]["chains"] == 2
    assert result["summary"]["dna_chains"] == 2
    assert result["summary"]["rna_chains"] == 0
    assert result["summary"]["protein_chains"] == 0
    assert result["summary"]["residues"] == 24
    assert result["summary"]["nucleic_residues"] == 24
    assert result["summary"]["protein_residues"] == 0
    for chain in result["chains"]:
        assert chain["kind"] == "DNA"
        assert chain["trace"] == "C1'"
        assert chain["atoms_used"] == "C1'"
        assert chain["length"] == 12
        assert chain["sequence"] == "CGCGAATTCGCG"
        assert chain["three_di"].startswith("--")
        assert chain["three_di"].endswith("--")
        assert len(chain["three_di"]) == chain["length"]
        assert chain["dominant_type"] in ALPHABET
        assert chain["source"].startswith("1BNA")


def test_analyze_cif(cif_text):
    result = analyze_structure_text(cif_text, fmt="cif")
    assert result["structure"]["format"] == "cif"
    assert result["summary"]["residues"] == 24


def test_empty_input_rejected():
    with pytest.raises(ValueError):
        analyze_structure_text("   ")


def test_non_nucleic_input_rejected():
    with pytest.raises(ValueError):
        analyze_structure_text("HEADER    PROTEIN\nEND\n")


def _protein_pdb(chain: str = "A", names: str = "ALA GLU LEU VAL LYS GLY") -> str:
    """Build a CA-only protein PDB at the exact PDB column positions."""
    lines = []
    for index, name in enumerate(names.split(), start=1):
        x = 20.0 + 3.8 * index
        y = 10.0 + (index % 3) * 1.5
        z = 5.0 + (index % 2) * 1.1
        fields = [" "] * 80

        def put(start: int, text: str) -> None:
            for offset, char in enumerate(text):
                fields[start + offset] = char

        put(0, "ATOM  ")
        put(6, f"{index:5d}")
        put(12, f"{'CA':^4s}")
        put(17, f"{name:>3s}")
        put(21, chain)
        put(22, f"{index:4d}")
        put(30, f"{x:8.3f}")
        put(38, f"{y:8.3f}")
        put(46, f"{z:8.3f}")
        put(54, "  1.00")
        put(60, " 20.00")
        put(76, " C")
        lines.append("".join(fields).rstrip())
    return "\n".join(lines) + "\n"


def test_amino_acid_detection_and_letters():
    modified = Residue(
        "A",
        1,
        "",
        "MSE",
        {
            "N": Atom("N", 0.0, 0.0, 0.0),
            "CA": Atom("CA", 1.0, 0.0, 0.0),
            "C": Atom("C", 2.0, 0.0, 0.0),
        },
    )
    assert is_amino_acid(modified) is True
    assert amino_acid_letter("MSE") == "M"
    assert amino_acid_letter("UNK") == "X"
    assert amino_acid_letter("ALA") == "A"

    nucleotide = Residue(
        "A",
        1,
        "",
        "DA",
        {"C1'": Atom("C1'", 0.0, 0.0, 0.0), "P": Atom("P", 1.0, 0.0, 0.0)},
    )
    assert is_amino_acid(nucleotide) is False


def test_analyze_protein_only_structure():
    result = analyze_structure_text(_protein_pdb(), pdb_id_hint="PROT")
    summary = result["summary"]
    assert summary["chains"] == 1
    assert summary["protein_chains"] == 1
    assert summary["dna_chains"] == 0
    assert summary["rna_chains"] == 0
    assert summary["residues"] == 6
    assert summary["protein_residues"] == 6
    assert summary["nucleic_residues"] == 0

    chain = result["chains"][0]
    assert chain["kind"] == "Protein"
    assert chain["sequence"] == "AELVKG"
    assert chain["trace"] == "C\u03b1"
    assert chain["atoms_used"] == "CA"
    assert len(chain["three_di"]) == 6


def test_analyze_mixed_protein_and_dna(pdb_text):
    text = pdb_text.rstrip()
    if text.endswith("END"):
        text = text[:-3]
    text = f"{text}\n{_protein_pdb(chain='P')}"

    result = analyze_structure_text(text)
    assert [chain["kind"] for chain in result["chains"]] == [
        "DNA",
        "DNA",
        "Protein",
    ]
    assert result["summary"]["nucleic_residues"] == 24
    assert result["summary"]["protein_residues"] == 6
    assert result["summary"]["residues"] == 30


# ------------------------------------------------------------------- fetch


def test_normalize_entry_id():
    assert _normalize("pdb:1bna") == "1BNA"
    assert _normalize(" 4z6c ") == "4Z6C"


def test_normalize_rejects_bad_id():
    with pytest.raises(FetchError):
        _normalize("nope12")


# ---------------------------------------------------------------- sequence

INSULIN_DNA = (
    "ATGGGCATTGTGGAACAGTGCTGCACCAGCATCTGCAGCCTCTACCAGCTGGAAAACTACTGCAACTAA"
)
INSULIN_PEPTIDE = "MGIVEQCCTSICSLYQLENYCN"


def test_reverse_complement_round_trip():
    sequence = "ACGTRYSWKMBDHVN"
    assert reverse_complement(reverse_complement(sequence)) == sequence
    assert reverse_complement("ATGC") == "GCAT"


def test_transcribe_coding_and_template():
    coding, mrna = transcribe("ATGC", "coding")
    assert coding == "ATGC"
    assert mrna == "AUGC"

    coding, mrna = transcribe("GCAT", "template")
    assert coding == "ATGC"
    assert mrna == "AUGC"


def test_all_sixty_four_codons_translate():
    assert len(CODON_TABLE) == 64
    dna = "".join(CODON_TABLE)
    result = translate(dna.replace("T", "U"), stop_at_stop=False)
    assert len(result["codons"]) == 64
    assert result["sequence"] == "".join(CODON_TABLE.values())
    assert result["length"] == 61  # 64 codons minus the three stops


def test_three_reading_frames():
    base = "ATGAAACCC"
    for offset, frame in ((0, 1), (1, 2), (2, 3)):
        mrna = ("A" * offset + base).replace("T", "U")
        result = translate(mrna, frame=frame)
        assert result["sequence"] == "MKP"


def test_stop_codon_handling():
    stopped = translate("AUGAAAUAACCC")
    assert stopped["sequence"] == "MK"
    assert stopped["has_stop"] is True
    assert stopped["stop_codon"] == "UAA"
    assert len(stopped["codons"]) == 3

    readthrough = translate("AUGAAAUAACCC", stop_at_stop=False)
    assert readthrough["sequence"] == "MK*P"
    assert readthrough["length"] == 3


def test_start_flag_only_marks_the_first_codon():
    later = translate("AAAAUGAAA")
    assert [codon["is_start"] for codon in later["codons"]] == [False, False, False]

    first = translate("AUGAAA")
    assert [codon["is_start"] for codon in first["codons"]] == [True, False]

    shifted = translate("AAUGAAA", frame=2)
    assert shifted["codons"][0]["offset"] == 2
    assert shifted["codons"][0]["is_start"] is True


def test_incomplete_codon_warns():
    result = translate("AUGAAA")
    assert result["sequence"] == "MK"
    assert result["trailing_bases"] == 0
    result = translate("AUGAA")
    assert result["trailing_bases"] == 2
    assert any("trailing" in warning.lower() for warning in result["warnings"])


def test_analyze_sequence_end_to_end():
    result = analyze_sequence(INSULIN_DNA)
    assert result["input"]["strand"] == "coding"
    assert result["dna"]["coding"] == INSULIN_DNA
    assert result["mrna"]["sequence"].startswith("AUG")
    assert result["protein"]["sequence"] == INSULIN_PEPTIDE
    assert result["protein"]["length"] == 22
    assert result["protein"]["has_stop"] is True
    assert result["protein"]["stop_codon"] == "UAA"
    assert result["properties"]["length"] == 22
    assert result["properties"]["molecular_weight_da"] == pytest.approx(
        2514.87, abs=0.01
    )


def test_peptide_molecular_weight_subtracts_condensation_water():
    # Free amino acid masses (Gly 75.07) minus one water per peptide bond.
    assert peptide_properties("G")["molecular_weight_da"] == pytest.approx(75.07)
    assert peptide_properties("GG")["molecular_weight_da"] == pytest.approx(
        132.12, abs=0.01
    )
    # Ambiguous X uses the mean free-amino-acid mass.
    ambiguous = peptide_properties("GX")
    assert ambiguous["molecular_weight_da"] == pytest.approx(
        75.07 + 136.90 - 18.01528, abs=0.01
    )


def test_isoelectric_point_is_stable():
    assert isoelectric_point(INSULIN_PEPTIDE) == pytest.approx(3.15, abs=0.01)


def test_template_input_matches_coding_input():
    coding = analyze_sequence(INSULIN_DNA)
    template = analyze_sequence(reverse_complement(INSULIN_DNA), strand="template")
    assert template["protein"]["sequence"] == coding["protein"]["sequence"]
    assert template["dna"]["coding"] == coding["dna"]["coding"]


def test_sequence_input_validation():
    assert normalize_dna(">header\natg c\n") == "ATGC"
    with pytest.raises(SequenceError):
        normalize_dna("ATGU")
    with pytest.raises(SequenceError):
        normalize_dna("ATGX")
    with pytest.raises(SequenceError):
        normalize_dna("   ")
    with pytest.raises(SequenceError):
        analyze_sequence("ATGC", strand="mystery")
    with pytest.raises(SequenceError):
        analyze_sequence("ATGC", frame=4)


# --------------------------------------------------------------- prediction

PDB_FIXTURE = (
    "ATOM      1  N   MET A   1       0.000   0.000   0.000  1.00 88.00           N\n"
    "ATOM      2  CA  MET A   1       1.000   0.000   0.000  1.00 82.00           C\n"
    "ATOM      3  C   MET A   1       2.000   0.000   0.000  1.00 70.00           C\n"
    "END\n"
)
PEPTIDE = "MKTIIALSYIFCLVFADYKDDDDK"


def test_normalize_protein():
    assert normalize_protein(" mktii alsy ") == "MKTIIALSY"
    with pytest.raises(PredictionError):
        normalize_protein("MKT*")
    with pytest.raises(PredictionError):
        normalize_protein("MKT")
    with pytest.raises(PredictionError):
        normalize_protein("M" * 401)


def test_mean_plddt_uses_ca_b_factors():
    assert mean_plddt(PDB_FIXTURE) == 82.0
    assert mean_plddt("HEADER nothing\n") is None


def test_normalize_zero_to_one_plddt():
    line = (
        "ATOM      2  CA  MET A   1       1.000   0.000   0.000  1.00"
        "  0.82           C"
    )
    pdb = f"{line}\nEND\n"
    assert mean_plddt(pdb) == 82.0
    normalized = predict_module._normalize_plddt_scale(pdb)
    assert " 82.00" in normalized
    assert mean_plddt(normalized) == 82.0


def test_parse_gradio_sse_complete():
    text = (
        "event: heartbeat\ndata: null\n\n"
        'event: complete\ndata: [{"url":"https://example.hf.space/f.pdb"}]\n\n'
    )
    payload = predict_module._parse_sse_complete(text)
    assert payload[0]["url"] == "https://example.hf.space/f.pdb"
    assert predict_module._parse_sse_complete("event: heartbeat\ndata: null") is None


def test_space_file_url_is_host_restricted():
    host = predict_module.SPACE_URL.split("://", 1)[1].split("/", 1)[0]
    assert predict_module._is_safe_space_file(f"https://{host}/f.pdb") is True
    assert predict_module._is_safe_space_file(f"http://{host}/f.pdb") is True
    assert predict_module._is_safe_space_file(f"https://x.{host}/f.pdb") is False
    assert predict_module._is_safe_space_file(f"https://{host}.evil.test/f") is False
    assert predict_module._is_safe_space_file("file:///etc/passwd") is False
    assert predict_module._is_safe_space_file(None) is False


def test_predict_structure_caches(monkeypatch, tmp_path):
    calls = []

    def fake_fetch(sequence, timeout):
        calls.append(sequence)
        return PDB_FIXTURE

    monkeypatch.setattr(predict_module, "_fetch_esmfold", fake_fetch)
    first = predict_structure(PEPTIDE, cache_dir=tmp_path)
    second = predict_structure(PEPTIDE, cache_dir=tmp_path)

    assert first["cached"] is False
    assert second["cached"] is True
    assert first["mean_plddt"] == 82.0
    assert first["length"] == len(PEPTIDE)
    assert calls == [PEPTIDE]
    assert (tmp_path / f"{first['cache_key']}.pdb").exists()


def test_predict_structure_falls_back(monkeypatch, tmp_path):
    def primary_down(sequence, timeout):
        raise PredictionError("ESM Atlas is down", 504)

    def space_works(sequence, timeout):
        return PDB_FIXTURE

    monkeypatch.setattr(predict_module, "_fetch_esmfold", primary_down)
    monkeypatch.setattr(predict_module, "_fetch_space", space_works)
    result = predict_structure(PEPTIDE, cache_dir=tmp_path)
    assert result["backend"] == predict_module.SPACE_BACKEND_NAME
    assert result["mean_plddt"] == 82.0


def test_predict_structure_fallback_can_be_disabled(monkeypatch, tmp_path):
    def primary_down(sequence, timeout):
        raise PredictionError("ESM Atlas is down", 504)

    monkeypatch.setattr(predict_module, "_fetch_esmfold", primary_down)
    monkeypatch.setattr(predict_module, "SPACE_FALLBACK_ENABLED", False)
    with pytest.raises(PredictionError):
        predict_structure(PEPTIDE, cache_dir=tmp_path)


# --------------------------------------------------------------------- api


@pytest.fixture()
def client():
    return TestClient(app)


def test_sample_endpoint(client):
    response = client.get("/api/sample")
    assert response.status_code == 200
    payload = response.json()
    assert payload["summary"]["chains"] == 2
    assert payload["elapsed_ms"] >= 0


def test_analyze_upload(client):
    with PDB_PATH.open("rb") as handle:
        response = client.post(
            "/api/analyze",
            files={"file": ("1bna.pdb", handle, "chemical/x-pdb")},
        )
    assert response.status_code == 200
    assert response.json()["structure"]["id"] == "1BNA"


def test_analyze_paste(client):
    response = client.post(
        "/api/analyze", data={"text": PDB_PATH.read_text()}
    )
    assert response.status_code == 200
    assert response.json()["summary"]["residues"] == 24


def test_analyze_missing_input(client):
    response = client.post("/api/analyze", data={})
    assert response.status_code == 400


def test_health(client):
    response = client.get("/api/health")
    assert response.status_code == 200
    assert response.json()["status"] == "ok"


def test_sequence_api(client):
    response = client.post("/api/sequence", json={"dna": INSULIN_DNA})
    assert response.status_code == 200
    payload = response.json()
    assert payload["protein"]["sequence"] == INSULIN_PEPTIDE
    assert payload["mrna"]["sequence"].startswith("AUG")
    assert payload["name"] == "Untitled DNA sequence"
    assert payload["elapsed_ms"] >= 0


def test_sequence_api_template_and_name(client):
    response = client.post(
        "/api/sequence",
        json={
            "dna": reverse_complement(INSULIN_DNA),
            "strand": "template",
            "name": "Insulin template",
        },
    )
    assert response.status_code == 200
    payload = response.json()
    assert payload["name"] == "Insulin template"
    assert payload["protein"]["sequence"] == INSULIN_PEPTIDE


def test_sequence_api_rejects_bad_input(client):
    response = client.post("/api/sequence", json={"dna": "ATGU"})
    assert response.status_code == 400
    assert "RNA" in response.json()["detail"]

    response = client.post("/api/sequence", json={"dna": "ATGX"})
    assert response.status_code == 400


def test_predict_config(client):
    response = client.get("/api/predict/config")
    assert response.status_code == 200
    payload = response.json()
    assert payload["max_length"] == 400
    assert "ESM Atlas" in payload["backend"]


def test_predict_api(client, monkeypatch):
    def fake_predict(sequence):
        return {
            "pdb": PDB_FIXTURE,
            "sequence": sequence,
            "length": len(sequence),
            "mean_plddt": 82.0,
            "backend": "mock",
            "cached": False,
            "elapsed_ms": 1.0,
        }

    monkeypatch.setattr("app.main.predict_structure", fake_predict)
    response = client.post("/api/predict", json={"sequence": PEPTIDE})
    assert response.status_code == 200
    payload = response.json()
    assert payload["pdb"].startswith("ATOM")
    assert payload["mean_plddt"] == 82.0
    assert payload["name"] == "peptide"


def test_predict_api_error_mapping(client, monkeypatch):
    from app.engine.predict import PredictionError

    def too_long(sequence):
        raise PredictionError("too long", 400)

    monkeypatch.setattr("app.main.predict_structure", too_long)
    response = client.post("/api/predict", json={"sequence": PEPTIDE})
    assert response.status_code == 400
    assert response.json()["detail"] == "too long"
