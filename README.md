# HelixTrace

<img width="1437" height="676" alt="Screenshot 2026-12-11 at 23 06 24" src="https://github.com/user-attachments/assets/2de4781b-326d-42c0-9d9e-f3182a97ddb1" />



**DNA, RNA and protein structural alphabet + central dogma explorer.**
Feed HelixTrace a PDB/mmCIF structure (by RCSB ID, upload, or pasted text)
and it finds every nucleic-acid and protein chain, encodes each residue as a
transparent structural token, and reports a clean **type / length / source**
table. Protein chains use the Cα trace; nucleotides use C1′.

It also runs the other direction: paste a DNA sequence to transcribe mRNA,
translate a peptide, inspect the codon table and physicochemical properties,
and predict a 3D peptide structure with ESMFold.

Built with FastAPI and vanilla HTML/CSS/JS. The structure parser, sequence
engine and 20-state encoder are dependency-free. Only the optional 3D
prediction calls an external service.

---

## Quick start

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
./run.sh
```

Open <http://127.0.0.1:8000>.

- **PDB ID** tab: try `1BNA` (DNA), `1EHZ` (RNA) or `5YOD` (protein), or click
  **bundled 1BNA (offline)**.
- **DNA sequence** tab: click **Load an example** for an insulin fragment.

Run the tests:

```bash
pip install -r requirements-dev.txt
python3 -m pytest -q
```

---

## What it does

### 1. Structure → structural alphabet table

1. **Parses** the first model of a PDB or mmCIF file (no Biopython needed).
2. **Finds chains** by residue type:
   - a **nucleotide** has a C1′ or P atom; DNA vs RNA is decided from residue
     names and the presence of O2′;
   - an **amino acid** matches a standard or common modified residue code
     (or carries an N–CA–C backbone). Ligands and water are skipped.
3. **Encodes** every residue from two overlapping pseudo-dihedrals along one
   trace per chain: C1′ for nucleotides, Cα for proteins.
4. **Reports** one row per chain:

| Column | Meaning |
| --- | --- |
| **structural type** | The chain's 20-state token string, coloured per state, plus its dominant token. |
| **length** | Number of residues with a usable representative atom (`nt` or `aa`). |
| **source** | PDB entry ID, chain ID and the detected kind (upload name for local files). |

Click any row to expand the sequence, full token string, composition,
representative atom, mean bend, and a per-token legend with the dihedral bins.
**Download CSV** exports kind, token string, length and source.

DNA chain rows also offer **Transcribe & translate this chain**, which fills
the sequence tab with that fragment. A structural fragment is not guaranteed to
start at a real start codon, so the resulting peptide may be arbitrary.

### 2. DNA → mRNA → peptide → 3D

- **Input strand:** coding (5′→3′) or template (3′→5′). Template input is
  reverse-complemented before transcription.
- **Transcription:** coding DNA `T → U`, preserving 5′→3′ order.
- **Translation:** standard genetic code, reading frame `+1`, `+2` or `+3`,
  optionally stopping at the first stop codon.
- **Outputs:** DNA, mRNA and peptide sequences with lengths and copy buttons;
  a codon-by-codon table (DNA codon → mRNA codon → amino acid); peptide
  molecular weight (average masses, with one water lost per peptide bond),
  net charge at pH 7.4, isoelectric point, GRAVY and aromaticity; warnings for
  missing stops, incomplete codons and ambiguous bases.
- **FASTA export** writes all three sequences.

The input is treated as **mature coding DNA**. Introns and splicing are out of
scope.

### 3. ESMFold prediction

The peptide card can predict a 3D structure with
[ESMFold v1](https://esmatlas.com/about) through Meta's public ESM Atlas
endpoint. If that endpoint is unavailable, HelixTrace falls back to a public
Hugging Face ESMFold Space.

- No API key is required, but the request is rate limited and the peptide
  sequence **leaves this machine**. The UI requires an explicit privacy
  acknowledgement before folding and names both destinations.
- Maximum **400 amino acids**. Longer peptides, ambiguous `X` residues,
  internal stops, and peptides shorter than 5 aa are rejected with a clear
  message rather than silently truncated.
- Results are cached on disk under `data/predictions/`, keyed by a SHA-256 of
  the sequence, so repeated folds are free and offline.
- The viewer uses a locally bundled copy of
  [3Dmol.js](https://3dmol.org/) and colours the cartoon by pLDDT:
  blue (≥ 90), light blue (70–90), yellow (50–70), orange (< 50). Confidence
  values written as 0–1 by some wrappers are normalised to 0–100.
- The predicted PDB can be downloaded.
- Set `HELIXTRACE_ESMFOLD_FALLBACK=0` to disable the fallback, or set
  `HELIXTRACE_ESMFOLD_SPACE_URL` to another Gradio ESMFold Space URL.

The 3D model is a prediction, **not** an experimentally determined structure.

### The structural alphabet

Foldseek's 3DI alphabet is trained on protein backbones. HelixTrace does not
reimplement that trained model; it uses a transparent, deterministic analogue
for both nucleic acids and proteins, so chains stay comparable.

For residue *i* (C1′ trace for nucleotides, Cα trace for proteins):

```text
D1 = dihedral( i-2, i-1, i,   i+1 )   # curvature, 5 bins
D2 = dihedral( i-1, i,   i+1, i+2 )   # twist,     4 bins
```

Each chain uses a **single atom type** for the whole trace. The atom with the
highest coverage is chosen, with C1′ preferred on ties and P as the fallback
for chains without C1′. Residues missing that atom are skipped rather than
mixed into a window, so no dihedral compares different parts of neighbouring
residues.

`D1` is split into five equal bins over `[-180°, 180°]`, `D2` into four,
giving `5 × 4 = 20` states labelled `A`–`T`. The first two and last two
residues of each chain are `-` because they lack a full five-point window.

This describes *local backbone shape* in the spirit of 3DI. It is **not** a
reimplementation of Foldseek's trained model, and its tokens should not be
compared to Foldseek 3DI tokens directly.

---

## API

| Method | Path | Purpose |
| --- | --- | --- |
| `GET` | `/api/health` | Liveness probe. |
| `GET` | `/api/sample` | Analyse the bundled 1BNA dodecamer. |
| `POST` | `/api/analyze` | Analyse a PDB ID, uploaded file, or pasted text. |
| `POST` | `/api/sequence` | Transcribe and translate a DNA sequence. |
| `GET` | `/api/predict/config` | Prediction backend, limits and privacy note. |
| `POST` | `/api/predict` | Fold a peptide with ESMFold (cached). |
| `GET` | `/docs` | Interactive OpenAPI documentation. |

`POST /api/analyze` accepts **one** of three multipart/form fields:

```bash
# By RCSB ID (downloads over HTTPS)
curl -s -X POST http://127.0.0.1:8000/api/analyze -F pdb_id=1BNA

# By file upload
curl -s -X POST http://127.0.0.1:8000/api/analyze -F file=@1bna.pdb

# By pasted coordinates
curl -s -X POST http://127.0.0.1:8000/api/analyze -F text="$(cat 1bna.pdb)"
```

`POST /api/sequence`:

```bash
curl -s -X POST http://127.0.0.1:8000/api/sequence \
  -H 'Content-Type: application/json' \
  -d '{"dna":"ATGGGCATTGTGGAACAGTGCTGCACCAGCATCTGCAGCCTCTACCAGCTGGAAAACTACTGCAACTAA","strand":"coding","frame":1,"stop_at_stop":true}'
```

Response (trimmed):

```json
{
  "name": "Untitled DNA sequence",
  "input": {"sequence": "ATGGGC...", "strand": "coding", "length": 69},
  "dna": {"coding": "ATGGGC...", "length": 69, "composition": {"A": 20, "C": 19, "G": 16, "T": 14}},
  "mrna": {"sequence": "AUGGGC...", "length": 69},
  "protein": {
    "sequence": "MGIVEQCCTSICSLYQLENYCN",
    "length": 22,
    "codons": [
      {"position": 1, "offset": 1, "dna": "ATG", "rna": "AUG", "aa": "M", "is_start": true, "is_stop": false}
    ],
    "stop_codon": "UAA",
    "has_stop": true,
    "frame": 1,
    "warnings": []
  },
  "properties": {
    "length": 22,
    "molecular_weight_da": 2514.87,
    "net_charge_ph7": -2.45,
    "isoelectric_point": 3.15,
    "gravy": 0.29,
    "aromaticity": 0.0909
  },
  "warnings": []
}
```

`POST /api/predict`:

```bash
curl -s -X POST http://127.0.0.1:8000/api/predict \
  -H 'Content-Type: application/json' \
  -d '{"sequence":"MGIVEQCCTSICSLYQLENYCN","name":"insulin fragment"}'
```

Response (trimmed):

```json
{
  "pdb": "PARENT N/A ... ATOM ...",
  "sequence": "MGIVEQCCTSICSLYQLENYCN",
  "length": 22,
  "mean_plddt": 85.5,
  "backend": "ESMFold v1 · Hugging Face Space",
  "cached": false,
  "elapsed_ms": 18400.0,
  "created_at": "2026-12-11T22:45:00+00:00",
  "max_length": 400,
  "cache_key": "…"
}
```

Errors return a `detail` string and HTTP `400` (bad input), `413` (file too
large), `429` (ESMFold rate limit), `502` (upstream failure), `504` (timeout),
or `404` (sample missing). RCSB network failures are reported as friendly
`400` messages so the UI can suggest uploading a local file.

---

## Project layout

```text
DNA_PDB/
├── app/
│   ├── main.py              # FastAPI routes and static hosting
│   ├── engine/
│   │   ├── parser.py        # PDB + mmCIF readers
│   │   ├── alphabet.py      # dihedral math and 20-state encoding
│   │   ├── analyze.py       # chain detection and result assembly
│   │   ├── sequence.py      # DNA → mRNA → peptide + properties
│   │   ├── predict.py       # ESMFold client, pLDDT, disk cache
│   │   ├── fetch.py         # RCSB downloads
│   │   └── net.py           # shared TLS/CA handling
│   └── static/
│       ├── index.html       # structural-alphabet + central-dogma UI
│       ├── styles.css
│       ├── app.js
│       └── vendor/
│           ├── 3Dmol-min.js
│           └── 3Dmol-LICENSE.txt
├── sample_data/
│   ├── 1bna.pdb
│   └── 1bna.cif
├── data/predictions/        # created on first fold (git-ignored)
├── tests/test_engine.py
├── requirements.txt
├── requirements-dev.txt
└── run.sh
```

---

## Scope and limitations

- Only the **first model** of an NMR ensemble is read.
- The mmCIF reader handles `_atom_site` loops; it is not a general CIF library.
- Each chain uses one trace atom: C1′ for nucleotides (P when C1′ is absent)
  and Cα for proteins. Base-pairing, groove width, secondary-structure
  assignment and helical parameters are intentionally out of scope.
- Protein chains need a Cα atom. Residues without one are skipped, so the
  reported length can be slightly shorter than the deposited chain.
- Modified nucleotides are accepted when sugar atoms are present; their base
  letter falls back to the last character of the residue name (e.g. `5MC` → C).
- Common modified amino acids (MSE, SEP, TPO, PTR, and similar) map to their
  parent one-letter code; unknown residues become `X`.
- Altlocs B are ignored when a blank/A atom already exists.
- Upload limit: 30 MB.
- Sequence input is treated as mature coding DNA; there is no exon/intron
  model and no ORF auto-detection.
- Peptide molecular weight uses average free-amino-acid masses minus one water
  per peptide bond. Ambiguous `X` contributes the mean free-amino-acid mass
  (136.90 Da), so masses containing `X` are approximate.
- pI and net charge use the pKa table in `sequence.py` (Lehninger-like values).
  Other tools use different pKa sets, so absolute pI values can differ by a few
  tenths; the reported numbers are internally consistent.
- ESMFold prediction is capped at 400 aa, requires network access, and sends
  the peptide sequence to Meta's public ESM Atlas service, with a fallback to
  a public Hugging Face ESMFold Space. It is a prediction, not an experimental
  structure.
- The bundled **3Dmol.js** viewer is BSD-3-Clause licensed; its license is in
  `app/static/vendor/3Dmol-LICENSE.txt`.
- U is rejected in DNA input. RNA chains extracted from a structure are shown
  in the structural-alphabet table but are not auto-fed into the DNA
  conversion tab.
