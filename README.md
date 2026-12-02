# Internship project: reanalysis of HaloTag-MOR deep mutational scanning

Reanalysis of a deep mutational scanning (DMS) dataset for the human mu-opioid
receptor (MOR), in which about 10,000 receptor variants were scored against 15
opioid ligands. The project reproduces the original authors' variant PCA,
quantifies how much of each pairwise profile correlation is measurement noise,
and then asks an additional question: does the chemical similarity of two
ligands predict the similarity of their mutational profiles, beyond what agonist
efficacy already predicts?

## Layout

```text
data/raw/        Analysis inputs (not versioned) plus CHECKSUMS.sha256 and SOURCES.md
data/reference/  Small versioned reference metadata: external ligand identifiers
notebooks/       The analysis, run in order 00 to 03
results/         Generated tables, figures and run manifests
src/             Code shared by the notebooks, in internship_project/
```

## Setup

Python 3.11 or newer.

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
jupyter lab
```

No installation step is needed for `src/`: each notebook walks up from its own
working directory to find the project root and adds `src/` to `sys.path`.

## Input data

The input files are not in this repository. Put these six files in `data/raw/`:

| File | Contents |
| --- | --- |
| `01_variant_scores.csv` | Per-variant effect, SE and LFSR for 15 ligands, plus surface expression, ligand-free signalling and the supplied variant PCA coordinates |
| `02_dose_response_scores.csv` | Dose-response parameters per variant |
| `03_position_summary.csv` | Per-position summaries, including mean missense effects |
| `04_position_lof_gof.csv` | Per-position loss- and gain-of-function calls |
| `05_ligand_summary.csv` | Per-ligand metadata, including WT TRUPATH Gi1 Emax and the supplied PCA loadings |
| `raw_smiles.tsv` | SMILES structure for each of the 15 ligands |

Source: the authors' analysis repository,
[matthewkarlhoward/HaloTag-MOR_DMS_analysis](https://github.com/matthewkarlhoward/HaloTag-MOR_DMS_analysis),
and the accompanying preprint. See `data/raw/SOURCES.md` for per-file origin.

`data/` is gitignored, so `data/raw/CHECKSUMS.sha256` is versioned in its place:
it records which data version a result was produced from. Verify a local copy
with

```bash
cd data/raw && shasum -a 256 -c CHECKSUMS.sha256
```
